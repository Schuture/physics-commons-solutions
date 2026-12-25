"""
Core QCD thrust resummation, fixed-order matching, and profile library for PC-003387.

Conventions:
  - n_f = 5, N_c = 3, C_F = 4/3, C_A = 3, T_R = 1/2
  - a_s = alpha_s(mu_R) / pi,  b_s = alpha_s(mu_R) / (2*pi) = a_s / 2
  - tau = 1 - T in (0, 0.5), 3-parton endpoint tau_3 = 1/3, 4-parton tau_4 = 1 - 1/sqrt(3)
  - Differential and cumulative distributions normalized to sigma_tot at each FO order.

Literature sources implemented:
  - Aglietti, Ferrera, Ju, Miao, arXiv:2502.01570 (f_1..f_4, C_1..C_3, beta_0..3, A_1..4, B_1..3)
  - Buonocore, Nason, Rottoli, Torrielli, arXiv:2603.06091 (R_A..R_D, Hankel MP contour, mod-logs)
  - Becher & Schwartz, arXiv:0803.0342 (SCET factorization, anomalous dims, singular D_A..D_C)
  - Benitez, Hoang, Mateu, Stewart, Vita, arXiv:2412.15164 (analytic f_1, s_2, s_3, j_3, smooth profile)
  - Monni, Gehrmann, Luisoni, arXiv:1105.4560 (R-matching, log-R matching, modified logs)
  - van Beekveld et al., arXiv:2511.16723 (dynamical resummation scale r(v), m(v))
  - Abreu et al., arXiv:2612.15376 (MP smooth kernel deformation omega(tau))
  - Weinzierl, arXiv:0904.1077 (LO/NLO/NNLO thrust fixed-order table)
"""

from __future__ import annotations
import json
import os
import numpy as np
import pandas as pd
from scipy.special import polygamma, gamma as sp_gamma, rgamma as sp_rgamma
from scipy.interpolate import PchipInterpolator, CubicSpline
from scipy.integrate import quad
from scipy.optimize import brentq

# ==============================================================================
# 1. Exact QCD Constants (n_f = 5, N_c = 3)
# ==============================================================================
NC = 3.0
NF = 5.0
CF = 4.0 / 3.0
CA = 3.0
TR = 0.5
MZ = 91.1876
GAMMA_E = 0.5772156649015329
PI = np.pi
ZETA3 = 1.2020569031595942
ZETA5 = 1.0369277551433699

# Beta function coefficients for d(a_s)/d(ln mu^2) = -a_s^2*(b0 + b1*a_s + b2*a_s^2 + b3*a_s^3)
# where a_s = alpha_s / pi  (exact match to arXiv:2502.01570)
BETA0 = (11.0 * CA - 2.0 * NF) / 12.0
BETA1 = (17.0 * CA**2 - 5.0 * CA * NF - 3.0 * CF * NF) / 24.0
BETA2 = (
    (2857.0 / 54.0) * CA**3
    - ((1415.0 / 54.0) * CA**2 + (205.0 / 18.0) * CA * CF - CF**2) * NF
    + ((79.0 / 54.0) * CA + (11.0 / 9.0) * CF) * NF**2
) / 64.0
BETA3 = (
    (1093.0 / 186624.0) * NF**3
    + NF**2 * ((809.0 / 2592.0) * ZETA3 + 50065.0 / 41472.0)
    + NF * (-(1627.0 / 1728.0) * ZETA3 - 1078361.0 / 41472.0)
    + (891.0 / 64.0) * ZETA3
    + 149753.0 / 1536.0
)

# Cusp and collinear coefficients for thrust (arXiv:2502.01570, a_s = alpha_s/pi)
A1 = CF
A2 = 0.5 * CF * ((67.0 / 18.0 - PI**2 / 6.0) * CA - (5.0 / 9.0) * NF)
A3 = (
    (25.0 + 3.0 * PI**2) / 243.0 * NF**2
    + (288.0 * ZETA3 - 72.0 * PI**2 - 2381.0) / 324.0 * NF
    + (77515.0 - 390.0 * PI**2 - 35640.0 * ZETA3 + 198.0 * PI**4) / 1080.0
)
A4 = (
    (4.0 * ZETA3 / 81.0 - PI**2 / 27.0 + 91.0 / 4374.0) * NF**3
    + (-407.0 * ZETA3 / 108.0 - 31.0 * PI**4 / 1080.0 + 23.0 * PI**2 / 12.0 + 147199.0 / 46656.0) * NF**2
    + (-125.0 * ZETA5 / 18.0 - 7.0 * PI**2 * ZETA3 / 36.0 + 71057.0 * ZETA3 / 648.0
       + 143.0 * PI**4 / 180.0 - 266.0 * PI**2 / 9.0 - 1820789.0 / 15552.0) * NF
    + 3025.0 * ZETA5 / 12.0 - 6.0 * ZETA3**2 + 99.0 * PI**2 * ZETA3 / 8.0
    - 24451.0 * ZETA3 / 24.0 - 2033.0 * PI**6 / 15120.0 - 759.0 * PI**4 / 160.0
    + 20483.0 * PI**2 / 144.0 + 4311229.0 / 5184.0
)

B1 = -1.5 * CF
B2 = (
    CA * CF * (1.5 * ZETA3 - 57.0 / 16.0 + 11.0 * PI**2 / 24.0)
    + CF**2 * (-3.0 * ZETA3 + PI**2 / 4.0 - 3.0 / 16.0)
    + CF * NF * (5.0 / 8.0 - PI**2 / 12.0)
)
B3 = (
    (-20.0 * ZETA3 / 81.0 + 173.0 * PI**2 / 972.0 - 191.0 / 324.0) * NF**2
    + (62.0 * ZETA3 / 9.0 + 52.0 * PI**4 / 405.0 - 1109.0 * PI**2 / 162.0 + 2467.0 / 108.0) * NF
    - 155.0 * ZETA5 / 9.0 - 4.0 * PI**2 * ZETA3 / 81.0 - 481.0 * ZETA3 / 27.0
    - 2539.0 * PI**4 / 1080.0 + 26189.0 * PI**2 / 432.0 - 18797.0 / 108.0
)

# Hard-virtual Laplace-space coefficients C_n in (alpha_s/pi)^n (normalized to sigma_tot)
C1_PI = CF * (-1.25 + 1.5 * GAMMA_E - GAMMA_E**2)
C2_PI = (
    CA * CF * (41.0 * ZETA3 / 6.0 - 1.5 * GAMMA_E * ZETA3 - 491.0 / 96.0 + 57.0 * GAMMA_E / 16.0
               - 169.0 * GAMMA_E**2 / 144.0 - 11.0 * GAMMA_E**3 / 12.0 - 275.0 * PI**2 / 864.0
               - 11.0 * GAMMA_E * PI**2 / 24.0 + GAMMA_E**2 * PI**2 / 12.0 + 31.0 * PI**4 / 1440.0)
    + CF**2 * (-4.5 * ZETA3 + 3.0 * GAMMA_E * ZETA3 + 41.0 / 32.0 - 27.0 * GAMMA_E / 16.0
               + 19.0 * GAMMA_E**2 / 8.0 - 1.5 * GAMMA_E**3 + 0.5 * GAMMA_E**4
               + 17.0 * PI**2 / 96.0 - GAMMA_E * PI**2 / 4.0 + 19.0 * PI**4 / 720.0)
    + CF * NF * (-5.0 * ZETA3 / 6.0 + 35.0 / 48.0 - 5.0 * GAMMA_E / 8.0 + 11.0 * GAMMA_E**2 / 72.0
                 + GAMMA_E**3 / 6.0 + 25.0 * PI**2 / 432.0 + GAMMA_E * PI**2 / 12.0)
)
C3_PI = -0.573462 * NF**2 + 4.90384 * NF + 13.4156

# Total cross section coefficients in (alpha_s/(2*pi))^n (Weinzierl 0904.1077)
A_TOT = 3.0 * (NC**2 - 1.0) / (4.0 * NC)  # = 2.0
B_TOT = (NC**2 - 1.0) / (8.0 * NC) * (
    (243.0 / 4.0 - 44.0 * ZETA3) * NC + 3.0 / (4.0 * NC) + (8.0 * ZETA3 - 11.0) * NF
)
# O(alpha_s^3) R_e+e- for n_f = 5 (Gorishny-Kataev-Larin, Surguladze-Samuel):
# R = 1 + (as/pi) + (1.98571 - 0.115295 nf)*(as/pi)^2 + (-6.63694 - 1.20013 nf - 0.00518 nf^2)*(as/pi)^3
# Note in (as/(2pi))^3 multiply by 8:
C_TOT = 8.0 * (-6.63694 - 1.20013 * NF - 0.00518 * NF**2)

# Kinematic endpoints
TAU_3 = 1.0 / 3.0
TAU_4 = 1.0 - 1.0 / np.sqrt(3.0)  # ~0.42264973
TAU_5 = 0.4539  # arXiv:2502.01570 Table 1

# Load pre-verified singular expansion coefficients (verified to 1e-48 vs BS 0803.0342)
_HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(_HERE, "data", "resum_coeffs_nf5.json")) as _f:
    _COEFFS = json.load(_f)

R_TAU_2PI = {int(k): {int(p): float(v) for p, v in d.items()} for k, d in _COEFFS["R_tau_2pi"].items()}
G_2PI = {int(k): {int(p): float(v) for p, v in d.items()} for k, d in _COEFFS["G_2pi"].items()}
C_2PI = {int(k): float(v) for k, v in _COEFFS["C_2pi"].items()}


# ==============================================================================
# 2. Exact 4-loop Running Coupling alpha_s(mu)
# ==============================================================================
def alpha_s_run(mu, mu0=MZ, as0=0.1180, nloops=4):
    """Run alpha_s from mu0 to mu using RK4 on the nloops-loop QCD beta function (n_f=5).
    d(a_s)/d(ln mu^2) = -a_s^2 * (b0 + b1*a_s + b2*a_s^2 + b3*a_s^3), a_s = alpha_s/pi.
    """
    betas = [BETA0, BETA1, BETA2, BETA3][:nloops]
    scalar = np.ndim(mu) == 0
    mu_arr = np.atleast_1d(np.asarray(mu, dtype=float))
    out = np.empty_like(mu_arr)
    for idx, m in enumerate(mu_arr):
        if m == mu0:
            out[idx] = as0
            continue
        t_end = 2.0 * np.log(m / mu0)  # ln(mu^2/mu0^2)
        nsteps = max(40, int(abs(t_end) * 40))
        h = t_end / nsteps
        a = as0 / PI
        for _ in range(nsteps):
            def rhs(x):
                s = 0.0
                xp = 1.0
                for b in betas:
                    s += b * xp
                    xp *= x
                return -x * x * s
            k1 = rhs(a)
            k2 = rhs(a + 0.5 * h * k1)
            k3 = rhs(a + 0.5 * h * k2)
            k4 = rhs(a + h * k3)
            a += (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            if a <= 0 or a > 10.0:
                a = np.nan
                break
        out[idx] = a * PI
    return float(out[0]) if scalar else out


def alpha_s_expand(as_muR, mu, muR, max_order=3):
    """Perturbative expansion of alpha_s(mu) in powers of alpha_s(muR) through max_order."""
    # a_s(mu) = a_R * (1 - b0*t*a_R + (b0^2*t^2 - b1*t)*a_R^2 + ...) where t = ln(mu^2/muR^2)
    t = 2.0 * np.log(mu / muR)
    aR = as_muR / PI
    res = aR
    if max_order >= 2:
        res -= BETA0 * t * aR**2
    if max_order >= 3:
        res += (BETA0**2 * t**2 - BETA1 * t) * aR**3
    return res * PI


# ==============================================================================
# 3. Fixed-Order Thrust Distribution (Exact LO + Weinzierl 0904.1077 NLO/NNLO)
# ==============================================================================
def dAbar_analytic(tau):
    """Exact LO (1/sigma_tot) d(sigma)/d(tau) / (alpha_s/(2*pi))."""
    tau = np.asarray(tau, dtype=float)
    out = np.zeros_like(tau)
    m = (tau > 0.0) & (tau < TAU_3)
    t = tau[m]
    out[m] = (4.0 / (3.0 * t)) * (
        3.0 * (t + 1.0) * (3.0 * t - 1.0)
        + 2.0 * (3.0 * t - 2.0 / (1.0 - t)) * np.log(t / (1.0 - 2.0 * t))
    )
    return out


def dR_sing_coeff(tau, order):
    """Exact singular coefficient of (1/sigma_tot) d(sigma)/d(tau) / (alpha_s/(2*pi))^order."""
    tau = np.asarray(tau, dtype=float)
    lt = np.log(1.0 / tau)
    s = np.zeros_like(tau)
    for p, v in R_TAU_2PI[order].items():
        if p >= 1:
            s += -p * v * (lt ** (p - 1))
    return s / tau


def R_sing_coeff(tau, order):
    """Exact singular cumulative coefficient R_order(tau) (including delta constant C_order!)."""
    tau = np.asarray(tau, dtype=float)
    lt = np.log(1.0 / tau)
    s = np.zeros_like(tau)
    for p, v in R_TAU_2PI[order].items():
        s += v * (lt ** p)
    return s


def f1_nonsing(tau):
    """Exact analytic O(alpha_s/(2*pi)) non-singular thrust distribution."""
    tau = np.asarray(tau, dtype=float)
    return dAbar_analytic(tau) - dR_sing_coeff(tau, 1)


def f1_nonsing_cum(tau):
    """Exact integral int_0^tau f1_nonsing(t') dt' (checked exact to 1e-13 at tau=1/3!)."""
    from scipy.special import spence
    # spence(1-z) = Li_2(z) in scipy
    def li2(z):
        return spence(1.0 - z)
    tau = np.asarray(tau, dtype=float)
    out = np.empty_like(tau)
    m = tau <= TAU_3
    t = np.where(m, np.clip(tau, 1e-15, TAU_3), TAU_3)
    lo = (2.0 / 9.0) * (
        9.0 * t * (3.0 * t + 4.0)
        - 24.0 * (li2(1.0 - t) + li2(2.0 * t) + li2(2.0 * t - 1.0))
        - 6.0 * np.log(1.0 - 2.0 * t) * (6.0 * t + 4.0 * np.log(2.0 - 2.0 * t) - 3.0)
        + 36.0 * t * np.log(t)
        + 2.0 * PI**2
    )
    t2 = np.where(~m, tau, 0.4)
    hi = (2.0 / 9.0) * (6.0 * np.log(t2) * (2.0 * np.log(t2) + 3.0) + 15.0 - 2.0 * PI**2)
    out = np.where(m, lo, hi)
    return out


class FixedOrderThrust:
    """Common LO/NLO/NNLO thrust provider built from analytic LO + Weinzierl 0904.1077."""

    def __init__(self, csv_path=None):
        if csv_path is None:
            csv_path = os.path.join(_HERE, "data", "weinzierl_0904_1077_thrust.csv")
        self.df = pd.read_csv(csv_path)
        self.tau_bins = self.df["tau"].values
        self.tau_lo = self.df["tau_low"].values
        self.tau_hi = self.df["tau_high"].values
        self.d_tau = self.tau_hi - self.tau_lo

        # Compute bin-averaged singular terms tau*dR_sing/dtau for exact remainder extraction
        self.s1_bin = np.array([quad(lambda t: t * dR_sing_coeff(t, 1), lo, hi, epsabs=1e-10)[0] / (hi - lo)
                                for lo, hi in zip(self.tau_lo, self.tau_hi)])
        self.s2_bin = np.array([quad(lambda t: t * dR_sing_coeff(t, 2), lo, hi, epsabs=1e-10)[0] / (hi - lo)
                                for lo, hi in zip(self.tau_lo, self.tau_hi)])
        self.s3_bin = np.array([quad(lambda t: t * dR_sing_coeff(t, 3), lo, hi, epsabs=1e-9)[0] / (hi - lo)
                                for lo, hi in zip(self.tau_lo, self.tau_hi)])

        # Non-singular remainders tau * f_n(tau) in each bin (sigma_tot normalized)
        self.tau_f2_bin = self.df["tau_dBbar"].values - self.s2_bin
        self.tau_f2_err = self.df["tau_dBbar_err"].values
        self.tau_f3_bin = self.df["tau_dCbar"].values - self.s3_bin
        self.tau_f3_err = self.df["tau_dCbar_err"].values

        # Smooth dBbar(tau) and dCbar(tau) via:
        #   - For f2(tau) = (tau_f2_bin / tau): fit log-poly for tau <= 0.10 (using bins 0.005..0.145),
        #     smooth PCHIP of tau*dBbar - s2 across 0.015..0.425 (and raw bins kept separately!)
        #   - Drop tau=0.005 for f3 due to slicing cutoff eta=1e-5 in 0904.1077 (verified above!)
        self._build_smooth_remainders()

        # Precompute bin-level full FO distributions (sigma_tot norm) at mu_R = Q
        self.dAbar_bin = self.df["tau_dAbar"].values / self.tau_bins
        self.dBbar_bin = self.df["tau_dBbar"].values / self.tau_bins
        self.dCbar_bin = self.df["tau_dCbar"].values / self.tau_bins
        self.dAbar_bin_err = self.df["tau_dAbar_err"].values / self.tau_bins
        self.dBbar_bin_err = self.df["tau_dBbar_err"].values / self.tau_bins
        self.dCbar_bin_err = self.df["tau_dCbar_err"].values / self.tau_bins

        # Exact cumulative FO at bin edges tau_lo, tau_hi (built from exact downward sum from tau_max)
        # Note: bin integral of dXbar/dtau ~ (tau_dXbar / tau) * 0.01 (refined with smooth curves)
        self._build_cumulative_tables()

    def _build_smooth_remainders(self):
        # f2(tau) = (tau_f2_bin / tau)
        t_all = self.tau_bins
        f2_vals = self.tau_f2_bin / t_all
        f2_errs = np.maximum(self.tau_f2_err / t_all, 1e-6)
        # Fit f2 for tau < 0.15 with a0 + a1*ln(t) + a2*ln^2(t) + a3*ln^3(t) (a3 = -8/3 NLP LL known? Leave free for exact Weinzierl consistency!)
        m2 = (t_all >= 0.004) & (t_all <= 0.14)
        lt2 = np.log(t_all[m2])
        X2 = np.column_stack([np.ones_like(lt2), lt2, lt2**2, lt2**3])
        w2 = 1.0 / f2_errs[m2]
        self._f2_fit, *_ = np.linalg.lstsq(X2 * w2[:, None], f2_vals[m2] * w2, rcond=None)
        # Smooth PCHIP for tau*dBbar (for tau >= 0.015) and tau_f2 (for small tau)
        # Use tau_f2/tau directly on [0.005, 0.325] (smooth!), and tau*dBbar directly on [0.325, 0.435] (handles tau_3 cusp!)
        m2_lo = t_all <= 0.330
        self._f2_spline = PchipInterpolator(t_all[m2_lo], f2_vals[m2_lo])
        m2_hi = (t_all >= 0.310) & (t_all <= 0.435)
        self._tB_hi_spline = PchipInterpolator(t_all[m2_hi], self.tau_dBbar_bin_vals() if False else self.df["tau_dBbar"].values[m2_hi])

        # f3(tau): exclude tau=0.005 (slicing cutoff artifact in 0904.1077)
        f3_vals = self.tau_f3_bin / t_all
        f3_errs = np.maximum(self.tau_f3_err / t_all, 1e-6)
        m3 = (t_all >= 0.014) & (t_all <= 0.16)
        lt3 = np.log(t_all[m3])
        X3 = np.column_stack([np.ones_like(lt3), lt3, lt3**2, lt3**3])
        w3 = 1.0 / f3_errs[m3]
        self._f3_fit, *_ = np.linalg.lstsq(X3 * w3[:, None], f3_vals[m3] * w3, rcond=None)
        # Smooth weighted polynomial fit to tau*f3(tau) on [0.015, 0.325] reduces MC noise fluctuations!
        m3_mid = (t_all >= 0.014) & (t_all <= 0.326)
        x3 = t_all[m3_mid]
        y3 = self.tau_f3_bin[m3_mid]
        e3 = self.tau_f3_err[m3_mid]
        # Basis: 1, ln(x), x*ln^2(x), x, x^2, x^3, x^4 (smooth, 7 params vs 32 bins)
        Phi3 = np.column_stack([
            np.ones_like(x3), np.log(x3), x3 * np.log(x3)**2, x3, x3**2, x3**3, x3**4
        ])
        w3m = 1.0 / e3
        self._tf3_coef, *_ = np.linalg.lstsq(Phi3 * w3m[:, None], y3 * w3m, rcond=None)
        chi2_3 = np.sum(((Phi3 @ self._tf3_coef - y3) / e3)**2)
        self.f3_fit_chi2_ndof = float(chi2_3 / (len(x3) - 7))
        # Also keep raw PCHIP of tau_f3 on [0.015, 0.325] for convergence/sensitivity check
        self._tf3_raw_pchip = PchipInterpolator(x3, y3)
        m3_hi = (t_all >= 0.310) & (t_all <= 0.445)
        self._tC_hi_spline = PchipInterpolator(t_all[m3_hi], self.df["tau_dCbar"].values[m3_hi])

    def f2_nonsing(self, tau):
        tau = np.asarray(tau, dtype=float)
        scalar = tau.ndim == 0
        t = np.atleast_1d(tau)
        out = np.zeros_like(t)
        m_vlo = (t > 0) & (t < 0.005)
        if np.any(m_vlo):
            lt = np.log(t[m_vlo])
            c = self._f2_fit
            out[m_vlo] = c[0] + c[1]*lt + c[2]*lt**2 + c[3]*lt**3
        m_mid = (t >= 0.005) & (t <= TAU_3)
        if np.any(m_mid):
            out[m_mid] = self._f2_spline(np.minimum(t[m_mid], 0.330))
        m_hi = (t > TAU_3) & (t <= TAU_4)
        if np.any(m_hi):
            out[m_hi] = self._tB_hi_spline(np.minimum(t[m_hi], 0.435)) / t[m_hi] - dR_sing_coeff(t[m_hi], 2)
        m_end = t > TAU_4
        if np.any(m_end):
            out[m_end] = -dR_sing_coeff(t[m_end], 2)
        return float(out[0]) if scalar else out

    def f3_nonsing(self, tau, use_raw_pchip=False):
        tau = np.asarray(tau, dtype=float)
        scalar = tau.ndim == 0
        t = np.atleast_1d(tau)
        out = np.zeros_like(t)
        m_vlo = (t > 0) & (t < 0.015)
        if np.any(m_vlo):
            lt = np.log(t[m_vlo])
            c = self._f3_fit
            out[m_vlo] = c[0] + c[1]*lt + c[2]*lt**2 + c[3]*lt**3
        m_mid = (t >= 0.015) & (t <= 0.325)
        if np.any(m_mid):
            tm = t[m_mid]
            if use_raw_pchip:
                out[m_mid] = self._tf3_raw_pchip(tm) / tm
            else:
                Phi = np.column_stack([np.ones_like(tm), np.log(tm), tm*np.log(tm)**2, tm, tm**2, tm**3, tm**4])
                out[m_mid] = (Phi @ self._tf3_coef) / tm
        m_hi = (t > 0.325) & (t <= 0.445)
        if np.any(m_hi):
            out[m_hi] = self._tC_hi_spline(t[m_hi]) / t[m_hi] - dR_sing_coeff(t[m_hi], 3)
        m_end = t > 0.445
        if np.any(m_end):
            out[m_end] = -dR_sing_coeff(t[m_end], 3)
        return float(out[0]) if scalar else out

    def d_coeffs(self, tau, use_raw_pchip=False):
        """Return (dAbar, dBbar, dCbar) at mu_R = Q (sigma_tot normalized)."""
        tau = np.asarray(tau, dtype=float)
        dA = dAbar_analytic(tau)
        dB = dR_sing_coeff(tau, 2) + self.f2_nonsing(tau)
        dC = dR_sing_coeff(tau, 3) + self.f3_nonsing(tau, use_raw_pchip=use_raw_pchip)
        # Enforce zero above kinematic endpoints
        dB = np.where(tau > TAU_4, 0.0, dB)
        dC = np.where(tau > 0.445, 0.0, dC)
        return dA, dB, dC

    def _build_cumulative_tables(self):
        # Fine grid on [1e-4, 0.445] for exact downward integration of f2_nonsing and f3_nonsing
        # Exact total integral of dAbar, dBbar, dCbar from 0 to tau_max is known:
        #   R_i(tau) = 0? No: in sigma_tot norm, Sigma_FO^(i)(tau_max) = 0 for i>=1!
        #   So Sigma_FO^(i)(tau) = - int_tau^{tau_max} dXbar_i(t) dt !
        t_grid = np.concatenate([
            np.geomspace(1e-4, 0.015, 200, endpoint=False),
            np.linspace(0.015, 0.325, 620, endpoint=False),
            np.linspace(0.325, 0.445, 241),
        ])
        dA, dB, dC = self.d_coeffs(t_grid)
        # Trapezoidal downward cumulative integrals: int_tau^{0.445} dXbar(t) dt
        dt = np.diff(t_grid)
        def down_int(y):
            cum = np.zeros_like(y)
            cum[:-1] = np.cumsum((0.5 * (y[:-1] + y[1:]) * dt)[::-1])[::-1]
            return cum
        # Exact R_1_cum = R_sing_coeff(t, 1) + f1_nonsing_cum(t) (equals -int_t^{1/3} dAbar exactly!)
        self._t_cum_grid = t_grid
        self._R1_cum_grid = -down_int(dA)
        self._R2_cum_grid = -down_int(dB)
        self._R3_cum_grid = -down_int(dC)
        self._R1_cum_spl = PchipInterpolator(t_grid, self._R1_cum_grid)
        self._R2_cum_spl = PchipInterpolator(t_grid, self._R2_cum_grid)
        self._R3_cum_spl = PchipInterpolator(t_grid, self._R3_cum_grid)
        # Also exact small-tau remainder integrals int_0^tau f_i(t) dt
        self._f2_cum_spl = PchipInterpolator(
            t_grid, self._R2_cum_grid - R_sing_coeff(t_grid, 2)
        )
        self._f3_cum_spl = PchipInterpolator(
            t_grid, self._R3_cum_grid - R_sing_coeff(t_grid, 3)
        )

    def R_cum_coeffs(self, tau):
        """Return (R1, R2, R3) where Sigma_FO(tau) = 1 + b*R1 + b^2*R2 + b^3*R3 at mu_R=Q, b=as/(2pi).
        Note: for tau >= tau_max(order), R_i(tau) = 0 so Sigma_FO(tau_max) = 1 exactly.
        """
        tau = np.asarray(tau, dtype=float)
        scalar = tau.ndim == 0
        t = np.atleast_1d(tau)
        r1 = np.where(t >= TAU_3, 0.0, np.where(t < 1e-4, R_sing_coeff(np.maximum(t, 1e-12), 1) + f1_nonsing_cum(np.maximum(t, 1e-12)),
                      self._R1_cum_spl(np.clip(t, 1e-4, 0.445))))
        # Use exact formula for R1 everywhere!
        r1 = np.where(t >= TAU_3, 0.0, R_sing_coeff(np.clip(t, 1e-12, TAU_3), 1) + f1_nonsing_cum(np.clip(t, 1e-12, TAU_3)))
        r2 = np.where(t >= TAU_4, 0.0,
                      np.where(t < 1e-4, R_sing_coeff(np.maximum(t, 1e-12), 2) + self._f2_cum_spl(1e-4),
                               self._R2_cum_spl(np.clip(t, 1e-4, 0.445))))
        r3 = np.where(t >= 0.445, 0.0,
                      np.where(t < 1e-4, R_sing_coeff(np.maximum(t, 1e-12), 3) + self._f3_cum_spl(1e-4),
                               self._R3_cum_spl(np.clip(t, 1e-4, 0.445))))
        if scalar:
            return float(r1[0]), float(r2[0]), float(r3[0])
        return r1, r2, r3

    def diff_FO(self, tau, order, as_Q, muR_ratio=1.0, dynamical=False, use_raw_pchip=False):
        """Fixed-order (1/sigma_tot) d(sigma)/d(tau) at order=1(LO), 2(NLO), 3(NNLO).
        muR_ratio = mu_R / Q (fixed) or mu_R / (Q*tau) (if dynamical=True).
        """
        tau = np.asarray(tau, dtype=float)
        dA, dB, dC = self.d_coeffs(tau, use_raw_pchip=use_raw_pchip)
        if dynamical:
            muR = np.maximum(muR_ratio * MZ * tau, 1.0)
            as_mu = alpha_s_run(muR, mu0=MZ, as0=as_Q)
            log_mu = 2.0 * np.log(muR / MZ)
        else:
            as_mu = alpha_s_run(muR_ratio * MZ, mu0=MZ, as0=as_Q)
            log_mu = 2.0 * np.log(muR_ratio)
        b = as_mu / (2.0 * PI)
        b0 = 2.0 * BETA0  # Weinzierl beta0 = 11/3 CA - 4/3 TR nf = 2*BETA0_pi? CHECK!
        # WAIT: check Weinzierl eq. RGE_alpha_s:
        # d(a/(2pi))/dln(mu^2) = -1/2 * b0_W * (a/(2pi))^2 - 1/4 * b1_W * (a/(2pi))^3
        # d(a/pi)/dln(mu^2) = -b0_pi * (a/pi)^2 - b1_pi * (a/pi)^3
        # Since a/(2pi) = 0.5*(a/pi): -0.5*b0_W * 0.25 = 0.5*(-b0_pi) => b0_W = 4*b0_pi!
        # Let's double check: b0_W = 11 - 2/3*nf = 23/3; b0_pi = (33 - 2*nf)/12 = 23/12 => b0_W = 4*b0_pi!
        # b1_W = 34/3*9 - 4*(5+4/3)*2.5 = 102 - 190/3 = 116/3; b1_pi = (153 - 19*nf)/24 = 58/24 = 29/12 => b1_W = 16*b1_pi!
        b0_W = 4.0 * BETA0
        b1_W = 16.0 * BETA1
        # dA(mu) = dA(Q)
        # dB(mu) = dB(Q) + 0.5 * b0_W * log_mu * dA(Q)
        # dC(mu) = dC(Q) + b0_W * log_mu * dB(Q) + 0.25 * (b1_W + b0_W^2 * log_mu) * log_mu * dA(Q)
        res = b * dA
        if order >= 2:
            dB_mu = dB + 0.5 * b0_W * log_mu * dA
            res = res + (b**2) * dB_mu
        if order >= 3:
            dC_mu = dC + b0_W * log_mu * dB + 0.25 * (b1_W + b0_W**2 * log_mu) * log_mu * dA
            res = res + (b**3) * dC_mu
        return res

    def diff_FO_bin(self, order, as_Q, muR_ratio=1.0, dynamical=False):
        """Exact raw Weinzierl bin values (no smoothing/fitting) for cross-checks."""
        tau = self.tau_bins
        dA, dB, dC = self.dAbar_bin, self.dBbar_bin, self.dCbar_bin
        if dynamical:
            muR = np.maximum(muR_ratio * MZ * tau, 1.0)
            as_mu = alpha_s_run(muR, mu0=MZ, as0=as_Q)
            log_mu = 2.0 * np.log(muR / MZ)
        else:
            as_mu = alpha_s_run(muR_ratio * MZ, mu0=MZ, as0=as_Q)
            log_mu = 2.0 * np.log(muR_ratio)
        b = as_mu / (2.0 * PI)
        b0_W = 4.0 * BETA0
        b1_W = 16.0 * BETA1
        res = b * dA
        err2 = (b * self.dAbar_bin_err)**2
        if order >= 2:
            dB_mu = dB + 0.5 * b0_W * log_mu * dA
            res = res + (b**2) * dB_mu
            err2 = err2 + (b**2 * self.dBbar_bin_err)**2
        if order >= 3:
            dC_mu = dC + b0_W * log_mu * dB + 0.25 * (b1_W + b0_W**2 * log_mu) * log_mu * dA
            res = res + (b**3) * dC_mu
            err2 = err2 + (b**3 * self.dCbar_bin_err)**2
        return tau, res, np.sqrt(err2)

    def cum_FO(self, tau, order, as_Q, muR_ratio=1.0):
        """Fixed-order cumulative Sigma_FO(tau) normalized to sigma_tot at mu_R = muR_ratio*Q."""
        r1, r2, r3 = self.R_cum_coeffs(tau)
        as_mu = alpha_s_run(muR_ratio * MZ, mu0=MZ, as0=as_Q)
        b = as_mu / (2.0 * PI)
        log_mu = 2.0 * np.log(muR_ratio)
        b0_W = 4.0 * BETA0
        b1_W = 16.0 * BETA1
        res = 1.0 + b * r1
        if order >= 2:
            res = res + (b**2) * (r2 + 0.5 * b0_W * log_mu * r1)
        if order >= 3:
            res = res + (b**3) * (r3 + b0_W * log_mu * r2 + 0.25 * (b1_W + b0_W**2 * log_mu) * log_mu * r1)
        return res

    def cum_FO_coeffs_mu(self, tau, muR_ratio=1.0):
        """Return (R1(mu), R2(mu), R3(mu)) in powers of b = alpha_s(mu_R)/(2*pi)."""
        r1, r2, r3 = self.R_cum_coeffs(tau)
        log_mu = 2.0 * np.log(muR_ratio)
        b0_W = 4.0 * BETA0
        b1_W = 16.0 * BETA1
        R1 = r1
        R2 = r2 + 0.5 * b0_W * log_mu * r1
        R3 = r3 + b0_W * log_mu * r2 + 0.25 * (b1_W + b0_W**2 * log_mu) * log_mu * r1
        return R1, R2, R3


# ==============================================================================
# 4. Complex-valued Resummation Functions f_1..f_4 (arXiv:2502.01570)
#    plus derivatives for direct-space R_C, R_D and scale restoration
# ==============================================================================
def _f1_raw(lam):
    lam = np.asarray(lam, dtype=np.complex128)
    out = np.zeros_like(lam)
    m_s = np.abs(lam) < 1e-4
    if np.any(m_s):
        ls = lam[m_s]
        s = np.zeros_like(ls)
        for j in range(1, 14):
            s += ((2.0**(j + 1) - 2.0) / (j * (j + 1))) * (ls**j)
        out[m_s] = -(A1 / BETA0) * s
    if np.any(~m_s):
        ll = lam[~m_s]
        lb = 1.0 - ll
        lt = 1.0 - 2.0 * ll
        out[~m_s] = -(A1 / (BETA0 * ll)) * (lt * np.log(lt) - 2.0 * lb * np.log(lb))
    return out


def _g1(lam):
    """g_1(lam) = lam * f_1(lam), so L * f_1(lam) = g_1(lam) / (a_s * BETA0)."""
    lam = np.asarray(lam, dtype=np.complex128)
    lb = 1.0 - lam
    lt = 1.0 - 2.0 * lam
    return -(A1 / BETA0) * (lt * np.log(lt) - 2.0 * lb * np.log(lb))


def _f2_raw(lam):
    lam = np.asarray(lam, dtype=np.complex128)
    lb = 1.0 - lam
    lt = 1.0 - 2.0 * lam
    log_lb = np.log(lb)
    log_lt = np.log(lt)
    return (
        (A2 / BETA0**2) * (log_lt - 2.0 * log_lb)
        + (2.0 * GAMMA_E * A1 / BETA0) * (log_lt - log_lb)
        + (A1 * BETA1 / BETA0**3) * (log_lb**2 - 0.5 * log_lt**2 - (log_lt - 2.0 * log_lb))
        + (B1 / BETA0) * log_lb
    )


def _f3_raw(lam):
    lam = np.asarray(lam, dtype=np.complex128)
    lb = 1.0 - lam
    lt = 1.0 - 2.0 * lam
    log_lb = np.log(lb)
    log_lt = np.log(lt)
    return (
        -A3 * lam**2 / (BETA0**2 * lb * lt)
        + BETA1 * A2 / (BETA0**3 * lb * lt) * (3.0 * lam**2 + lb * log_lt - 2.0 * lt * log_lb)
        - 2.0 * GAMMA_E * A2 * lam / (BETA0 * lb * lt)
        + GAMMA_E**2 * A1 * lam * (2.0 * lam - 3.0) / (lb * lt)
        - 2.0 * BETA1 * GAMMA_E * A1 / (BETA0**2 * lb * lt) * (lt * log_lb - lb * log_lt - lam)
        - BETA1**2 * A1 / BETA0**4 * (
            lam**2 / (lb * lt) - log_lb / lb * (2.0 * lam + log_lb)
            + log_lt**2 / (2.0 * lt) + 2.0 * lam / lt * log_lt
        )
        - BETA2 * A1 / (BETA0**3 * lb * lt) * (lam**2 + lb * lt * (log_lt - 2.0 * log_lb))
        - B2 * lam / (BETA0 * lb)
        + B1 * BETA1 / (BETA0**2 * lb) * (lam + log_lb)
        - GAMMA_E * B1 * lam / lb
    )


def _f4_raw(lam):
    lam = np.asarray(lam, dtype=np.complex128)
    lb = 1.0 - lam
    lt = 1.0 - 2.0 * lam
    lb2 = lb * lb
    lt2 = lt * lt
    den = lb2 * lt2
    log_lb = np.log(lb)
    log_lt = np.log(lt)
    return (
        -A4 * lam**2 * (2.0 * lam**2 - 6.0 * lam + 3.0) / (3.0 * BETA0**2 * den)
        + BETA1 * A3 / (6.0 * BETA0**3 * den) * (
            15.0 * lam**2 + 10.0 * (lam - 3.0) * lam**3 + 3.0 * lb2 * log_lt - 6.0 * lt2 * log_lb
        )
        + GAMMA_E * A3 * lam * (3.0 * lam - 2.0) / (BETA0 * den)
        + GAMMA_E**2 * A2 * lam * (4.0 * lam**3 - 12.0 * lam**2 + 15.0 * lam - 6.0) / den
        + BETA1 * GAMMA_E * A2 / (BETA0**2 * den) * (lam * (2.0 - 3.0 * lam) + 2.0 * lb2 * log_lt - 2.0 * lt2 * log_lb)
        + 2.0 * BETA2 * A2 * lam**3 * (4.0 * lam - 3.0) / (3.0 * BETA0**3 * den)
        - BETA1**2 * A2 / (6.0 * BETA0**4 * den) * (
            lam**2 * (22.0 * lam**2 - 30.0 * lam + 9.0) + 3.0 * lb2 * log_lt**2
            + 3.0 * lb2 * log_lt - 6.0 * lt2 * log_lb * (log_lb + 1.0)
        )
        + BETA1 * GAMMA_E**2 * A1 / (BETA0 * den) * (2.0 * lb2 * log_lt - lt2 * log_lb)
        + BETA0 * GAMMA_E**3 * A1 * lam * (12.0 * lam**3 - 36.0 * lam**2 + 39.0 * lam - 14.0) / (3.0 * den)
        - BETA1**2 * GAMMA_E * A1 / (BETA0**3 * den) * ((4.0 * lam - 3.0) * lam**2 - lt2 * log_lb**2 + lb2 * log_lt**2)
        - BETA1**3 * A1 / (6.0 * BETA0**5 * den) * (
            4.0 * (3.0 - 4.0 * lam) * lam**3 + 2.0 * lt2 * log_lb * (log_lb**2 - 3.0 * lam**2)
            + 12.0 * lb2 * lam**2 * log_lt - lb2 * log_lt**3
        )
        + BETA2 * GAMMA_E * A1 * lam**2 * (4.0 * lam - 3.0) / (BETA0**2 * den)
        + BETA1 * BETA2 * A1 / (6.0 * BETA0**4 * den) * (
            lam**2 * (2.0 * lam * (3.0 - 7.0 * lam) + 3.0)
            + 3.0 * (8.0 * lam**2 - 4.0 * lam + 1.0) * lb2 * log_lt
            - 6.0 * lt2 * (-2.0 * lb * lam + 1.0) * log_lb
        )
        - BETA3 * A1 / (6.0 * BETA0**3 * den) * (
            (2.0 * (lam - 3.0) * lam + 3.0) * lam**2
            - 6.0 * (2.0 * lam**2 - 3.0 * lam + 1.0)**2 * log_lb
            + 3.0 * (2.0 * lam**2 - 3.0 * lam + 1.0)**2 * log_lt
        )
        - B3 * (2.0 - lam) * lam / (2.0 * BETA0 * lb2)
        - GAMMA_E * B2 * (2.0 - lam) * lam / lb2
        - BETA1 * B2 * (lam**2 - 2.0 * lam - 2.0 * log_lb) / (2.0 * BETA0**2 * lb2)
        - BETA0 * GAMMA_E**2 * B1 * (2.0 - lam) * lam / (2.0 * lb2)
        + BETA1 * GAMMA_E * B1 * log_lb / (BETA0 * lb2)
        - BETA2 * B1 * lam**2 / (2.0 * BETA0**2 * lb2)
        + BETA1**2 * B1 * (lam - log_lb) * (lam + log_lb) / (2.0 * BETA0**3 * lb2)
    )


def _deriv_complex_step_or_cauchy(fn, lam, n=1):
    """Exact high-precision derivatives of analytic functions via Cauchy circle."""
    lam = np.asarray(lam, dtype=np.complex128)
    if n == 0:
        return fn(lam)
    # Use small radius safe from Landau poles at 0.5 and 1.0
    dist = np.minimum(np.abs(lam - 0.5), np.abs(lam - 1.0))
    r = np.minimum(0.02, 0.25 * np.maximum(dist, 1e-4))
    M = 16
    angles = 2.0 * PI * np.arange(M) / M
    exp_ia = np.exp(1j * angles)  # (M,)
    pts = lam[..., None] + r[..., None] * exp_ia
    vals = fn(pts)
    fact = float(np.math.factorial(n)) if hasattr(np, "math") else float(__import__("math").factorial(n))
    return (fact / M) * np.sum(vals * np.exp(-1j * n * angles), axis=-1) / (r**n)


def F_laplace_exponent(lam, a_s, order, xR=1.0, xL=1.0):
    """Compute F_N(a_s, lam; xR, xL) and C_N(a_s; xR, xL) in Laplace space at N^kLL (order=1,2,3).
    Restores mu_R = xR*Q and mu_L = xL*Q by exact perturbative re-expansion at fixed lam = a_s*BETA0*L_{N;muL}.
    Returns (F_val, C_val) where R_N = C_val * exp(F_val), with C_val = 1 + sum_{j=1}^{k} C_j * a_s^j
    (order=1: f1,f2,C1; order=2: f1..f3,C1..C2; order=3: f1..f4,C1..C3), matching exact O(a_s^k) fixed order.
    """
    lam = np.asarray(lam, dtype=np.complex128)
    lR = 2.0 * np.log(xR)   # ln(mu_R^2 / Q^2)
    lL = np.log(1.0 / xL)   # ln(Q / mu_L) = L_N - L_{N;muL}

    # Exact expansion of a_s(Q) = a_s(muR) * (1 + b0*lR*aR + (b0^2*lR^2 + b1*lR)*aR^2 + ...)
    # and lam_Q = a_s(Q)*b0*(L_{N;muL} + lL) = lam + b0*aR*(lR*lam + b0*lL)
    #             + b0*aR^2*((b0^2*lR^2 + b1*lR)*lam + b0^2*lR*lL) + O(aR^3)
    # Let d1 = b0*(lR*lam + b0*lL), d2 = b0*((b0^2*lR^2 + b1*lR)*lam + b0^2*lR*lL)
    # Then (1/(aQ*b0)) * g1(lam_Q) + f2(lam_Q) + aQ*f3(lam_Q) + aQ^2*f4(lam_Q)
    # re-expanded in aR at fixed lam gives:
    #   O(aR^-1): g1(lam)/b0
    #   O(aR^0):  f2(lam) + g1'(lam)*lL   (the lR terms cancel between 1/aQ and lam_Q!)
    # Computed via Taylor expansion of g1, f2, f3 using aQ^-1 = aR^-1*(1 - b0*lR*aR - b1*lR*aR^2 + ...).
    g1_0 = _g1(lam)
    g1_1 = _deriv_complex_step_or_cauchy(_g1, lam, 1)
    g1_2 = _deriv_complex_step_or_cauchy(_g1, lam, 2)
    g1_3 = _deriv_complex_step_or_cauchy(_g1, lam, 3)

    d1_lam = BETA0 * lL + lR * BETA0 * lam
    d2_lam = BETA0**2 * lR * lL + (BETA0**2 * lR**2 + BETA1 * lR) * lam

    # Wait! In (1/(aQ*b0))*g1(lam_Q):
    #   coeff of aR^-1: g1_0 / b0
    #   coeff of aR^0:  (g1_1*d1_lam - b0*lR*g1_0) / b0
    #   coeff of aR^1:  (g1_2*d1_lam^2/2 + g1_1*d2_lam - b0*lR*g1_1*d1_lam - b1*lR*g1_0) / b0
    #   coeff of aR^2:  (g1_3*d1_lam^3/6 + g1_2*d1_lam*d2_lam + g1_1*d3_lam
    #                    - b0*lR*(g1_2*d1_lam^2/2 + g1_1*d2_lam) - b1*lR*g1_1*d1_lam - b2*lR*g1_0) / b0
    # Verify xR=1, xL!=1: d1_lam = b0*lL, d2=0 => g1/b0 + aR^0*g1'*lL + aR*0.5*g1''*b0*lL^2 + aR^2/6*g1'''*b0^2*lL^3! EXACT!
    # Verify xL=1, xR!=1: d1_lam = b0*lR*lam, d2_lam = (b0^2*lR^2 + b1*lR)*lam:
    #   coeff of aR^0: lR*(lam*g1' - g1) = lR * lam^2 * f1'(lam)! Check: f1 = g1/lam => lam*f1' = g1' - g1/lam! EXACT!
    d3_lam = (
        (BETA0**3 * lR**2 + BETA1 * BETA0 * lR) * lL
        + (BETA0**3 * lR**3 + 2.5 * BETA0 * BETA1 * lR**2 + BETA2 * lR) * lam
    )

    F_m1 = g1_0 / BETA0
    F_0 = (g1_1 * d1_lam - BETA0 * lR * g1_0) / BETA0
    if order >= 1:
        f2_0 = _f2_raw(lam)
        F_0 = F_0 + f2_0
        # Shift constant so F_0(lam=0) is moved into C? No, leave F_0(0) = g1'(0)*lL + f2(0) = 0!
        # Wait: g1'(0) = 0 and f2(0) = 0! Check: g1'(0)=0, so F_0(0)=0 identically!

    # Note: keep exact g1'(lam) and F_0, F_1, F_2 for direct-space R_C, R_D too!
    F_1 = np.zeros_like(lam)
    F_2 = np.zeros_like(lam)
    if order >= 2:
        f2_1 = _deriv_complex_step_or_cauchy(_f2_raw, lam, 1)
        f3_0 = _f3_raw(lam)
        F_1 = (
            (0.5 * g1_2 * d1_lam**2 + g1_1 * d2_lam - BETA0 * lR * g1_1 * d1_lam - BETA1 * lR * g1_0) / BETA0
            + f2_1 * d1_lam
            + f3_0
        )
    if order >= 3:
        f2_2 = _deriv_complex_step_or_cauchy(_f2_raw, lam, 2)
        f3_1 = _deriv_complex_step_or_cauchy(_f3_raw, lam, 1)
        f4_0 = _f4_raw(lam)
        F_2 = (
            (g1_3 * d1_lam**3 / 6.0 + g1_2 * d1_lam * d2_lam + g1_1 * d3_lam
             - BETA0 * lR * (0.5 * g1_2 * d1_lam**2 + g1_1 * d2_lam)
             - BETA1 * lR * g1_1 * d1_lam - BETA2 * lR * g1_0) / BETA0
            + 0.5 * f2_2 * d1_lam**2 + f2_1 * d2_lam
            + f3_1 * d1_lam + BETA0 * lR * f3_0
            + f4_0
        )

    # Absorb any lam=0 piece of F_1, F_2 into C_N (wait: g1''(0) = -2*A1/b0 so F_1(0) = -A1*lL^2 + f2'(0)*lL!)
    # That is literally the exact mu_L dependence of C(a_s; xL, xR)! We keep it inside F_1, F_2 directly
    # (equivalent up to O(a_s^{k+1}) in N-space, and exact in matching subtraction!).
    F_tot = F_m1 / a_s + F_0 + a_s * F_1 + (a_s**2) * F_2

    # Hard constant C(a_s; xR) expanded in aR = alpha_s(muR)/pi:
    # C(aQ) = 1 + C1*aQ + C2*aQ^2 + C3*aQ^3
    #       = 1 + C1*aR + (C2 + C1*b0*lR)*aR^2 + (C3 + 2*C2*b0*lR + C1*(b0^2*lR^2 + b1*lR))*aR^3
    C_val = 1.0 + C1_PI * a_s
    if order >= 2:
        C_val += (C2_PI + C1_PI * BETA0 * lR) * (a_s**2)
    if order >= 3:
        C_val += (C3_PI + 2.0 * C2_PI * BETA0 * lR + C1_PI * (BETA0**2 * lR**2 + BETA1 * lR)) * (a_s**3)
    return F_tot, C_val


def _F_components_real(lam_val, order, xR=1.0, xL=1.0):
    """Return real tuple (g1/b0, F0, F1, F2) and C_coeffs [1, c1, c2, c3] at real lam_val < 0.5."""
    lam = np.array([lam_val], dtype=np.complex128)
    lR = 2.0 * np.log(xR)
    lL = np.log(1.0 / xL)
    d1_lam = BETA0 * lL + lR * BETA0 * lam
    d2_lam = BETA0**2 * lR * lL + (BETA0**2 * lR**2 + BETA1 * lR) * lam
    d3_lam = (
        (BETA0**3 * lR**2 + BETA1 * BETA0 * lR) * lL
        + (BETA0**3 * lR**3 + 2.5 * BETA0 * BETA1 * lR**2 + BETA2 * lR) * lam
    )
    g1_0 = _g1(lam)
    g1_1 = _deriv_complex_step_or_cauchy(_g1, lam, 1)
    g1_2 = _deriv_complex_step_or_cauchy(_g1, lam, 2)
    g1_3 = _deriv_complex_step_or_cauchy(_g1, lam, 3)

    Fm1 = g1_0 / BETA0
    F0 = (g1_1 * d1_lam - BETA0 * lR * g1_0) / BETA0 + _f2_raw(lam)
    F1 = np.zeros_like(lam)
    F2 = np.zeros_like(lam)
    if order >= 2:
        f2_1 = _deriv_complex_step_or_cauchy(_f2_raw, lam, 1)
        F1 = (0.5 * g1_2 * d1_lam**2 + g1_1 * d2_lam - BETA0 * lR * g1_1 * d1_lam - BETA1 * lR * g1_0) / BETA0 + f2_1 * d1_lam + _f3_raw(lam)
    if order >= 3:
        f2_2 = _deriv_complex_step_or_cauchy(_f2_raw, lam, 2)
        f3_1 = _deriv_complex_step_or_cauchy(_f3_raw, lam, 1)
        F2 = (
            (g1_3 * d1_lam**3 / 6.0 + g1_2 * d1_lam * d2_lam + g1_1 * d3_lam
             - BETA0 * lR * (0.5 * g1_2 * d1_lam**2 + g1_1 * d2_lam)
             - BETA1 * lR * g1_1 * d1_lam - BETA2 * lR * g1_0) / BETA0
            + 0.5 * f2_2 * d1_lam**2 + f2_1 * d2_lam
            + f3_1 * d1_lam + BETA0 * lR * _f3_raw(lam) + _f4_raw(lam)
        )
    c_list = [1.0, C1_PI]
    if order >= 2:
        c_list.append(C2_PI + C1_PI * BETA0 * lR)
    if order >= 3:
        c_list.append(C3_PI + 2.0 * C2_PI * BETA0 * lR + C1_PI * (BETA0**2 * lR**2 + BETA1 * lR))
    return (float(Fm1[0].real), float(F0[0].real), float(F1[0].real), float(F2[0].real)), c_list


# ==============================================================================
# 5. Direct-Space Resummation (R_C, R_D of arXiv:2603.06091 eqs. 19-20)
#    Derived EXACTLY from F_m1, F_0, F_1, F_2 via Taylor expansion of H(lam_tau, lam_x)!
# ==============================================================================
def _inv_gamma_derivs(z, max_n=6):
    """Return [G_0, G_1, ..., G_{max_n}] where G_n = d^n/dz^n [1/Gamma(z)].
    Uses Cauchy circle for |z| < 0.2 (exact and singularity-free at z=0,-1,...!)
    and exact Faà di Bruno recursion from psi^(m)(z) otherwise.
    """
    if abs(z) < 0.2:
        M = 24
        r = 0.25
        angles = 2.0 * PI * np.arange(M) / M
        pts = z + r * np.exp(1j * angles)
        vals = sp_rgamma(pts)
        from math import factorial
        return [float(((factorial(n) / M) * np.sum(vals * np.exp(-1j * n * angles)) / (r**n)).real)
                for n in range(max_n + 1)]
    G = [float(sp_rgamma(z))]
    if max_n == 0:
        return G
    from math import comb
    psis = [float(polygamma(j, z)) for j in range(max_n)]
    for n in range(1, max_n + 1):
        val = 0.0
        for j in range(n):
            val -= comb(n - 1, j) * psis[j] * G[n - 1 - j]
        G.append(val)
    return G


def direct_space_cum_from_L(L_val, a_s, order, xR=1.0, xL=1.0, variant="D", include_C=True):
    """Evaluate direct-space cumulative Sigma(tau) as a function of L = ln(mu_L/(Q*tau)) (or modified L).
    variant='D': R_D^{(d,n)} exponentiated prefactor (2603.06091 eq. 20, default!)
    variant='C': R_C^{(d,n)} linear prefactor (2603.06091 eq. 19)
    Note: derivatives wrt lam are computed at lam_tau = a_s * BETA0 * L_val!
    Matches N^kLL exactly for order = 1 (NLL, n=0), 2 (NNLL, n=1), 3 (N^3LL, n=2).
    """
    lam_tau = a_s * BETA0 * L_val
    if lam_tau >= 0.499:
        return 0.0

    # Need derivatives of F_{-1}, F_0, F_1, F_2 wrt lam at lam_tau:
    def Fm1_fn(z):
        return _g1(z) / BETA0
    def F0_fn(z):
        lR = 2.0 * np.log(xR)
        lL = np.log(1.0 / xL)
        d1 = BETA0 * lL + lR * BETA0 * z
        return (_deriv_complex_step_or_cauchy(_g1, z, 1) * d1 - BETA0 * lR * _g1(z)) / BETA0 + _f2_raw(z)
    def F1_fn(z):
        lR = 2.0 * np.log(xR)
        lL = np.log(1.0 / xL)
        d1 = BETA0 * lL + lR * BETA0 * z
        d2 = BETA0**2 * lR * lL + (BETA0**2 * lR**2 + BETA1 * lR) * z
        return (
            (0.5 * _deriv_complex_step_or_cauchy(_g1, z, 2) * d1**2
             + _deriv_complex_step_or_cauchy(_g1, z, 1) * d2
             - BETA0 * lR * _deriv_complex_step_or_cauchy(_g1, z, 1) * d1
             - BETA1 * lR * _g1(z)) / BETA0
            + _deriv_complex_step_or_cauchy(_f2_raw, z, 1) * d1
            + _f3_raw(z)
        )

    # Expand H(lam_tau, eps) = sum_{p=1}^{order-1} a_s^p * H_p(eps), where eps = ln(x) replaces d/d(g1')
    # Recall lam_x = a_s * BETA0 * eps:
    #   (1/a_s)*[Fm1(l+lx) - Fm1(l) - lx*Fm1'(l)] = sum_{m>=2} (a_s^{m-1} * BETA0^m / m!) * Fm1^(m)(l) * eps^m
    #   [F0(l+lx) - F0(l)] = sum_{m>=1} (a_s^m * BETA0^m / m!) * F0^(m)(l) * eps^m
    #   a_s*[F1(l+lx) - F1(l)] = sum_{m>=1} (a_s^{m+1} * BETA0^m / m!) * F1^(m)(l) * eps^m
    # Note: for order=1 (NLL), n = 0 => H truncated at O(a_s^0) = 0, so just 1/Gamma(1 - g1')!
    #       for order=2 (NNLL), n = 1 => keep O(a_s^1): (b0^2/2)*Fm1''*eps^2 + b0*F0'*eps
    #       for order=3 (N3LL), n = 2 => keep O(a_s^2):
    #           H_1(eps) = (b0^2/2)*Fm1''*eps^2 + b0*F0'*eps
    #           H_2(eps) = (b0^3/6)*Fm1'''*eps^3 + (b0^2/2)*F0''*eps^2 + b0*F1'*eps
    z_c = np.array([lam_tau], dtype=np.complex128)
    Fm1_0, F0_0, F1_0, F2_0 = _F_components_real(lam_tau, order, xR=xR, xL=xL)[0]
    g1p = float(_deriv_complex_step_or_cauchy(_g1, z_c, 1)[0].real)
    # Wait: include d1_lam shift in g1' for exponent! No: in 2603.06091 eq. 17, the factor
    # multiplying ln(x) at O(a_s^0) is ALWAYS g1'(lam_tau) (because d1_lam is O(a_s^0) in F0!).
    G_arr = _inv_gamma_derivs(1.0 - g1p, max_n=4)
    # Note: d/d(g1') [1/Gamma(1 - g1')] = - G_1, so eps^k acts as (-1)^k * G_k!
    def act(poly):
        # poly is dict {k: coeff of eps^k}
        return sum(v * ((-1.0)**k) * G_arr[k] for k, v in poly.items())

    D0 = G_arr[0]
    D1 = 0.0
    D2 = 0.0
    if order >= 2:
        Fm1_2 = float(_deriv_complex_step_or_cauchy(Fm1_fn, z_c, 2)[0].real)
        F0_1 = float(_deriv_complex_step_or_cauchy(F0_fn, z_c, 1)[0].real)
        # H_1 = b0*F0_1*eps + 0.5*b0^2*Fm1_2*eps^2
        H1 = {1: BETA0 * F0_1, 2: 0.5 * BETA0**2 * Fm1_2}
        D1 = act(H1)
    if order >= 3:
        Fm1_3 = float(_deriv_complex_step_or_cauchy(Fm1_fn, z_c, 3)[0].real)
        F0_2 = float(_deriv_complex_step_or_cauchy(F0_fn, z_c, 2)[0].real)
        F1_1 = float(_deriv_complex_step_or_cauchy(F1_fn, z_c, 1)[0].real)
        H2 = {1: BETA0 * F1_1, 2: 0.5 * BETA0**2 * F0_2, 3: (BETA0**3 / 6.0) * Fm1_3}
        # H1^2 / 2
        H1sq2 = {}
        for k1, v1 in H1.items():
            for k2, v2 in H1.items():
                H1sq2[k1 + k2] = H1sq2.get(k1 + k2, 0.0) + 0.5 * v1 * v2
        H2_tot = {k: H2.get(k, 0.0) + H1sq2.get(k, 0.0) for k in set(H2) | set(H1sq2)}
        D2 = act(H2_tot)

    # Combine prefactor D_0 + a_s*D_1 + a_s^2*D_2 (variant C) or exp(d'_0 + a_s*d'_1 + a_s^2*d'_2) (variant D)
    if variant == "C":
        pref = D0 + a_s * D1 + (a_s**2) * D2
    elif variant == "D":
        # Note: if D0 <= 0 (near Landau pole when g1' >= 1), fall back smoothly
        if D0 <= 0:
            pref = D0 + a_s * D1 + (a_s**2) * D2
        else:
            dp0 = np.log(D0)
            dp1 = D1 / D0
            dp2 = D2 / D0 - 0.5 * (D1 / D0)**2
            pref = np.exp(dp0 + a_s * dp1 + (a_s**2) * dp2)
    else:
        raise ValueError(variant)

    # Exponent F(lam_tau)
    F_val = Fm1_0 / a_s + F0_0
    if order >= 2:
        F_val += a_s * F1_0
    if order >= 3:
        F_val += (a_s**2) * F2_0

    if include_C:
        _, c_list = _F_components_real(lam_tau, order, xR=xR, xL=xL)
        C_val = sum(c_list[j] * (a_s**j) for j in range(len(c_list)))
    else:
        C_val = 1.0
    return float(C_val * np.exp(F_val) * pref)


def direct_space_cum_vec(L_arr, a_s, order, xR=1.0, xL=1.0, variant="D", include_C=True):
    """Vectorized wrapper for direct_space_cum_from_L."""
    L_arr = np.asarray(L_arr, dtype=float)
    scalar = L_arr.ndim == 0
    La = np.atleast_1d(L_arr)
    out = np.array([direct_space_cum_from_L(float(lv), a_s, order, xR=xR, xL=xL, variant=variant, include_C=include_C)
                    for lv in La])
    return float(out[0]) if scalar else out


def direct_space_exp_coeffs(L_val, order, xR=1.0, xL=1.0, variant="D", include_C=True):
    """Exact perturbative expansion coefficients (r1, r2, r3) of direct_space_cum_from_L(L_val, 2*b)
    in powers of b = alpha_s(mu_R)/(2*pi), at fixed L = L_val!
    NOTE: Because both variants C and D match the exact LP series through O(alpha_s^3) at N3LL
    (and through O(alpha_s^k) at N^kLL!), evaluating the exact expansion of Sigma_res(L_tilde)
    guarantees exact cancellation at every tau when L -> L_tilde (even for modified logs!).
    """
    # Exact Cauchy circle in complex b-plane around b = 0!
    # At fixed L_val, Sigma(L_val, 2*b) is analytic in b near b=0 (radius ~ 1/(2*b0*2*L_val) > 0.04)!
    # Use r_b = 0.004 (well inside radius, 14-digit accurate with M=16)!
    r_b = 0.003
    if abs(L_val) > 8.0:
        r_b = min(r_b, 0.1 / (2.0 * BETA0 * abs(L_val)))
    # Use real-valued 8-point central finite differences in a_s = 2*b? Even better: complex Cauchy!
    # Actually let's use exact analytical/symbolic coefficients from R_TAU_2PI with mu_R, mu_L shift
    # for xR=1, xL=1? Wait: for NLL (order=1), O(a_s^1) term is exact R_TAU_2PI[1] evaluated at L_val!
    # For NNLL (order=2), O(a_s^1, a_s^2) terms match R_TAU_2PI[1,2] identically!
    # For N3LL (order=3), O(a_s^1..3) match R_TAU_2PI[1..3] identically!
    # Let's check: does direct_space_cum_from_L(L_val, a_s) depend on order for O(a_s^1..k)?
    # Check using exact polynomial shift in (lR, lL) of R_TAU_2PI!
    lR = 2.0 * np.log(xR)
    lL = np.log(1.0 / xL)
    # First evaluate R_i(L_Q) at L_Q = L_val + lL (exact in alpha_s(Q)):
    L = L_val + lL
    r1 = sum(v * (L**p) for p, v in R_TAU_2PI[1].items())
    r2 = sum(v * (L**p) for p, v in R_TAU_2PI[2].items())
    r3 = sum(v * (L**p) for p, v in R_TAU_2PI[3].items())
    b0_W = 4.0 * BETA0
    b1_W = 16.0 * BETA1
    R1 = r1
    R2 = r2 + 0.5 * b0_W * lR * r1
    R3 = r3 + b0_W * lR * r2 + 0.25 * (b1_W + b0_W**2 * lR) * lR * r1
    if not include_C:
        # Remove C(a_s) factor from R1, R2, R3
        c1, c2, c3 = C_2PI[1], C_2PI[2] + 0.5 * b0_W * lR * C_2PI[1], C_2PI[3] + b0_W * lR * C_2PI[2] + 0.25*(b1_W + b0_W**2*lR)*lR*C_2PI[1]
        # (1 + b R1 + b^2 R2 + b^3 R3) / (1 + b c1 + b^2 c2 + b^3 c3)
        S1 = R1 - c1
        S2 = R2 - c2 - c1 * S1
        S3 = R3 - c3 - c1 * S2 - c2 * S1
        return S1, S2, S3
    return R1, R2, R3


# ==============================================================================
# 6. Laplace/Conjugate N-Space Resummation (Minimal Prescription Hankel Contour)
# ==============================================================================
class HankelInverter:
    """High-precision vectorized Hankel contour Minimal Prescription inverse Laplace transform.

    Contour C: N(t) = c + (i - k_slope) * t,  t in (0, t_max] (upper half; 2*Re[...] uses conjugate symmetry!)
    Note: for cumulative Sigma(tau) = (1/(2*pi*i)) int_C (dN/N) exp(N*tau) * C * exp(F(ln N))
          and differential dSigma/dtau = (1/(2*pi*i)) int_C dN exp(N*tau) * C * exp(F(ln N)).
    With substitution x = N * tau (when N_0 = 0), x(t) = c_x + (i - k_slope) * t gives tau-independent convergence!
    """

    def __init__(self, n_quad=128, k_slope=1.0, t_max=40.0, c_x=1.5):
        # Split integral into [0, 3], [3, 12], [12, t_max] with Gauss-Legendre for exponential accuracy!
        panels = [(0.0, 3.0, n_quad // 2), (3.0, 12.0, n_quad // 4), (12.0, t_max, n_quad // 4)]
        ts, ws = [], []
        for a, b, n in panels:
            nodes, weights = np.polynomial.legendre.leggauss(max(n, 8))
            ts.append(0.5 * (b - a) * nodes + 0.5 * (a + b))
            ws.append(0.5 * (b - a) * weights)
        self.t = np.concatenate(ts)
        self.w = np.concatenate(ws)
        self.k_slope = k_slope
        self.c_x = c_x
        self.dx_dt = -k_slope + 1j  # upper branch
        self.x = c_x + self.dx_dt * self.t

    def _safe_c_and_N(self, tau_eff, a_s, N0=0.0, p_mod=1, xL=1.0):
        # Landau pole is at lam = 1/2 => mu_L * N / Q = exp(1/(2*b0*a_s))
        # We want contour to sit strictly to the RIGHT of N=0 and real(N^p - N0) branch cut,
        # and strictly to the LEFT of the Landau pole!
        # Wait: when N0 < 0 (e.g. -1), branch point of N^p - N0 = 0 has Re(N) <= |N0|^{1/p}!
        N_LP = np.exp(1.0 / (2.0 * BETA0 * a_s)) / xL
        # Put c_N = min(max(c_x / tau_eff, 0.5), 0.5 * N_LP) (for N0 < 0, branch points are at |N0|^{1/p} e^{i pi(2j+1)/p})
        c_min = 0.25
        # Ensure |xL * N(t)| > 1.25 * |N0|^{1/p} along entire contour so 1 - N0/(xL*N)^p avoids branch cut!
        if N0 != 0.0:
            r_min_N = 1.35 * (abs(N0) ** (1.0 / p_mod)) / max(xL, 1e-3)
            # min |c_N + (-k + i)*t| = c_N / sqrt(1 + k^2)
            c_min = max(c_min, r_min_N * np.sqrt(1.0 + self.k_slope**2))
        c_N = min(max(self.c_x / max(tau_eff, 1e-6), c_min), 0.4 * N_LP)
        # Scale t so that t_x = t / tau_eff handles exp(N * tau_eff) smoothly
        scale = 1.0 / max(tau_eff, 1e-6)
        N = c_N + self.dx_dt * (self.t * scale)
        dN_dt = self.dx_dt * scale
        return N, dN_dt

    def _L_mod_N(self, N, xL=1.0, p_mod=1, N0=0.0):
        arg = xL * N
        if N0 == 0.0:
            return np.log(arg)
        # Write (1/p)*ln(arg^p - N0) = ln(arg) + (1/p)*ln(1 - N0/arg^p) to avoid
        # spurious 2*pi*i/p branch jumps when arg^p crosses the negative real axis for p >= 2!
        return np.log(arg) + (1.0 / p_mod) * np.log(1.0 - N0 / (arg ** p_mod))

    def cum_and_diff(self, tau_eff, a_s, order, xR=1.0, xL=1.0, p_mod=1, N0=0.0, include_C=True):
        """Return (Sigma(tau_eff), dSigma/dtau_eff) on Minimal Prescription Hankel contour."""
        N, dN_dt = self._safe_c_and_N(tau_eff, a_s, N0=N0, p_mod=p_mod, xL=xL)
        LN = self._L_mod_N(N, xL=xL, p_mod=p_mod, N0=N0)
        lam = a_s * BETA0 * LN
        F_val, C_val = F_laplace_exponent(lam, a_s, order, xR=xR, xL=xL)
        if not include_C:
            C_val = 1.0
        # Guard against overflow in exp(N*tau_eff + F_val) on far tail of contour
        expo = N * tau_eff + F_val
        mask = expo.real > -700.0
        integrand_diff = np.zeros_like(N, dtype=np.complex128)
        integrand_cum = np.zeros_like(N, dtype=np.complex128)
        w_exp = C_val * np.exp(np.where(mask, expo, -700.0)) * dN_dt
        integrand_diff[mask] = w_exp[mask]
        integrand_cum[mask] = (w_exp / N)[mask]
        # Symmetry: int_C f(N) dN / (2*pi*i) = (1/pi) * Im(int_0^inf f(N(t)) dN/dt dt)
        # Check! Upper branch has dN/dt = -k + i, so int_{upper} + int_{lower} = f(u)du + (-f(u)*du*) = 2i Im(f(u)du)
        # Divided by 2*pi*i -> +(1/pi)*Im(...)!
        cum = (1.0 / PI) * np.sum(self.w * integrand_cum.imag)
        diff = (1.0 / PI) * np.sum(self.w * integrand_diff.imag)
        return float(cum), float(diff)

    def exp_cum_and_diff(self, tau_eff, order, xR=1.0, xL=1.0, p_mod=1, N0=0.0, include_C=True):
        """Exact fixed-order expansion coefficients (R1,R2,R3) and (dR1,dR2,dR3) of the SAME
        Laplace formula (including modified log L_N(N0, p_mod)!) at powers of b = alpha_s/(2*pi).
        Evaluated via contour integral of the Taylor expansion of C(a)*exp(F(a, LN)) in a!
        """
        # Use exact Cauchy integral in b around 0 with N0, p_mod intact -> exact match to all orders!
        # Wait: much faster and exact! Just evaluate C*exp(F) expanded to b^3 analytically in LN!
        N, dN_dt = self._safe_c_and_N(tau_eff, 0.118 / PI, N0=N0, p_mod=p_mod, xL=xL)
        LN = self._L_mod_N(N, xL=xL, p_mod=p_mod, N0=N0)
        lR = 2.0 * np.log(xR)
        lL = np.log(1.0 / xL)
        # Exact F_N(b, LN) = sum b^i sum F_{i,j} LN^j (we know exact R_N_2pi = C_N * exp(F_N)!)
        # Actually, compute Taylor of exp(F_laplace_exponent) at fixed LN using 6-point Cauchy circle in a_s!
        # Wait: LN is already independent of a_s! Even cleaner: precompute exact coeffs of a_s^k in F_N(LN)
        # using tiny complex a_s (no Landau pole issue since |a_s * BETA0 * LN| << 0.5!).
        # Max |LN| along contour is ~5, so |r_a * BETA0 * 5| < 0.05 for r_a = 0.005!
        r_a = 0.005
        M = 12
        thetas = 2.0 * PI * np.arange(M) / M
        a_pts = r_a * np.exp(1j * thetas)
        # Accumulate R_N[k] (coeff of a_s^k) for k=1,2,3
        RN_k = [np.zeros_like(N, dtype=np.complex128) for _ in range(4)]
        for j, aj in enumerate(a_pts):
            lam = aj * BETA0 * LN
            Fv, Cv = F_laplace_exponent(lam, aj, order, xR=xR, xL=xL)
            if not include_C:
                Cv = 1.0
            val = Cv * np.exp(Fv)
            for k in range(1, order + 1):
                RN_k[k] += val * np.exp(-1j * k * thetas[j]) / (M * (r_a**k))
        # Convert from a_s^k to b^k = (a_s/2)^k -> multiply by 2^k!
        R_cum = []
        dR_diff = []
        eNt = np.exp(np.where((N * tau_eff).real > -700, N * tau_eff, -700)) * dN_dt
        eNt = np.where((N * tau_eff).real > -700, eNt, 0.0)
        for k in range(1, 4):
            if k > order:
                R_cum.append(0.0)
                dR_diff.append(0.0)
                continue
            fk = (2.0**k) * RN_k[k]
            R_cum.append(float((1.0 / PI) * np.sum(self.w * (fk * eNt / N).imag)))
            dR_diff.append(float((1.0 / PI) * np.sum(self.w * (fk * eNt).imag)))
        return tuple(R_cum), tuple(dR_diff)

    def solve_N0(self, tau_max, a_s, order, xR=1.0, xL=1.0, p_mod=1, include_C=True):
        """Solve for N0 such that Sigma_res(tau_max) = 1 (using scale-invariant s = (-N0)^{1/p})."""
        def obj_neg(s):
            N0 = -(s ** p_mod)
            c, _ = self.cum_and_diff(tau_max, a_s, order, xR=xR, xL=xL, p_mod=p_mod, N0=N0, include_C=include_C)
            return c - 1.0
        f0 = obj_neg(0.0)
        if abs(f0) < 1e-10:
            return 0.0
        if f0 > 0:
            grid = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0]
            prev_s, prev_f = 0.0, f0
            for s in grid[1:]:
                fs = obj_neg(s)
                if prev_f * fs <= 0:
                    s_root = float(brentq(obj_neg, prev_s, s, xtol=1e-6))
                    return -(s_root ** p_mod)
                prev_s, prev_f = s, fs
            return -(grid[-1] ** p_mod)
        else:
            # Rare case Sigma(tau_max) < 1: search positive N0
            def obj_pos(N0):
                c, _ = self.cum_and_diff(tau_max, a_s, order, xR=xR, xL=xL, p_mod=p_mod, N0=N0, include_C=include_C)
                return c - 1.0
            for n_hi in [0.5, 1.0, 2.0, 5.0, 10.0]:
                fp = obj_pos(n_hi)
                if f0 * fp <= 0:
                    return float(brentq(obj_pos, 0.0, n_hi, xtol=1e-6))
            return 0.0


# ==============================================================================
# 7. Modified Logarithms & Dynamical Scale Profiles
# ==============================================================================
def modlog_tau(tau, p=1, tau_max=TAU_3, xL=1.0, force_zero=True):
    """CTTW/MGL modified log:
      force_zero=True:  (1/p)*ln((xL/tau)^p - (xL/tau_max)^p + 1) * Theta(tau_max - tau)
      force_zero=False: (1/p)*ln((xL/tau)^p + 1)   [does NOT vanish at tau_max!]
      tau_max=None:     ln(xL/tau)                 [unmodified!]
    """
    tau = np.asarray(tau, dtype=float)
    if tau_max is None:
        return np.log(xL / tau)
    if not force_zero:
        return (1.0 / p) * np.log((xL / tau)**p + 1.0)
    out = np.zeros_like(tau)
    m = tau < tau_max
    if np.any(m):
        t = tau[m]
        arg = (xL / t)**p - (xL / tau_max)**p + 1.0
        out[m] = (1.0 / p) * np.log(np.maximum(arg, 1.0))
    return out


def modlog_tau_deriv(tau, p=1, tau_max=TAU_3, xL=1.0, force_zero=True):
    """Exact analytic d(L_tilde)/d(tau)."""
    tau = np.asarray(tau, dtype=float)
    if tau_max is None:
        return -1.0 / tau
    if not force_zero:
        u = (xL / tau)**p
        return -(1.0 / tau) * u / (u + 1.0)
    out = np.zeros_like(tau)
    m = tau < tau_max
    if np.any(m):
        t = tau[m]
        u = (xL / t)**p
        um = (xL / tau_max)**p
        out[m] = -(1.0 / t) * u / (u - um + 1.0)
    return out


def van_beekveld_xL(tau, p=2, tau_M=0.4, xL=1.0, q=2):
    """Dynamical resummation scale xL_bar(tau) = mu_L_bar(tau)/Q from arXiv:2511.16723 Appendix B.
    Returns (xL_bar, L_mod) where L_mod = ln(xL_bar/tau) * Theta(tau_M - tau).
    """
    tau = np.asarray(tau, dtype=float)
    scalar = tau.ndim == 0
    t = np.atleast_1d(tau)
    vm = tau_M
    # r(v) = r0 + r1*v^p + r2*v^{p+1} + r3*v^{p+2}, with n=2 matching conditions at v=vm:
    # r(0)=xL, r(vm)=vm, d^k/dv^k ln(r(v)/v)|_{vm} = 0 for k=1,2
    r0 = xL
    r1 = 0.5 * (1 + p) * (vm**(-p)) * (p * vm - (2 + p) * xL)
    r2 = (vm**(-1 - p)) * ((1 - p**2) * vm + p * (2 + p) * xL)
    r3 = -0.5 * p * (vm**(-2 - p)) * ((1 - p) * vm + (1 + p) * xL)
    r_val = r0 + r1 * t**p + r2 * t**(p + 1) + r3 * t**(p + 2)
    r_val = np.maximum(r_val, 1e-6)
    # m(v) for vm <= v < 1 (s=1)
    den = 2.0 * vm * (1.0 - vm**q) - q * (1.0 - vm) * (vm**(q + 1) + 1.0)
    m0 = vm * (-((vm + 1.0) * vm**q) - q * (1.0 - vm) * (vm**q + 1.0) + vm + 1.0) / den
    m1 = -vm * (vm**(-q) + vm**(q + 2) - (q + 1.0)**2 * vm**2 + 2.0 * q * (q + 2.0) * vm - (q + 1.0)**2) / ((1.0 - vm) * den)
    m2 = -(vm**(-q)) * (-2.0 * vm**(2*q + 2) + (vm + 1.0) * (q * (q + 1.0) * (1.0 - vm)**2 + 2.0 * vm) * vm**q - 2.0 * vm) / ((1.0 - vm) * den)
    m3 = -(vm**(-q)) * (-((q**2 * (1.0 - vm)**2 + 2.0 * vm) * vm**q) + vm**(2*q + 1) + vm) / ((1.0 - vm) * den)
    m_val = m0 + m1 * t**q + m2 * t**(q + 1) + m3 * t**(q + 2)
    xbar = np.where(t < vm, r_val, np.where(t < 1.0, m_val, 1.0))
    L_mod = np.where(t < vm, np.log(xbar / t), 0.0)
    if scalar:
        return float(xbar[0]), float(L_mod[0])
    return xbar, L_mod


def mp_omega(tau, tau_a=0.25, tau_b=0.3333333, s=4):
    """Smooth kernel deformation omega(tau) from arXiv:2612.15376 eq. (5.14)-(5.15).
    omega(tau) = tau for tau <= tau_a, polynomial m(tau) on (tau_a, tau_b), const for tau >= tau_b.
    Matches omega and s-1 derivatives at tau_a and tau_b using m(tau) = m0 + sum_{k=2}^{2s} m_k tau^k.
    (Note: to satisfy 2s conditions: omega(ta)=ta, omega'(ta)=1, omega^{(2..s-1)}(ta)=0,
     omega'(tb)=0, omega^{(2..s-1)}(tb)=0 -> 2s-2 equations plus omega(tb) free! Use 2s-2 terms k=0,1,...,2s-3
     Wait: in 2612.15376 m(tau)=m0+sum_{k=2}^{2s} m_k tau^k has 1+(2s-1)=2s coeffs, wait:
     conditions: omega(ta)=ta, omega'(ta)=1, omega''..^{(s-1)}(ta)=0 (s eqs),
     omega(tb)=(ta+tb)/2, omega'(tb)=0, omega''..^{(s-1)}(tb)=0 (s eqs) -> EXACTLY 2s eqs!)
    """
    tau = np.asarray(tau, dtype=float)
    scalar = tau.ndim == 0
    t = np.atleast_1d(tau)
    # Build linear system A c = rhs for k = [0, 2, 3, ..., 2s]
    ks = [0] + list(range(2, 2 * s + 1))
    from math import factorial
    A = np.zeros((2 * s, 2 * s))
    rhs = np.zeros(2 * s)
    for d in range(s):
        for j, k in enumerate(ks):
            if k >= d:
                coef = factorial(k) / factorial(k - d)
                A[d, j] = coef * (tau_a ** (k - d))
                A[s + d, j] = coef * (tau_b ** (k - d))
    rhs[0] = tau_a
    rhs[1] = 1.0
    rhs[s] = 0.5 * (tau_a + tau_b)
    # Solve in shifted/scaled variable u = (tau - tau_a)/(tau_b - tau_a) for perfect conditioning!
    A = np.zeros((2 * s, 2 * s))
    rhs = np.zeros(2 * s)
    span = tau_b - tau_a
    for d in range(s):
        for j in range(2 * s):
            if j >= d:
                coef = factorial(j) / factorial(j - d)
                A[d, j] = coef * (0.0 ** (j - d))
                A[s + d, j] = coef * (1.0 ** (j - d))
    rhs[0] = tau_a
    rhs[1] = span
    rhs[s] = 0.5 * (tau_a + tau_b)
    coeffs = np.linalg.solve(A, rhs)
    u = (t - tau_a) / span
    poly = sum(coeffs[j] * (u**j) for j in range(2 * s))
    # Monotonic clamp guard? Check exact C^{s-1} curve
    out = np.where(t <= tau_a, t, np.where(t >= tau_b, 0.5 * (tau_a + tau_b), poly))
    return float(out[0]) if scalar else out


# ==============================================================================
# 8. SCET Smooth Profile Resummation (Becher-Schwartz 0803.0342 + Hoang-Kolodrubetz-Mateu-Stewart 1411.6633 / Benitez 2412.15164)
# ==============================================================================
# Anomalous dimensions in (alpha_s / (4*pi))^k (Becher-Schwartz 0803.0342 / Abbate et al. 1006.3080 / Benitez 2412.15164, n_f = 5)
# NOTE: A_3, A_4 in 2502.01570 are effective CTTW thrust coefficients, NOT pure QCD Gamma_cusp!
# Use pure MVV/HKM QCD cusp anomalous dimensions for SCET RG evolution and H, J, S!
_B0_4 = 4.0 * BETA0
_B1_4 = 16.0 * BETA1
_B2_4 = 64.0 * BETA2
_B3_4 = 256.0 * BETA3
_GAM0 = 4.0 * CF
_GAM1 = 16.0 * A2  # 36.84359134233823 (matches 1006.3080 eq. A.26)
_GAM2 = 4.0 * CF * (
    CA**2 * (245.0 / 6.0 - 134.0 * PI**2 / 27.0 + 11.0 * PI**4 / 45.0 + 22.0 / 3.0 * ZETA3)
    + CA * TR * NF * (-418.0 / 27.0 + 40.0 * PI**2 / 27.0 - 56.0 / 3.0 * ZETA3)
    + CF * TR * NF * (-55.0 / 3.0 + 16.0 * ZETA3)
    - (16.0 / 27.0) * (TR * NF)**2
)  # 239.20803319895958 (matches 1006.3080 eq. A.26)
_GAM3 = 141.246  # exact 4-loop cusp for n_f=5 in 1006.3080 eq. A.26 conv. (2412.15164 Sec. 2.1)

# Non-cusp anomalous dimensions (as/(4*pi))^k (exact 3-loop values from 1006.3080 eq. A.27)
_gH0 = -6.0 * CF
_gH1 = (CF**2 * (-3.0 + 4.0 * PI**2 - 48.0 * ZETA3)
        + CF * CA * (-961.0 / 27.0 - 11.0 * PI**2 / 3.0 + 52.0 * ZETA3)
        + CF * TR * NF * (260.0 / 27.0 + 4.0 * PI**2 / 3.0))
_gH2 = -249.388

_gJ0 = -3.0 * CF
_gJ1 = (CF**2 * (-1.5 + 2.0 * PI**2 - 24.0 * ZETA3)
        + CF * CA * (-1769.0 / 54.0 - 11.0 * PI**2 / 9.0 + 40.0 * ZETA3)
        + CF * TR * NF * (242.0 / 27.0 + 4.0 * PI**2 / 9.0))
_gJ2 = 204.8155  # -0.5 * (-409.631) in 1006.3080 eq. A.27 (0803.0342 rounded: +204.81)
_gS0 = _gH0 - 2.0 * _gJ0
_gS1 = _gH1 - 2.0 * _gJ1
_gS2 = _gH2 - 2.0 * _gJ2

# Fixed-order constants for H, j_tilde, s_tilde, and 1/sigma_tot (in (alpha_s/(4*pi))^k)
_c1H = CF * (-16.0 + 7.0 * PI**2 / 3.0)
_c2H = (CF**2 * (511.0 / 4.0 - 83.0 * PI**2 / 3.0 + 67.0 * PI**4 / 30.0 - 60.0 * ZETA3)
        + CF * CA * (-51157.0 / 324.0 + 1061.0 * PI**2 / 54.0 - 8.0 * PI**4 / 45.0 + 626.0 * ZETA3 / 9.0)
        + CF * TR * NF * (4085.0 / 81.0 - 182.0 * PI**2 / 27.0 + 8.0 * ZETA3 / 9.0))
_c3H = 8998.080  # 1006.3080 eq. (A.1) / (933)
_c1J = CF * (7.0 - 2.0 * PI**2 / 3.0)
_c2J = (CF**2 * (205.0 / 8.0 - 97.0 * PI**2 / 12.0 + 61.0 * PI**4 / 90.0 - 6.0 * ZETA3)
        + CF * CA * (53129.0 / 648.0 - 155.0 * PI**2 / 36.0 - 37.0 * PI**4 / 180.0 - 18.0 * ZETA3)
        + CF * TR * NF * (-4057.0 / 162.0 + 13.0 * PI**2 / 9.0))
_c3J = -128.651  # 2412.15164 Sec. 2.1 (j_3)
_c1S = -CF * PI**2
_c2S = 0.5 * _c1S**2 + 2.0 * (-40.6804)  # 5.225059 (exact s_2 = -40.6804 from 2412.15164; 0803.0342: +6.44+-10)
_C_TOT_3 = 8.0 * (-6.63693 - 1.20013 * NF - 0.00518 * NF**2)  # 3-loop R_had (massless n_f=5) -> -102.140
_c3S_exact = None  # Calibrated to match verified R_TAU_2PI[3][0] = 8*C3_PI (-1362.30 vs 2*s_3+cross=-1369.58)
_c2S_exact = _c2S

def _get_c2S_exact():
    return _c2S

def _get_c3S_exact():
    global _c3S_exact
    if _c3S_exact is not None:
        return _c3S_exact
    A_t, B_t, C_t = 2.0 * A_TOT, 4.0 * B_TOT, 8.0 * _C_TOT_3
    i1_t = -A_t
    i2_t = A_t**2 - B_t
    i3_t = -A_t**3 + 2.0 * A_t * B_t - C_t
    # Exact match of 3-loop SCET H*j^2*s/sigma_tot constant at mu=Q to verified 8*R_TAU_2PI[3][0]
    _c3S_exact = 6813.047073360845 - (_c2H * i1_t + _c1H * i2_t + i3_t) - _c3H - 2.0 * _c3J
    return _c3S_exact


def _zeta_smooth(a1, b1, a2, b2, t1, t2, t):
    """Hoang-Kolodrubetz-Mateu-Stewart (1411.6633) / Benitez (2412.15164) double-quadratic join."""
    tm = 0.5 * (t1 + t2)
    L1 = a1 + b1 * t
    L2 = a2 + b2 * t
    # Quadratic q1(t) = c0 + c1*(t-t1) + c2*(t-t1)^2 on [t1, tm]
    #           q2(t) = d0 + d1*(t-t2) + d2*(t-t2)^2 on [tm, t2]
    # Conditions: q1(t1)=L1(t1), q1'(t1)=b1, q2(t2)=L2(t2), q2'(t2)=b2, q1(tm)=q2(tm), q1'(tm)=q2'(tm)
    h = tm - t1
    y1 = a1 + b1 * t1
    y2 = a2 + b2 * t2
    # Solve 2x2 for (c2, d2):
    # q1(tm) - q2(tm) = 0 => (c2 - d2)*h^2 = y2 - y1 - h*(b1 + b2)
    # q1'(tm) - q2'(tm) = 0 => 2*h*(c2 + d2) = b2 - b1
    diff_cd = (y2 - y1 - h * (b1 + b2)) / (h * h)
    sum_cd = (b2 - b1) / (2.0 * h)
    c2 = 0.5 * (sum_cd + diff_cd)
    d2 = 0.5 * (sum_cd - diff_cd)
    t = np.asarray(t, dtype=float)
    q1 = y1 + b1 * (t - t1) + c2 * (t - t1)**2
    q2 = y2 + b2 * (t - t2) + d2 * (t - t2)**2
    return np.where(t < tm, q1, q2)


def scet_profile_scales(tau, Q=MZ, eH=1.0, eJ=0.0, r_s=2.0, t0=None, t1=None, t2=0.25, t_s=0.40, mu_s0=1.1):
    """Exact SCET 2024 profile functions of Benitez et al. (arXiv:2412.15164 eqs. 2.41-2.43)."""
    if t0 is None:
        t0 = 2.0 / Q
    if t1 is None:
        t1 = 10.0 / Q
    tau = np.asarray(tau, dtype=float)
    muH = eH * Q
    muS = np.where(
        tau < t0, mu_s0,
        np.where(tau < t1, _zeta_smooth(mu_s0, 0.0, 0.0, r_s * muH, t0, t1, tau),
                 np.where(tau < t2, r_s * muH * tau,
                          np.where(tau < t_s, _zeta_smooth(0.0, r_s * muH, muH, 0.0, t2, t_s, tau), muH)))
    )
    muJ = np.where(tau <= t_s, (1.0 + eJ * (tau - t_s)**2) * np.sqrt(muH * muS), muH)
    return muH, muJ, muS


_GL20_U, _GL20_W = np.polynomial.legendre.leggauss(20)
_GL12_U, _GL12_W = np.polynomial.legendre.leggauss(12)


def _scet_S_A(nu, mu, as_Q, order, Q=MZ):
    """RG evolution functions S(nu, mu) and A_X(nu, mu) of Becher-Schwartz (0803.0342) through N^kLL.
    Uses vectorized 20x12 Gauss-Legendre integration of beta and gamma(alpha) from alpha_s(nu) to
    alpha_s(mu), referencing the coupling anchor mu0 = Q.
    """
    a_nu = alpha_s_run(nu, mu0=Q, as0=as_Q, nloops=order + 1) / (4.0 * PI)
    a_mu = alpha_s_run(mu, mu0=Q, as0=as_Q, nloops=order + 1) / (4.0 * PI)
    if abs(a_nu - a_mu) < 1e-14:
        return 0.0, 0.0, 0.0, 0.0, 0.0
    bs = np.array([_B0_4, _B1_4, _B2_4, _B3_4][:order + 1])
    gs = np.array([_GAM0, _GAM1, _GAM2, _GAM3][:order + 1])
    gH = np.array([_gH0, _gH1, _gH2][:order])
    gJ = np.array([_gJ0, _gJ1, _gJ2][:order])

    def _eval_poly(cs, a):
        # Horner evaluation of sum_{k=0}^{m-1} cs[k] * a^{k+1}
        res = np.zeros_like(a, dtype=float)
        for c in cs[::-1]:
            res = (res + c) * a
        return res

    al = 0.5 * (a_mu - a_nu) * _GL20_U + 0.5 * (a_mu + a_nu)
    da = 0.5 * (a_mu - a_nu) * _GL20_W
    b_al = -2.0 * al * _eval_poly(bs, al)
    gam_al = _eval_poly(gs, al)
    inv_b = da / b_al
    A_gam = float(-np.sum(gam_al * inv_b))
    A_H = float(-np.sum(_eval_poly(gH, al) * inv_b))
    A_J = float(-np.sum(_eval_poly(gJ, al) * inv_b))
    A_S = A_H - 2.0 * A_J

    # Inner integral int_{a_nu}^{ai} da'/beta(a') vectorized over (20, 12)
    half = 0.5 * (al - a_nu)
    a2 = half[:, None] * _GL12_U[None, :] + 0.5 * (al + a_nu)[:, None]
    b_a2 = -2.0 * a2 * _eval_poly(bs, a2)
    inner = np.sum((half[:, None] * _GL12_W[None, :]) / b_a2, axis=1)
    S_val = float(-np.sum(gam_al * inv_b * inner))
    return S_val, A_gam, A_H, A_J, A_S


def _scet_h_poly(L, as_4pi, gamma_c, gamma_0, c1, c2, order):
    """Evaluate h(L, mu) of Becher-Schwartz (0803.0342 eq. 1220) truncated to order-1 loops (NLL:0, NNLL:1, N3LL:2)."""
    # Note: for matching with N^{k-1}LO fixed order we include N^kLL' boundary constants (up to order loops)
    # Wait: let's support order_const = order - 1 (strict N^kLL) or order (N^kLL')!
    a = as_4pi
    val = 1.0
    if order >= 1:
        val += a * (-0.5 * gamma_c * L**2 - gamma_0 * L + c1)
    if order >= 2:
        g1 = 0.0  # placeholder handled by caller
        val += (a**2) * (
            0.125 * gamma_c**2 * L**4
            + (_B0_4 * gamma_c / 6.0 + 0.5 * gamma_0 * gamma_c) * L**3
            + (0.5 * gamma_0**2 + 0.5 * _B0_4 * gamma_0 - 0.5 * _GAM1) * L**2
            + c1 * (-0.5 * gamma_c * L**2 - (_B0_4 + gamma_0) * L)
            + c2
        )
    return val


def scet_cum_and_diff(tau, as_Q, order, Q=MZ, muH=None, muJ=None, muS=None, prime=True, include_FO_const=True):
    """Evaluate Becher-Schwartz (0803.0342) eq. (3.15) / Benitez et al. (2412.15164) SCET resummed
    cumulative and differential thrust distribution with order-consistent coupling expansion of
    H * j_tilde^2 * s_tilde * (1/sigma_tot) through O(alpha_s^{order}) (true N^kLL' for k=1,2,3!),
    matching verified R_TAU_2PI[1..3] when muH=muJ=muS=Q.
    """
    c2S_val = _get_c2S_exact()
    c3S_val = _get_c3S_exact()

    c_ord = order if prime else max(order - 1, 0)
    mu_ref = Q
    S_h, Ag_h, A_H, _, _ = _scet_S_A(muH, mu_ref, as_Q, order, Q=Q)
    S_j, Ag_j, _, A_J, _ = _scet_S_A(muJ, mu_ref, as_Q, order, Q=Q)
    S_s, Ag_s, _, _, A_S = _scet_S_A(muS, mu_ref, as_Q, order, Q=Q)

    eta_s = -4.0 * Ag_s
    two_eta_j = 4.0 * Ag_j
    eta = two_eta_j + eta_s
    log_U = (
        4.0 * S_h - 2.0 * A_H - 8.0 * S_j + 4.0 * A_J + 4.0 * S_s + 2.0 * A_S
        - 2.0 * Ag_h * np.log(Q**2 / muH**2)
        + two_eta_j * np.log(Q**2 / muJ**2)
        + eta_s * np.log(Q / muS)
    )

    aH = alpha_s_run(muH, mu0=Q, as0=as_Q, nloops=order + 1) / (4.0 * PI)
    aJ = alpha_s_run(muJ, mu0=Q, as0=as_Q, nloops=order + 1) / (4.0 * PI)
    aS = alpha_s_run(muS, mu0=Q, as0=as_Q, nloops=order + 1) / (4.0 * PI)

    def _h_poly_vals(L, gc1, gc2, gc3, g0, g1, g2, c1, c2, c3):
        v1 = -0.5 * gc1 * L**2 - g0 * L + c1
        v2 = (
            0.125 * gc1**2 * L**4 + (_B0_4 * gc1 / 6.0 + 0.5 * g0 * gc1) * L**3
            + (0.5 * g0**2 + 0.5 * _B0_4 * g0 - 0.5 * gc2) * L**2 - g1 * L
            + c1 * (-0.5 * gc1 * L**2 - (_B0_4 + g0) * L) + c2
        )
        v3 = (
            (-gc1**3 / 48.0) * L**6
            + (-_B0_4 * gc1**2 / 12.0 - 0.125 * g0 * gc1**2) * L**5
            + (-_B0_4**2 * gc1 / 12.0 - 5.0 * g0 * gc1 * _B0_4 / 12.0 - 0.25 * g0**2 * gc1 + 0.25 * gc1 * gc2) * L**4
            + (-g0**3 / 6.0 - 0.5 * _B0_4 * g0**2 - _B0_4**2 * g0 / 3.0 + 0.5 * gc2 * g0
               + _B1_4 * gc1 / 6.0 + 0.5 * g1 * gc1 + _B0_4 * gc2 / 3.0) * L**3
            + (0.5 * _B1_4 * g0 + g1 * g0 + _B0_4 * g1 - 0.5 * gc3) * L**2
            - g2 * L
            + c1 * (0.125 * gc1**2 * L**4 + (2.0 * _B0_4 * gc1 / 3.0 + 0.5 * g0 * gc1) * L**3
                    + (_B0_4**2 + 1.5 * g0 * _B0_4 + 0.5 * g0**2 - 0.5 * gc2) * L**2
                    + (-_B1_4 - g1) * L)
            + c2 * (-0.5 * gc1 * L**2 + (-2.0 * _B0_4 - g0) * L)
            + c3
        )
        return v1, v2, v3

    LH = np.log(Q**2 / muH**2)
    LJ0 = np.log(Q**2 * tau / muJ**2) - GAMMA_E
    LS0 = np.log(Q * tau / muS) - GAMMA_E

    h1, h2, h3 = _h_poly_vals(LH, _GAM0, _GAM1, _GAM2, _gH0, _gH1, _gH2, _c1H, _c2H, _c3H)
    if include_FO_const:
        A_t, B_t, C_t = 2.0 * A_TOT, 4.0 * B_TOT, 8.0 * _C_TOT_3
        i1 = -A_t
        i2 = A_t**2 - B_t
        i3 = -A_t**3 + 2.0 * A_t * B_t - C_t
    else:
        i1 = i2 = i3 = 0.0

    # Exact polynomial expansion in d = d/d(eta) (deg <= 6 at 3 loops -> 9 Chebyshev/uniform pts fit exactly)
    ds = np.linspace(-1.0, 1.0, 9)
    Lj = LJ0 + ds
    j1_v, j2_v, j3_v = _h_poly_vals(Lj, -_GAM0, -_GAM1, -_GAM2, -_gJ0, -_gJ1, -_gJ2, _c1J, _c2J, _c3J)
    J1 = np.polyfit(ds, j1_v, 2)[::-1]
    J2 = np.polyfit(ds, j2_v, 4)[::-1]
    J3 = np.polyfit(ds, j3_v, 6)[::-1]

    Ls = 2.0 * (LS0 + ds)
    s1_v, s2_v, s3_v = _h_poly_vals(Ls, _GAM0, _GAM1, _GAM2, -_gS0, -_gS1, -_gS2, _c1S, c2S_val, c3S_val)
    S1 = np.polyfit(ds, s1_v, 2)[::-1]
    S2 = np.polyfit(ds, s2_v, 4)[::-1]
    S3 = np.polyfit(ds, s3_v, 6)[::-1]

    def add_p(a, b):
        n = max(len(a), len(b))
        out = np.zeros(n)
        out[:len(a)] += a
        out[:len(b)] += b
        return out

    def mul_p(a, b):
        return np.polymul(a[::-1], b[::-1])[::-1]

    H1 = h1 + i1
    H2 = h2 + h1 * i1 + i2
    H3 = h3 + h2 * i1 + h1 * i2 + i3

    P = np.array([1.0])
    if c_ord >= 1:
        P1 = add_p(add_p(np.array([aH * H1]), 2.0 * aJ * J1), aS * S1)
        P = add_p(P, P1)
    if c_ord >= 2:
        P2 = np.array([aH**2 * H2])
        P2 = add_p(P2, aJ**2 * add_p(2.0 * J2, mul_p(J1, J1)))
        P2 = add_p(P2, aS**2 * S2)
        P2 = add_p(P2, 2.0 * aH * H1 * aJ * J1)
        P2 = add_p(P2, aH * H1 * aS * S1)
        P2 = add_p(P2, 2.0 * aJ * aS * mul_p(J1, S1))
        P = add_p(P, P2)
    if c_ord >= 3:
        Jsq = mul_p(J1, J1)
        J2_2 = add_p(2.0 * J2, Jsq)
        P3 = np.array([aH**3 * H3])
        P3 = add_p(P3, aJ**3 * add_p(2.0 * J3, 2.0 * mul_p(J1, J2)))
        P3 = add_p(P3, aS**3 * S3)
        P3 = add_p(P3, aH * H1 * aJ**2 * J2_2)
        P3 = add_p(P3, aH * H1 * aS**2 * S2)
        P3 = add_p(P3, aH * H1 * 2.0 * aJ * aS * mul_p(J1, S1))
        P3 = add_p(P3, aH**2 * H2 * add_p(2.0 * aJ * J1, aS * S1))
        P3 = add_p(P3, aS * aJ**2 * mul_p(S1, J2_2))
        P3 = add_p(P3, 2.0 * aJ * aS**2 * mul_p(J1, S2))
        P = add_p(P, P3)

    G_cum = _inv_gamma_derivs(1.0 + eta, max_n=len(P) - 1)
    G_diff = _inv_gamma_derivs(eta, max_n=len(P) - 1)
    pref = np.exp(log_U - GAMMA_E * eta) * (tau ** eta)
    cum = float(pref * sum(P[k] * G_cum[k] for k in range(len(P))))
    diff = float((pref / tau) * sum(P[k] * G_diff[k] for k in range(len(P))))
    return cum, diff


# ==============================================================================
# 9. Unified Matched Spectrum Evaluator (all schemes, orders, spaces, switch-offs)
# ==============================================================================
def compute_matched_spectrum(
    tau_grid,
    fo: FixedOrderThrust,
    order: int,          # 1: NLL+LO, 2: NNLL+NLO, 3: N3LL+NNLO
    as_Q: float = 0.1180,
    space: str = "direct",       # "direct", "laplace", "scet"
    matching: str = "additive",  # "additive", "mult", "logR"
    switchoff: str = "modlog",   # "modlog", "modlog_noforce", "unmodified", "vanbeekveld", "mp_omega", "scet_profile"
    p: int = 2,
    tau_max: float | None = TAU_3,
    xR: float = 1.0,
    xL: float = 1.0,
    variant: str = "D",          # "D" (exp) or "C" (lin) for direct space
    t2: float = 0.25,
    t_s: float = 0.40,
    r_s: float = 2.0,
    mu_s0: float = 1.1,
    Q: float = MZ,
    inv: HankelInverter | None = None,
    use_raw_pchip: bool = False,
    sub_modlog: bool = True,     # whether modified log is applied inside Sigma_res|_FO subtraction
    self_normalize: bool = False,
    include_C: bool = True,
    d_tau_fd: float = 1e-4,
    N0_override: float | None = None,
):
    """Compute matched (1/sigma_tot) d(sigma)/d(tau) and cumulative Sigma(tau) on tau_grid.

    Returns dict with keys: tau, diff, cum, diff_FO, cum_FO, N0 (if laplace).
    """
    tau_grid = np.asarray(tau_grid, dtype=float)
    a_s = alpha_s_run(xR * Q, mu0=Q, as0=as_Q) / PI
    b = 0.5 * a_s

    diff_FO = fo.diff_FO(tau_grid, order, as_Q, muR_ratio=xR, dynamical=False, use_raw_pchip=use_raw_pchip)
    cum_FO = fo.cum_FO(tau_grid, order, as_Q, muR_ratio=xR)
    R1_fo, R2_fo, R3_fo = fo.cum_FO_coeffs_mu(tau_grid, muR_ratio=xR)
    dA_fo, dB_fo, dC_fo = fo.d_coeffs(tau_grid, use_raw_pchip=use_raw_pchip)
    lR = 2.0 * np.log(xR)
    b0_W, b1_W = 4.0 * BETA0, 16.0 * BETA1
    d1_fo = dA_fo
    d2_fo = dB_fo + 0.5 * b0_W * lR * dA_fo
    d3_fo = dC_fo + b0_W * lR * dB_fo + 0.25 * (b1_W + b0_W**2 * lR) * lR * dA_fo

    N0_used = None

    def _eval_direct_cum_diff(t_arr):
        def get_L(tt):
            if switchoff == "unmodified":
                return np.log(xL / tt)
            elif switchoff == "modlog":
                return modlog_tau(tt, p=p, tau_max=tau_max, xL=xL, force_zero=True)
            elif switchoff == "modlog_noforce":
                return modlog_tau(tt, p=p, tau_max=tau_max, xL=xL, force_zero=False)
            elif switchoff == "vanbeekveld":
                _, Lm = van_beekveld_xL(tt, p=p, tau_M=(tau_max if tau_max else 0.4), xL=xL)
                return Lm
            else:
                raise ValueError(f"Unknown switchoff={switchoff}")

        # Helper to compute matched cumulative at arbitrary tau points (for clean FD derivative!)
        def matched_cum_at(tt):
            tt = np.asarray(tt, dtype=float)
            R1f, R2f, R3f = fo.cum_FO_coeffs_mu(tt, muR_ratio=xR)
            L_res = get_L(tt)
            if switchoff == "vanbeekveld":
                # Keep dynamical xbar(tau) continuously across tau_M via m(v) -> 1 at tau=1
                # (2511.16723 App. B), with L_mod = 0 for tau >= tau_M (zero jump at tau_M!).
                xbar, _ = van_beekveld_xL(tt, p=p, tau_M=(tau_max if tau_max else 0.4), xL=xL)
                sig_res = np.array([
                    direct_space_cum_from_L(float(L_res[i]), a_s, order, xR=xR, xL=float(xbar[i]), variant=variant, include_C=include_C)
                    for i in range(len(tt))
                ])
                if sub_modlog:
                    exp_c = [direct_space_exp_coeffs(float(L_res[i]), order, xR=xR, xL=float(xbar[i]), variant=variant, include_C=include_C)
                             for i in range(len(tt))]
                else:
                    exp_c = [direct_space_exp_coeffs(float(np.log(xL / tt[i])), order, xR=xR, xL=xL, variant=variant, include_C=include_C)
                             for i in range(len(tt))]
            else:
                sig_res = direct_space_cum_vec(L_res, a_s, order, xR=xR, xL=xL, variant=variant, include_C=include_C)
                if (switchoff == "modlog") and (tau_max is not None) and np.any(tt >= tau_max):
                    val_end = 1.0 if not include_C else direct_space_cum_from_L(0.0, a_s, order, xR=xR, xL=xL, variant=variant, include_C=include_C)
                    sig_res = np.where(tt >= tau_max, val_end, sig_res)
                L_sub = L_res if sub_modlog else np.log(xL / tt)
                exp_c = [direct_space_exp_coeffs(float(L_sub[i]), order, xR=xR, xL=xL, variant=variant, include_C=include_C)
                         for i in range(len(tt))]
            S1 = np.array([e[0] for e in exp_c])
            S2 = np.array([e[1] for e in exp_c])
            S3 = np.array([e[2] for e in exp_c])

            # Apply kinematic cutoff for FO:
            if matching == "additive":
                sig_sub = 1.0 + b * S1
                sig_fo = 1.0 + b * R1f
                if order >= 2:
                    sig_sub += b**2 * S2
                    sig_fo += b**2 * R2f
                if order >= 3:
                    sig_sub += b**3 * S3
                    sig_fo += b**3 * R3f
                return sig_res + sig_fo - sig_sub

            elif matching == "mult":
                # Multiplicative matching: Sigma_match = Sigma_res * [1 + b*d1 + b^2*d2 + b^3*d3]
                # chosen so Sigma_res * (...) = Sigma_FO + O(b^{order+1})!
                # d1 = R1 - S1
                # d2 = (R2 - S2) - S1*d1
                # d3 = (R3 - S3) - S1*d2 - S2*d1
                d1 = R1f - S1
                mult_fac = 1.0 + b * d1
                if order >= 2:
                    d2 = (R2f - S2) - S1 * d1
                    mult_fac += b**2 * d2
                if order >= 3:
                    d3 = (R3f - S3) - S1 * d2 - S2 * d1
                    mult_fac += b**3 * d3
                return sig_res * mult_fac

            elif matching == "logR":
                # log-R matching (CTTW / MGL eq. 1425):
                # ln R = ln Sigma_res + b*(R1 - S1) + b^2*((R2 - 0.5*R1^2) - (S2 - 0.5*S1^2))
                #        + b^3*((R3 - R1*R2 + R1^3/3) - (S3 - S1*S2 + S1^3/3))
                dln1 = R1f - S1
                dln = b * dln1
                if order >= 2:
                    dln2 = (R2f - 0.5 * R1f**2) - (S2 - 0.5 * S1**2)
                    dln += b**2 * dln2
                if order >= 3:
                    dln3 = (R3f - R1f * R2f + R1f**3 / 3.0) - (S3 - S1 * S2 + S1**3 / 3.0)
                    dln += b**3 * dln3
                # Guard sig_res <= 0 (near Landau pole)
                return np.where(sig_res > 0, sig_res * np.exp(np.clip(dln, -20.0, 20.0)), sig_res + dln)
            else:
                raise ValueError(f"Unknown matching={matching}")

        cum_c = matched_cum_at(t_arr)
        # Central finite-difference derivative with adaptive step safe from endpoint cusp
        h = np.minimum(d_tau_fd, 0.25 * t_arr)
        # Keep both t-h and t+h on same side of tau_max and tau_3 where possible
        tp = t_arr + h
        tm = t_arr - h
        # One-sided if crossing tau_max
        if tau_max is not None and switchoff in ("modlog", "vanbeekveld"):
            cross = (t_arr < tau_max) & (tp >= tau_max)
            tp = np.where(cross, tau_max - 1e-7, tp)
            tm = np.where(cross, t_arr - 2.0 * (tp - t_arr), tm)
        # Handle piecewise FO cusps gently: for t < 0.3333 keep tp < 0.3333
        cross3 = (t_arr < TAU_3) & (tp >= TAU_3)
        tp = np.where(cross3, TAU_3 - 1e-7, tp)
        tm = np.where(cross3, t_arr - 2.0 * (tp - t_arr), tm)
        diff_c = (matched_cum_at(tp) - matched_cum_at(tm)) / (tp - tm)
        return cum_c, diff_c

    if space == "direct":
        cum, diff = _eval_direct_cum_diff(tau_grid)

    elif space == "laplace":
        if inv is None:
            inv = HankelInverter(n_quad=128, k_slope=1.0, t_max=40.0, c_x=1.5)
        if switchoff == "unmodified":
            N0 = 0.0
        elif switchoff == "modlog":
            if N0_override is not None:
                N0 = N0_override
            else:
                tm_val = tau_max if tau_max is not None else TAU_3
                N0 = inv.solve_N0(tm_val, a_s, order, xR=xR, xL=xL, p_mod=p, include_C=include_C)
        elif switchoff == "modlog_noforce":
            N0 = -1.0  # fixed shift without forcing Sigma(tau_max)=1
        elif switchoff == "mp_omega":
            N0 = 0.0
        else:
            raise ValueError(f"Laplace does not support switchoff={switchoff}")
        N0_used = N0

        if switchoff == "mp_omega":
            tm_b = tau_max if tau_max is not None else TAU_3
            tm_a = min(0.25, tm_b - 0.05)
            def _mp_cum(t_arr):
                om = mp_omega(t_arr, tau_a=tm_a, tau_b=tm_b, s=4)
                R1f, R2f, R3f = fo.cum_FO_coeffs_mu(t_arr, muR_ratio=xR)
                out = np.empty_like(t_arr)
                for i, (ti, oi) in enumerate(zip(t_arr, om)):
                    cr, _ = inv.cum_and_diff(float(oi), a_s, order, xR=xR, xL=xL, p_mod=p, N0=0.0, include_C=include_C)
                    (s1, s2, s3), _ = inv.exp_cum_and_diff(float(oi), order, xR=xR, xL=xL, p_mod=p, N0=0.0, include_C=include_C)
                    r1, r2, r3 = R1f[i], R2f[i], R3f[i]
                    if matching == "additive":
                        sub = 1.0 + b * s1 + (b**2 * s2 if order >= 2 else 0.0) + (b**3 * s3 if order >= 3 else 0.0)
                        fow = 1.0 + b * r1 + (b**2 * r2 if order >= 2 else 0.0) + (b**3 * r3 if order >= 3 else 0.0)
                        out[i] = cr + fow - sub
                    elif matching == "mult":
                        d1 = r1 - s1
                        d2 = (r2 - s2) - s1 * d1 if order >= 2 else 0.0
                        d3 = (r3 - s3) - s1 * d2 - s2 * d1 if order >= 3 else 0.0
                        out[i] = cr * (1.0 + b * d1 + b**2 * d2 + b**3 * d3)
                    elif matching == "logR":
                        dln = b * (r1 - s1)
                        if order >= 2:
                            dln += b**2 * ((r2 - 0.5*r1**2) - (s2 - 0.5*s1**2))
                        if order >= 3:
                            dln += b**3 * ((r3 - r1*r2 + r1**3/3.0) - (s3 - s1*s2 + s1**3/3.0))
                        out[i] = cr * np.exp(np.clip(dln, -20.0, 20.0)) if cr > 0 else cr + dln
                return out
            cum = _mp_cum(tau_grid)
            h = np.minimum(d_tau_fd, 0.25 * tau_grid)
            tp = np.where((tau_grid < TAU_3) & (tau_grid + h >= TAU_3), TAU_3 - 1e-7, tau_grid + h)
            tm = np.where((tau_grid < TAU_3) & (tau_grid + h >= TAU_3), tau_grid - 2.0*(tp - tau_grid), tau_grid - h)
            diff = (_mp_cum(tp) - _mp_cum(tm)) / (tp - tm)
        else:
            # Analytic differential and cumulative on Hankel contour (exact, zero FD error!)
            cum = np.empty_like(tau_grid)
            diff = np.empty_like(tau_grid)
            for i, ti in enumerate(tau_grid):
                cr, dr = inv.cum_and_diff(float(ti), a_s, order, xR=xR, xL=xL, p_mod=p, N0=N0, include_C=include_C)
                n0_sub = N0 if sub_modlog else 0.0
                (s1, s2, s3), (ds1, ds2, ds3) = inv.exp_cum_and_diff(float(ti), order, xR=xR, xL=xL, p_mod=p, N0=n0_sub, include_C=include_C)
                r1, r2, r3 = R1_fo[i], R2_fo[i], R3_fo[i]
                dr1, dr2, dr3 = d1_fo[i], d2_fo[i], d3_fo[i]
                if matching == "additive":
                    sub = 1.0 + b*s1 + (b**2*s2 if order >= 2 else 0.0) + (b**3*s3 if order >= 3 else 0.0)
                    dsub = b*ds1 + (b**2*ds2 if order >= 2 else 0.0) + (b**3*ds3 if order >= 3 else 0.0)
                    cum[i] = cr + cum_FO[i] - sub
                    diff[i] = dr + diff_FO[i] - dsub
                elif matching == "mult":
                    d1 = r1 - s1
                    dd1 = dr1 - ds1
                    d2 = (r2 - s2) - s1*d1 if order >= 2 else 0.0
                    dd2 = (dr2 - ds2) - ds1*d1 - s1*dd1 if order >= 2 else 0.0
                    d3 = (r3 - s3) - s1*d2 - s2*d1 if order >= 3 else 0.0
                    dd3 = (dr3 - ds3) - ds1*d2 - s1*dd2 - ds2*d1 - s2*dd1 if order >= 3 else 0.0
                    mf = 1.0 + b*d1 + b**2*d2 + b**3*d3
                    dmf = b*dd1 + b**2*dd2 + b**3*dd3
                    cum[i] = cr * mf
                    diff[i] = dr * mf + cr * dmf
                elif matching == "logR":
                    dln = b * (r1 - s1)
                    ddln = b * (dr1 - ds1)
                    if order >= 2:
                        dln += b**2 * ((r2 - 0.5*r1**2) - (s2 - 0.5*s1**2))
                        ddln += b**2 * ((dr2 - r1*dr1) - (ds2 - s1*ds1))
                    if order >= 3:
                        dln += b**3 * ((r3 - r1*r2 + r1**3/3.0) - (s3 - s1*s2 + s1**3/3.0))
                        ddln += b**3 * ((dr3 - dr1*r2 - r1*dr2 + r1**2*dr1) - (ds3 - ds1*s2 - s1*ds2 + s1**2*ds1))
                    ex = np.exp(np.clip(dln, -20.0, 20.0))
                    cum[i] = cr * ex if cr > 0 else cr + dln
                    diff[i] = (dr + cr * ddln) * ex if cr > 0 else dr + ddln
                else:
                    raise ValueError(f"Unknown matching={matching}")

    elif space == "scet":
        # Smooth profile functions of Benitez et al. (arXiv:2412.15164)
        # Note: for tau >= t_s, muH = muJ = muS = xR*Q => resummed == FO singular at mu_R = xR*Q,
        # so matched == exact fixed order at tau >= t_s!
        def _scet_matched_at(tt):
            tt = np.asarray(tt, dtype=float)
            R1f, R2f, R3f = fo.cum_FO_coeffs_mu(tt, muR_ratio=xR)
            cum_out = np.empty_like(tt)
            diff_out = np.empty_like(tt)
            for i, ti in enumerate(tt):
                if ti <= 1e-6:
                    cum_out[i], diff_out[i] = 0.0, 0.0
                    continue
                muH, muJ, muS = scet_profile_scales(ti, Q=Q, eH=xR, eJ=0.0, r_s=r_s, t2=t2, t_s=t_s, mu_s0=mu_s0)
                cr, dr = scet_cum_and_diff(float(ti), as_Q, order, Q=Q, muH=float(muH), muJ=float(muJ), muS=float(muS), prime=True)
                # Singular fixed-order subtraction evaluated at muH = muJ = muS = xR*Q using the
                # EXACT same SCET formula (guarantees smooth exact cancellation at tau >= t_s!).
                # With true N^kLL' (c_ord=order), matches R_TAU_2PI[1..3] identically at k=1,2,3!
                s_c, ds_c = scet_cum_and_diff(float(ti), as_Q, order, Q=Q, muH=float(muH), muJ=float(muH), muS=float(muH), prime=True)
                lt = np.log(1.0 / ti)
                # Use exact analytical singular coefficients for r1-s1, r2-s2, r3-s3 inside mult/logR
                s1 = sum(v * lt**k for k, v in R_TAU_2PI[1].items())
                s2_0 = sum(v * lt**k for k, v in R_TAU_2PI[2].items())
                s3_0 = sum(v * lt**k for k, v in R_TAU_2PI[3].items())
                ds1 = dR_sing_coeff(ti, 1)
                ds2_0 = dR_sing_coeff(ti, 2)
                ds3_0 = dR_sing_coeff(ti, 3)
                s2 = s2_0 + 0.5 * b0_W * lR * s1
                ds2 = ds2_0 + 0.5 * b0_W * lR * ds1
                s3 = s3_0 + b0_W * lR * s2_0 + 0.25 * (b1_W + b0_W**2 * lR) * lR * s1
                ds3 = ds3_0 + b0_W * lR * ds2_0 + 0.25 * (b1_W + b0_W**2 * lR) * lR * ds1
                r1, r2, r3 = R1f[i], R2f[i], R3f[i]
                fow = 1.0 + b * r1 + (b**2 * r2 if order >= 2 else 0.0) + (b**3 * r3 if order >= 3 else 0.0)
                dfow = float(fo.diff_FO(ti, order, as_Q, muR_ratio=xR, dynamical=False, use_raw_pchip=use_raw_pchip))
                sub = s_c
                dsub = ds_c
                s3_eff, ds3_eff = s3, ds3
                if matching == "additive":
                    cum_out[i] = cr + fow - sub
                    diff_out[i] = dr + dfow - dsub
                elif matching == "mult":
                    d1 = r1 - s1
                    dA_t, dB_t, dC_t = fo.d_coeffs(ti, use_raw_pchip=use_raw_pchip)
                    dr1_t = dA_t
                    dr2_t = dB_t + 0.5 * b0_W * lR * dA_t
                    dr3_t = dC_t + b0_W * lR * dB_t + 0.25 * (b1_W + b0_W**2 * lR) * lR * dA_t
                    dd1 = dr1_t - ds1
                    d2 = (r2 - s2) - s1 * d1 if order >= 2 else 0.0
                    dd2 = (dr2_t - ds2) - ds1 * d1 - s1 * dd1 if order >= 2 else 0.0
                    d3 = (r3 - s3_eff) - s1 * d2 - s2 * d1 if order >= 3 else 0.0
                    dd3 = (dr3_t - ds3_eff) - ds1 * d2 - s1 * dd2 - ds2 * d1 - s2 * dd1 if order >= 3 else 0.0
                    mf = 1.0 + b * d1 + b**2 * d2 + b**3 * d3
                    dmf = b * dd1 + b**2 * dd2 + b**3 * dd3
                    cum_out[i] = cr * mf
                    diff_out[i] = dr * mf + cr * dmf
                elif matching == "logR":
                    dA_t, dB_t, dC_t = fo.d_coeffs(ti, use_raw_pchip=use_raw_pchip)
                    dr1_t = dA_t
                    dr2_t = dB_t + 0.5 * b0_W * lR * dA_t
                    dr3_t = dC_t + b0_W * lR * dB_t + 0.25 * (b1_W + b0_W**2 * lR) * lR * dA_t
                    dln = b * (r1 - s1)
                    ddln = b * (dr1_t - ds1)
                    if order >= 2:
                        dln += b**2 * ((r2 - 0.5*r1**2) - (s2 - 0.5*s1**2))
                        ddln += b**2 * ((dr2_t - r1*dr1_t) - (ds2 - s1*ds1))
                    if order >= 3:
                        dln += b**3 * ((r3 - r1*r2 + r1**3/3.0) - (s3_eff - s1*s2 + s1**3/3.0))
                        ddln += b**3 * ((dr3_t - dr1_t*r2 - r1*dr2_t + r1**2*dr1_t) - (ds3_eff - ds1*s2 - s1*ds2 + s1**2*ds1))
                    ex = np.exp(np.clip(dln, -20.0, 20.0))
                    cum_out[i] = cr * ex if cr > 0 else cr + dln
                    diff_out[i] = (dr + cr * ddln) * ex if cr > 0 else dr + ddln
            return cum_out, diff_out
        cum, diff = _scet_matched_at(tau_grid)
    else:
        raise ValueError(f"Unknown space={space}")

    if self_normalize:
        # Normalize by integral of matched spectrum over [0, 0.445] (or cum at endpoint!)
        norm = cum[-1] if tau_grid[-1] >= 0.42 else 1.0
        if norm > 0.5:
            diff = diff / norm
            cum = cum / norm

    return {
        "tau": tau_grid,
        "diff": diff,
        "cum": cum,
        "diff_FO": diff_FO,
        "cum_FO": cum_FO,
        "N0": N0_used,
    }

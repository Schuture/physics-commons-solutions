"""
Core physics, published data catalogs, and coupled ODE solver for PC-000853:
"Escaping ionizing-photon budget of galaxies during hydrogen reionization."

Every published parameter is copied verbatim from an opened paper with its
exact arXiv identifier and table/equation locator recorded inline.

Units:
  - lengths: cm (internal), Mpc (UVLF number densities per cMpc^3), pMpc/cMpc labeled
  - L_UV: erg s^-1 Hz^-1 at 1500 A (AB: M_UV = -2.5 log10(L_UV) + 51.594)
  - xi_ion: Hz erg^-1 (= s^-1 / (erg s^-1 Hz^-1))
  - n_dot_ion: s^-1 cMpc^-3
  - Gamma_HI: s^-1 (Gamma_12 = Gamma_HI / 1e-12 s^-1)
  - time: s (internal)
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Dict, Optional, Tuple
import numpy as np
from scipy import integrate, interpolate

# ---------------------------------------------------------------------------
# Fundamental constants (CODATA 2018 / IAU 2015)
# ---------------------------------------------------------------------------
C_LIGHT_CM_S = 2.99792458e10
SIGMA_T_CM2 = 6.6524587321e-25
G_NEWTON_CGS = 6.67430e-8
M_H_G = 1.673557546e-24
MPC_CM = 3.0856775814913673e24
MYR_S = 1.0e6 * 365.25 * 86400.0
KM_S_MPC_TO_INV_S = 1.0e5 / MPC_CM
SIGMA_HI_0_CM2 = 6.304e-18  # HI photoionization cross section at 13.6 eV (Verner+96 threshold)

# AB absolute magnitude -> L_nu [erg s^-1 Hz^-1]:
# f_nu = 10^(-0.4*(M + 48.60)) erg s^-1 cm^-2 Hz^-1 at d = 10 pc, so
# L_nu = 4 pi (10 pc)^2 * 10^(-0.4*(M + 48.60)) = 10^(AB_LUV_OFFSET_LOG10 - 0.4*M).
# Check: log10(4*pi*(3.08568e19)^2) - 0.4*48.60 = 40.0778 - 19.4400 = 20.6378 = 0.4 * 51.5945.
D10PC_CM = 10.0 * 3.0856775814913673e18
AB_LUV_OFFSET_LOG10 = np.log10(4.0 * np.pi * D10PC_CM**2) - 0.4 * 48.60  # = 20.637829


def M_UV_to_L_UV(M_UV: np.ndarray | float) -> np.ndarray | float:
    """Convert AB magnitude at ~1500 A to L_UV [erg s^-1 Hz^-1]."""
    return 10.0 ** (AB_LUV_OFFSET_LOG10 - 0.4 * np.asarray(M_UV))


# ---------------------------------------------------------------------------
# Cosmology
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Cosmology:
    name: str
    h: float
    Omega_m: float
    Omega_b: float
    Y_p: float = 0.2454

    @property
    def Omega_L(self) -> float:
        return 1.0 - self.Omega_m

    @property
    def H0_s(self) -> float:
        return 100.0 * self.h * KM_S_MPC_TO_INV_S

    @property
    def rho_c0_g_cm3(self) -> float:
        return 3.0 * self.H0_s**2 / (8.0 * np.pi * G_NEWTON_CGS)

    @property
    def n_H0_cm3(self) -> float:
        return self.rho_c0_g_cm3 * self.Omega_b * (1.0 - self.Y_p) / M_H_G

    @property
    def n_H0_cMpc3(self) -> float:
        return self.n_H0_cm3 * MPC_CM**3

    @property
    def y_He(self) -> float:
        """n_He / n_H = Y_p / [4(1 - Y_p)]."""
        return self.Y_p / (4.0 * (1.0 - self.Y_p))

    @property
    def chi_e_HeI(self) -> float:
        return 1.0 + self.y_He

    def E(self, z: np.ndarray | float) -> np.ndarray | float:
        zp1 = 1.0 + np.asarray(z)
        return np.sqrt(self.Omega_m * zp1**3 + self.Omega_L)

    def H(self, z: np.ndarray | float) -> np.ndarray | float:
        return self.H0_s * self.E(z)

    def dt_dz(self, z: np.ndarray | float) -> np.ndarray | float:
        """|dt/dz| in seconds."""
        return 1.0 / ((1.0 + np.asarray(z)) * self.H(z))

    def t_cosmic_s(self, z: float) -> float:
        """Flat LCDM cosmic time since Big Bang in seconds (exact analytic)."""
        a = 1.0 / (1.0 + z)
        if self.Omega_L <= 0.0:
            return float(2.0 / (3.0 * self.H0_s * np.sqrt(self.Omega_m)) * a**1.5)
        pref = 2.0 / (3.0 * self.H0_s * np.sqrt(self.Omega_L))
        return float(pref * np.arcsinh(np.sqrt(self.Omega_L / self.Omega_m) * a**1.5))


COSMO_PLANCK18 = Cosmology("Planck18", h=0.674, Omega_m=0.315, Omega_b=0.0493, Y_p=0.2454)
COSMO_MUNOZ24 = Cosmology("Munoz24", h=0.700, Omega_m=0.300, Omega_b=0.0490, Y_p=0.2454)
COSMO_DAVIES24 = Cosmology("Davies24", h=0.680, Omega_m=0.310, Omega_b=0.0490, Y_p=0.2454)


# ---------------------------------------------------------------------------
# Atomic recombination coefficients (Hui & Gnedin 1997, MNRAS 292, 27)
# ---------------------------------------------------------------------------
def alpha_B(T_K: float) -> float:
    """Case-B HII recombination coefficient [cm^3 s^-1] (Hui & Gnedin 1997)."""
    lam = 315614.0 / T_K
    return 2.753e-14 * lam**1.5 / (1.0 + (lam / 2.740) ** 0.407) ** 2.242


def alpha_A(T_K: float) -> float:
    """Case-A HII recombination coefficient [cm^3 s^-1] (Hui & Gnedin 1997)."""
    lam = 315614.0 / T_K
    return 1.269e-13 * lam**1.503 / (1.0 + (lam / 0.522) ** 0.470) ** 1.923


def alpha_rec(T_K: float, case: str = "B") -> float:
    if case.upper() == "B":
        return alpha_B(T_K)
    if case.upper() == "A":
        return alpha_A(T_K)
    raise ValueError(f"Unknown recombination case: {case}")


# ---------------------------------------------------------------------------
# Functional forms for UV Luminosity Functions (per mag per cMpc^3)
# ---------------------------------------------------------------------------
def schechter_phi(M: np.ndarray, M_star: float, phi_star: float, alpha: float) -> np.ndarray:
    """Standard Schechter LF per AB magnitude per cMpc^3."""
    x = 10.0 ** (0.4 * (M_star - M))
    return 0.4 * np.log(10.0) * phi_star * x ** (alpha + 1.0) * np.exp(-x)


def dpl_phi(M: np.ndarray, M_star: float, phi_star: float, alpha: float, beta: float) -> np.ndarray:
    """Standard Double Power-Law LF per AB magnitude per cMpc^3 (Chemerynska+25 Eq., Donnan+24)."""
    t_faint = 10.0 ** (0.4 * (M - M_star) * (alpha + 1.0))
    t_bright = 10.0 ** (0.4 * (M - M_star) * (beta + 1.0))
    return 0.4 * np.log(10.0) * phi_star / (t_faint + t_bright)


def apply_smooth_turnover(
    phi: np.ndarray, M: np.ndarray, M_turn: float = -12.3, beta_turn: float = 0.0
) -> np.ndarray:
    """
    Modified Schechter faint-end rollover from Atek+26 (2604.23823 Sec. 5,
    following Bouwens+17/Atek+18): multiply by 10^(-0.4 * beta_turn * (M - M_pivot)^2)
    for M > M_pivot. Here generalized with pivot M_turn (if beta_turn > 0).
    """
    if beta_turn <= 0.0:
        return phi
    mod = np.where(M > M_turn, 10.0 ** (-0.4 * beta_turn * (M - M_turn) ** 2), 1.0)
    return phi * mod


# ---------------------------------------------------------------------------
# Published UV Luminosity Functions (strictly from opened papers)
# ---------------------------------------------------------------------------

# 1. Bouwens et al. (2021), arXiv:2102.07775, Sec. 4.1 evolving Schechter fit (L1735-1755)
#    M*(z) = -21.03 - 0.04*(z-6) [fixed linear z>3; paper notes -21.02 const z=3-8]
#    phi*(z) = 0.40e-3 * 10^(-0.33*(z-6) - 0.024*(z-6)^2) Mpc^-3
#    alpha(z) = -1.94 - 0.11*(z-6)
def phi_bouwens21_evolving(M: np.ndarray, z: float) -> np.ndarray:
    M_star = -21.03 - 0.04 * (z - 6.0)
    phi_star = 0.40e-3 * 10.0 ** (-0.33 * (z - 6.0) - 0.024 * (z - 6.0) ** 2)
    alpha = -1.94 - 0.11 * (z - 6.0)
    return schechter_phi(M, M_star, phi_star, alpha)


# Bouwens+21 Table 5 discrete values (for exact cross-check & interpolation)
# (z, M_star, phi_star [1e-3 Mpc^-3], alpha)
BOUWENS21_TAB5 = [
    (4.9, -21.10, 0.79, -1.74),
    (5.9, -20.93, 0.51, -1.93),
    (6.8, -21.15, 0.19, -2.06),
    (7.9, -20.93, 0.09, -2.23),
    (8.9, -21.15, 0.021, -2.33),
    (10.2, -21.19, 0.0042, -2.38),
]


# 2. Donnan et al. (2024), arXiv:2403.03171, Table 3 DPL (z=9, 10, 11, 12.5, 14.5)
#    (z, log10(phi*), M*, alpha, beta)
DONNAN24_TAB3 = np.array([
    [9.0,  np.log10(23.5e-5), -19.70, -2.00, -3.81],
    [10.0, np.log10(14.5e-5), -19.98, -1.98, -4.05],
    [11.0, np.log10(3.27e-5), -20.73, -2.19, -4.29],
    [12.5, np.log10(0.99e-5), -20.82, -2.19, -4.29],
    [14.5, np.log10(0.18e-5), -20.82, -2.19, -4.29],  # M*, alpha, beta held fixed at z=12.5 values
])
# Note: in Donnan+24 Table 3, z=14.5 line shows phi*=0.18e-5; M*, alpha, beta fixed (we keep z=12.5 values).


def phi_donnan24(M: np.ndarray, z: float) -> np.ndarray:
    zs = DONNAN24_TAB3[:, 0]
    zc = np.clip(z, zs[0], zs[-1])
    logp = float(np.interp(zc, zs, DONNAN24_TAB3[:, 1]))
    if z > zs[-1]:
        # linear log-phi extrapolation from z=12.5 to 14.5
        slope = (DONNAN24_TAB3[-1, 1] - DONNAN24_TAB3[-2, 1]) / (zs[-1] - zs[-2])
        logp = DONNAN24_TAB3[-1, 1] + slope * (z - zs[-1])
    Ms = float(np.interp(zc, zs, DONNAN24_TAB3[:, 2]))
    a = float(np.interp(zc, zs, DONNAN24_TAB3[:, 3]))
    b = float(np.interp(zc, zs, DONNAN24_TAB3[:, 4]))
    return dpl_phi(M, Ms, 10.0**logp, a, b)


# 3. Finkelstein & Bagley (2022), arXiv:2207.02233, Table 4 galaxy DPL (z=3..9)
#    (z, log10(phi*_gal), M*_gal, alpha_gal, beta_gal)
FB22_TAB4 = np.array([
    [4.0, -3.03, -21.11, -1.82, -4.54],
    [5.0, -3.35, -21.10, -1.93, -4.49],
    [6.0, -3.66, -21.08, -2.04, -4.44],
    [7.0, -3.97, -21.06, -2.15, -4.39],
    [8.0, -4.29, -21.05, -2.26, -4.33],
    [9.0, -4.60, -21.03, -2.37, -4.28],
])


# Finkelstein & Bagley (2022), arXiv:2207.02233, Table 4 galaxy turnover (M_t,gal, delta_gal)
FB22_TURN_TAB4 = np.array([
    [4.0, -14.00, 0.23],
    [5.0, -13.48, 0.43],
    [6.0, -13.33, 0.62],
    [7.0, -13.45, 0.80],
    [8.0, -13.98, 0.99],
    [9.0, -15.40, 1.18],
])


def phi_fb22(M: np.ndarray, z: float, include_turnover: bool = False) -> np.ndarray:
    zs = FB22_TAB4[:, 0]
    if z <= zs[-1]:
        zc = np.clip(z, zs[0], zs[-1])
        logp = float(np.interp(zc, zs, FB22_TAB4[:, 1]))
        Ms = float(np.interp(zc, zs, FB22_TAB4[:, 2]))
        a = float(np.interp(zc, zs, FB22_TAB4[:, 3]))
        b = float(np.interp(zc, zs, FB22_TAB4[:, 4]))
        Mt = float(np.interp(zc, zs, FB22_TURN_TAB4[:, 1]))
        dg = float(np.interp(zc, zs, FB22_TURN_TAB4[:, 2]))
    else:
        logp = FB22_TAB4[-1, 1] - 0.315 * (z - 9.0)
        Ms = FB22_TAB4[-1, 2] + 0.017 * (z - 9.0)
        a = FB22_TAB4[-1, 3] - 0.11 * (z - 9.0)
        b = FB22_TAB4[-1, 4] + 0.05 * (z - 9.0)
        Mt = FB22_TURN_TAB4[-1, 1]
        dg = FB22_TURN_TAB4[-1, 2]
    # Exact FB22 Eq. (1) form: no 0.4*ln(10) prefactor (both with and without turnover)
    t_f = 10.0 ** (0.4 * (a + 1.0) * (M - Ms))
    t_b = 10.0 ** (0.4 * (b + 1.0) * (M - Ms))
    phi = (10.0**logp) / (t_f + t_b)
    if include_turnover:
        phi = phi / (1.0 + 10.0 ** (0.4 * (M - Mt) * dg))
    return phi


# 4. Giovinazzo+26 (2607.22834 Appendix A Table 1) GLIMPSE-anchored DPL compilation (z=5..15)
#    Columns: (z, M*, log10(phi*), alpha, beta, err_logp, err_alpha)
GLIMPSE_G26_TAB1 = np.array([
    [5.0,  -21.52, -3.52, -1.90, -5.37, 0.25, 0.08],
    [6.0,  -21.03, -3.52, -1.99, -4.92, 0.25, 0.08],
    [7.0,  -20.39, -3.48, -2.01, -3.89, 0.25, 0.08],
    [8.0,  -20.42, -3.70, -2.02, -3.96, 0.25, 0.08],
    [9.0,  -20.45, -3.93, -2.04, -4.03, 0.18, 0.075],
    [10.0, -20.49, -4.15, -2.06, -4.10, 0.25, 0.145],
    [11.0, -20.52, -4.38, -2.07, -4.17, 0.29, 0.145],
    [12.0, -20.55, -4.61, -2.09, -4.24, 0.305, 0.215],
    [13.0, -20.58, -4.83, -2.10, -4.31, 0.305, 0.215],
    [14.0, -20.61, -5.06, -2.12, -4.38, 0.305, 0.215],
    [15.0, -20.65, -5.29, -2.14, -4.45, 0.305, 0.215],
])

# 5. Direct GLIMPSE UVLF: Atek+26 (2604.23823 Sec. 5, z~7 Schechter) + Chemerynska+25 (2509.24881 Table 2, z=9-15 DPL)
#    Atek+26 z~7: M*=-21.29, log10(phi*)=-3.68 (note HTML dropped minus sign; checked against Fig. 5 & G26 Table 1), alpha=-1.98
#    Chemerynska+25 Table 2:
CHEMERYNSKA25_TAB2 = np.array([
    [9.0,  -4.01, -20.30, -2.01, -4.30],
    [10.0, -4.19, -20.20, -2.07, -4.31],
    [11.0, -4.53, -20.80, -2.10, -4.35],
    [13.25,-4.70, -20.60, -2.10, -4.00],  # z in [11.5, 15.0]
])


def get_uvlf(
    name: str,
    M: np.ndarray,
    z: float,
    dlog_phi: float = 0.0,
    dalpha: float = 0.0,
    M_turn: float = -12.3,
    beta_turn: float = 0.0,
) -> np.ndarray:
    """
    Evaluate UVLF [mag^-1 cMpc^-3] for named published prescription.
    Optional nuisance shifts: multiplicative 10^dlog_phi and faint-end tilt dalpha
    pivoted at M_UV = -17 (decoupling slope uncertainty from normalization at -17).
    """
    if name == "B21_D24":
        # Muñoz+24 (2404.07250 Sec. 2) fiducial: Bouwens+21 (z<=9) + Donnan+24 (z>9)
        if z <= 9.0:
            phi = phi_bouwens21_evolving(M, z)
        else:
            phi = phi_donnan24(M, z)
    elif name == "B21_only":
        phi = phi_bouwens21_evolving(M, z)
    elif name == "FB22_D24":
        # Muñoz+24 App. A.2: Finkelstein & Bagley (2022) Eq. (1) incl. turnover (z<=9) + Donnan+24 (z>9)
        if z <= 9.0:
            phi = phi_fb22(M, z, include_turnover=True)
        else:
            phi = phi_donnan24(M, z)
    elif name == "FB22_noturn_D24":
        if z <= 9.0:
            phi = phi_fb22(M, z, include_turnover=False)
        else:
            phi = phi_donnan24(M, z)
    elif name == "GLIMPSE_G26":
        # Giovinazzo+26 (2607.22834 App. A Table 1), linear interp in [5, 15] & log-phi extrap outside
        zs = GLIMPSE_G26_TAB1[:, 0]
        zc = np.clip(z, zs[0], zs[-1])
        Ms = float(np.interp(zc, zs, GLIMPSE_G26_TAB1[:, 1]))
        logp = float(np.interp(zc, zs, GLIMPSE_G26_TAB1[:, 2]))
        a = float(np.interp(zc, zs, GLIMPSE_G26_TAB1[:, 3]))
        b = float(np.interp(zc, zs, GLIMPSE_G26_TAB1[:, 4]))
        if z > zs[-1]:
            logp += (GLIMPSE_G26_TAB1[-1, 2] - GLIMPSE_G26_TAB1[-2, 2]) * (z - zs[-1])
        elif z < zs[0]:
            logp += (GLIMPSE_G26_TAB1[1, 2] - GLIMPSE_G26_TAB1[0, 2]) * (z - zs[0])
        phi = dpl_phi(M, Ms, 10.0**logp, a, b)
    elif name == "GLIMPSE_direct":
        # Direct Atek+26 (z=7 Schechter) bridged to B21 (z=5,6) and Chemerynska+25 Table 2 (z>=9)
        if z <= 6.0:
            phi = phi_bouwens21_evolving(M, z)
        elif z < 9.0:
            # smooth log-space interpolation between B21(z=6), Atek+26(z=7), and Ch25(z=9)
            w = (z - 7.0) / 2.0
            phi7 = schechter_phi(M, -21.29, 10.0**(-3.68), -1.98)
            if z <= 7.0:
                phi6 = phi_bouwens21_evolving(M, 6.0)
                w6 = z - 6.0
                phi = np.exp((1.0 - w6) * np.log(np.maximum(phi6, 1e-60)) + w6 * np.log(np.maximum(phi7, 1e-60)))
            else:
                phi9 = dpl_phi(M, -20.30, 10.0**(-4.01), -2.01, -4.30)
                phi = np.exp((1.0 - w) * np.log(np.maximum(phi7, 1e-60)) + w * np.log(np.maximum(phi9, 1e-60)))
        else:
            zs = CHEMERYNSKA25_TAB2[:, 0]
            zc = np.clip(z, zs[0], zs[-1])
            logp = float(np.interp(zc, zs, CHEMERYNSKA25_TAB2[:, 1]))
            Ms = float(np.interp(zc, zs, CHEMERYNSKA25_TAB2[:, 2]))
            a = float(np.interp(zc, zs, CHEMERYNSKA25_TAB2[:, 3]))
            b = float(np.interp(zc, zs, CHEMERYNSKA25_TAB2[:, 4]))
            if z > zs[-1]:
                slope = (CHEMERYNSKA25_TAB2[-1, 1] - CHEMERYNSKA25_TAB2[-2, 1]) / (zs[-1] - zs[-2])
                logp += slope * (z - zs[-1])
            phi = dpl_phi(M, Ms, 10.0**logp, a, b)
    else:
        raise ValueError(f"Unknown UVLF model: {name}")

    if dlog_phi != 0.0:
        phi = phi * (10.0**dlog_phi)
    if dalpha != 0.0:
        phi = phi * 10.0 ** (0.4 * (-dalpha) * (M + 17.0))
    phi = apply_smooth_turnover(phi, M, M_turn=M_turn, beta_turn=beta_turn)
    return phi


# ---------------------------------------------------------------------------
# Published xi_ion(M_UV, z) models [Hz erg^-1]
# ---------------------------------------------------------------------------
def get_xi_ion(name: str, M: np.ndarray, z: float, sigma_dex: float = 0.0) -> np.ndarray:
    """
    Return population mean <xi_ion>(M_UV, z) [Hz erg^-1].
    If sigma_dex > 0, applies lognormal Jensen factor exp(0.5*(sigma_dex*ln(10))^2)
    converting median/mean-in-log to linear mean <xi_ion>.
    """
    M = np.asarray(M, dtype=float)
    if name == "R15":
        # Robertson+13/15 canonical value quoted in Muñoz+24 (2404.07250 Sec. 2)
        log_xi = np.full_like(M, 25.20)
    elif name == "const_25.5":
        # Muñoz+24 Sec. 4 & App. A.3 conservative lower constant value
        log_xi = np.full_like(M, 25.50)
    elif name == "Simmonds24a":
        # Muñoz+24 (2404.07250) Eq. (4), capped at M_UV = -16.5 (and z <= 9 in S24a? check!)
        # Paper: "find a consistent increase in xi_ion up to z=9 and M_UV=-16.5 (where we will
        # conservatively cap xi_ion to avoid extrapolation)" -> cap M at -16.5; test z-cap separately.
        Mc = np.minimum(M, -16.5)
        log_xi = 25.80 + 0.11 * (Mc + 17.0) + 0.05 * (z - 7.0)
    elif name == "Simmonds24a_zcap":
        Mc = np.minimum(M, -16.5)
        zc = min(z, 9.0)
        log_xi = 25.80 + 0.11 * (Mc + 17.0) + 0.05 * (zc - 7.0)
    elif name == "Simmonds24b_flat":
        # Simmonds+24b (2409.01286) Eq. (4), mass-complete SF sample (14,652 galaxies, 3<=z<=9)
        log_xi = np.full_like(M, -0.001 * z + 25.294)
    elif name == "Simmonds24b_MUV":
        # Simmonds+24b (2409.01286) App. D Table 4 binned SF fits, capped at observed [-21, -16.5]
        # Bins: (z_mid, alpha, intercept):
        tab = np.array([
            [3.5, -0.01, 25.20],
            [4.5, -0.02, 24.89],
            [5.5, -0.05, 24.32],
            [6.5, -0.03, 24.88],
            [7.5, -0.05, 24.51],
            [8.5, -0.12, 23.28],
        ])
        zc = np.clip(z, 3.5, 8.5)
        a = float(np.interp(zc, tab[:, 0], tab[:, 1]))
        b = float(np.interp(zc, tab[:, 0], tab[:, 2]))
        Mc = np.clip(M, -21.0, -16.5)
        log_xi = a * Mc + b
    elif name == "Simmonds24b_z6.5_uncap":
        # Simmonds+24b (2409.01286) App. D Table 4 z=6-7 SF fit (-0.03*M_UV + 24.88),
        # matching the z~6.5 xi_ion(M_UV) (log xi ~ 25.4) adopted in Jecmen+26 (2601.19995 Sec. V.5)
        log_xi = -0.03 * M + 24.88
    elif name == "Simmonds24b_z6.5_cap":
        Mc = np.clip(M, -21.0, -16.5)
        log_xi = -0.03 * Mc + 24.88
    elif name == "Endsley23":
        # Muñoz+24 (2404.07250) Eq. (8): 25.5 - 0.03*(M_UV + 18)
        log_xi = 25.50 - 0.03 * (M + 18.0)
    elif name == "Papovich25":
        # Papovich+25 (2505.08870) Table 2: log xi = A(z)*(M+18) + log_xi_-18(z)
        # z bins: 4.5-5.5 (0.04, 25.24), 5.5-6.5 (0.10, 25.41), 6.5-8.5 (0.09, 25.50)
        tab = np.array([
            [5.0, 0.04, 25.24],
            [6.0, 0.10, 25.41],
            [7.5, 0.09, 25.50],
        ])
        zc = np.clip(z, 5.0, 7.5)
        A = float(np.interp(zc, tab[:, 0], tab[:, 1]))
        b = float(np.interp(zc, tab[:, 0], tab[:, 2]))
        Mc = np.clip(M, -22.0, -16.5)
        log_xi = A * (Mc + 18.0) + b
    elif name == "Austin25":
        # Austin+25 (2512.10839) EPOCHS-v2 z~6 mass-complete: -0.006*M + 25.05
        Mc = np.clip(M, -22.0, -17.5)
        log_xi = -0.006 * Mc + 25.05
    elif name == "Pahl26_Calzetti":
        # Pahl+26 (2510.12177) AURORA Calzetti dust curve: median 25.31 (25.47 at z>4)
        log_xi = np.full_like(M, 25.47)
    elif name == "Pahl26_SMC":
        # Pahl+26 (2510.12177) AURORA SMC dust curve: median 25.57 (25.78 at z>4)
        log_xi = np.full_like(M, 25.78)
    elif name == "Pahl26_zevol":
        # Pahl+26 (2510.12177) Eq.: (0.08 ± 0.03)*z + 25.12 ± 0.09, capped at z=7
        log_xi = np.full_like(M, 0.08 * min(z, 7.0) + 25.12)
    elif name == "G26_mean":
        # Giovinazzo+26 (2607.22834) Sec. 5 reported mean log xi_ion = 25.45
        log_xi = np.full_like(M, 25.45)
    else:
        raise ValueError(f"Unknown xi_ion model: {name}")

    jensen = np.exp(0.5 * (sigma_dex * np.log(10.0)) ** 2) if sigma_dex > 0.0 else 1.0
    return (10.0**log_xi) * jensen


# ---------------------------------------------------------------------------
# UV continuum slope beta_UV(M_UV, z) and escape fraction f_esc(M_UV, z)
# ---------------------------------------------------------------------------
def beta_UV_ZF24(M: np.ndarray, z: float) -> np.ndarray:
    """Zhao & Furlanetto (2024), arXiv:2401.07893 Table 2 (M0 = -19.5)."""
    beta_M0 = -0.081 * z - 1.58
    db_dM = 0.012 * z - 0.216
    return db_dM * (np.asarray(M) + 19.5) + beta_M0


def beta_UV_B14(M: np.ndarray, z: float) -> np.ndarray:
    """
    Bouwens+14 values (for Muñoz+24 App. A.1 cross-check) — NOT independently
    re-opened, so we only expose ZF24 (opened) and Jecmen+26 (opened) and Austin+25 (opened).
    """
    raise NotImplementedError("Bouwens+14 was not directly opened; use ZF24, Jecmen26, or Austin25.")


def beta_UV_Jecmen26(M: np.ndarray) -> np.ndarray:
    """Jecmen+26 (2601.19995) Eq. (2) SDPL fit to GLIMPSE+JADES S/N>=5 (z>6)."""
    b0, Ms, n, a1, a2 = -2.45, -18.5, 11.5, 0.11, -0.01
    M = np.asarray(M, dtype=float)
    return b0 / (10.0 ** (-0.4 * (M - Ms) * a1 * n) + 10.0 ** (-0.4 * (M - Ms) * a2 * n)) ** (1.0 / n)


def beta_UV_Austin25(M: np.ndarray) -> np.ndarray:
    """Austin+25 (2512.10839) EPOCHS-v2 z~6 mass-complete: beta = -0.040*M - 2.88."""
    return -0.040 * np.asarray(M, dtype=float) - 2.88


def fesc_from_beta_gauss(
    beta_mean: np.ndarray,
    A_f: float,
    b_f: float,
    sigma_beta: float = 0.34,
    beta_cap: Optional[float] = -2.7,
    n_gh: int = 0,
) -> np.ndarray:
    """
    Compute <f_esc>(beta_mean) = int P(beta|beta_mean) clip(A_f * 10^(b_f * max(beta, beta_cap)), 0, 1) dbeta.
    When n_gh == 0 (default), evaluates the EXACT analytic piecewise-lognormal integral
    via scipy.special.ndtr (machine precision, handles cap kinks cleanly).
    When n_gh > 0, uses Gauss-Hermite quadrature of order n_gh (for convergence diagnostics).
    """
    from scipy.special import ndtr
    bm = np.asarray(beta_mean, dtype=float)
    if sigma_beta <= 0.0:
        be = np.maximum(bm, beta_cap) if beta_cap is not None else bm
        return np.clip(A_f * 10.0 ** (b_f * be), 0.0, 1.0)
    if n_gh > 0:
        x, w = np.polynomial.hermite.hermgauss(n_gh)
        bs = bm[..., None] + np.sqrt(2.0) * sigma_beta * x
        if beta_cap is not None:
            bs = np.maximum(bs, beta_cap)
        fs = np.clip(A_f * 10.0 ** (b_f * bs), 0.0, 1.0)
        return np.sum(fs * w, axis=-1) / np.sqrt(np.pi)
    # Exact analytic piecewise integral (b_f < 0): f(beta) = A_f * exp(k * beta)
    k = b_f * np.log(10.0)
    beta_unit = -np.log(A_f) / k  # where A_f * 10^(b_f * beta) == 1
    if beta_cap is not None and beta_cap >= beta_unit:
        b_cut = beta_cap
        f_cut = float(A_f * np.exp(k * beta_cap))
    else:
        b_cut = beta_unit
        f_cut = 1.0
    p_low = ndtr((b_cut - bm) / sigma_beta)
    p_hi = 1.0 - ndtr((b_cut - bm - k * sigma_beta**2) / sigma_beta)
    log_mean = np.log(A_f) + k * bm + 0.5 * (k * sigma_beta) ** 2
    return np.clip(f_cut * p_low + np.exp(log_mean) * p_hi, 0.0, 1.0)


def get_fesc(
    name: str,
    M: np.ndarray,
    z: float,
    sigma_beta: float = 0.34,
    n_gh: int = 41,
) -> np.ndarray:
    """Return population-averaged <f_esc>(M_UV, z) for named published calibrations."""
    M = np.asarray(M, dtype=float)
    if name == "R15_20":
        return np.full_like(M, 0.20)
    if name == "const_10":
        return np.full_like(M, 0.10)
    if name == "const_05":
        return np.full_like(M, 0.05)
    if name == "const_03":
        return np.full_like(M, 0.03)
    if name == "const_14":
        return np.full_like(M, 0.14)
    if name == "Ch22_ZF24_cap":
        # Muñoz+24 (2404.07250) fiducial, physically exact pre-cap average: cap=-2.7 inside Gaussian integral
        return fesc_from_beta_gauss(beta_UV_ZF24(M, z), 1.3e-4, -1.22, sigma_beta, -2.7, n_gh)
    if name == "Ch22_ZF24_postcap":
        # Muñoz+24 fn. 2 diagnostic: cap <beta> >= -2.7 FIRST, then multiply by lognormal boost exp((b*ln10*sigma)^2/2)
        bm = np.maximum(beta_UV_ZF24(M, z), -2.7)
        boost = np.exp(0.5 * (1.22 * np.log(10.0) * sigma_beta) ** 2)
        return np.clip(1.3e-4 * 10.0 ** (-1.22 * bm) * boost, 0.0, 1.0)
    if name == "Ch22_ZF24_uncap":
        return fesc_from_beta_gauss(beta_UV_ZF24(M, z), 1.3e-4, -1.22, sigma_beta, None, n_gh)
    if name == "Ch22_ZF24_noscat":
        return fesc_from_beta_gauss(beta_UV_ZF24(M, z), 1.3e-4, -1.22, 0.0, -2.7, n_gh)
    if name == "VANDELS_ZF24_cap":
        # Saldana-Lopez+23 quoted in Muñoz+24 App. B: A=1.12e-4, b=-1.0
        return fesc_from_beta_gauss(beta_UV_ZF24(M, z), 1.12e-4, -1.0, sigma_beta, -2.7, n_gh)
    if name == "Jecmen26_SDPL":
        # Jecmen+26 (2601.19995) Sec. V.3 SDPL fit peaking ~0.18 at M_UV=-16.2
        b0, Ms, n, a1, a2 = 0.39, -16.2, 0.91, 0.48, -0.51
        f = b0 / (10.0 ** (-0.4 * (M - Ms) * a1 * n) + 10.0 ** (-0.4 * (M - Ms) * a2 * n)) ** (1.0 / n)
        return np.clip(f, 0.0, 1.0)
    if name == "Jecmen26_beta_Ch22":
        # Applying Chisholm+22 (sigma_beta=0.34, cap=-2.7) to GLIMPSE+JADES flattened beta(M)
        return fesc_from_beta_gauss(beta_UV_Jecmen26(M), 1.3e-4, -1.22, sigma_beta, -2.7, n_gh)
    if name == "Austin25_beta_Ch22":
        return fesc_from_beta_gauss(beta_UV_Austin25(M), 1.3e-4, -1.22, 0.0, -2.7, n_gh)
    if name == "Giovinazzo25_tab3":
        # Giovinazzo+25 (2507.01096) Table 3 mean f_esc (~0.12 flat in [-22.6, -18.4])
        return np.full_like(M, 0.12)
    if name == "Papovich25_low":
        # Papovich+25 (2505.08870) Table 6 volume-averaged <f_esc> for M_UV < -13
        zs = np.array([5.0, 6.0, 7.0, 8.0])
        fs = np.array([0.058, 0.058, 0.024, 0.025])
        return np.full_like(M, float(np.interp(np.clip(z, 5.0, 8.0), zs, fs)))
    raise ValueError(f"Unknown f_esc model: {name}")


def sigma_xi_papovich25_tab3(M: np.ndarray, z: float) -> np.ndarray:
    """
    Measured (M_UV, z)-binned Gaussian scatter sigma(log10 xi_ion) [dex] from
    Papovich+25 (arXiv:2505.08870) Table 3 (bins: [-22,-20], [-20,-19], [-19,-18], [-18,-16],
    held at the faintest measured bin faintward of -16 and at 6.5<z<9.0 for z>=6.5).
    """
    M = np.asarray(M, dtype=float)
    if z < 5.5:
        return np.where(M < -20.0, 0.13, np.where(M < -18.0, 0.19, 0.25))
    if z < 6.5:
        return np.where(M < -20.0, 0.14, np.where(M < -19.0, 0.19, np.where(M < -18.0, 0.15, 0.19)))
    return np.where(M < -20.0, 0.14, np.where(M < -19.0, 0.16, np.where(M < -18.0, 0.14, 0.31)))


# ---------------------------------------------------------------------------
# Compute ionizing emissivity n_dot_ion(z) [s^-1 cMpc^-3]
# ---------------------------------------------------------------------------
def compute_ndot_ion(
    z: float,
    uvlf: str = "B21_D24",
    xi_model: str = "Simmonds24a",
    fesc_model: str = "Ch22_ZF24_cap",
    M_lim: float = -13.0,
    M_bright: float = -24.0,
    dM: float = 0.05,
    sigma_xi_dex: float = 0.0,
    sigma_xi_fn: Optional[Callable[[np.ndarray, float], np.ndarray]] = None,
    xi0_escape_corr: bool = False,
    sigma_beta: float = 0.34,
    n_gh: int = 41,
    dlog_phi: float = 0.0,
    dalpha: float = 0.0,
    M_turn: float = -12.3,
    beta_turn: float = 0.0,
    eff_scale: float = 1.0,
    direct_log_xifesc: Optional[float] = None,
    eta_M: float = 0.0,
    gamma_z: float = 0.0,
) -> float:
    """
    Integrate Phi_UV(M, z) * L_UV(M) * <xi_ion * f_esc>(M, z) over [M_bright, M_lim].
    Uses composite Simpson's rule (exact even grid).
    If direct_log_xifesc is provided, uses:
      log10<xi_ion * f_esc>(M, z) = direct_log_xifesc + eta_M*(M+17) + gamma_z*log10((1+z)/7).
    If xi0_escape_corr is True, converts xi_ion,0 (f_esc=0) -> xi_ion = xi_ion,0 / (1 - f_esc)
    (Simmonds+24b arXiv:2409.01286 Sec. 6.1).
    """
    n_pts = int(round((M_lim - M_bright) / dM))
    if n_pts % 2 == 1:
        n_pts += 1
    M = np.linspace(M_bright, M_lim, n_pts + 1)
    phi = get_uvlf(uvlf, M, z, dlog_phi=dlog_phi, dalpha=dalpha, M_turn=M_turn, beta_turn=beta_turn)
    Luv = M_UV_to_L_UV(M)
    if direct_log_xifesc is not None:
        log_xf = direct_log_xifesc + eta_M * (M + 17.0) + gamma_z * np.log10((1.0 + z) / 7.0)
        xf = np.minimum(10.0**log_xf, 10.0**26.5)  # physical upper bound safety (f_esc<=1, extreme xi)
    else:
        xi = get_xi_ion(xi_model, M, z, sigma_dex=sigma_xi_dex)
        if sigma_xi_fn is not None:
            sig_arr = np.asarray(sigma_xi_fn(M, z), dtype=float)
            xi = xi * np.exp(0.5 * (sig_arr * np.log(10.0)) ** 2)
        fe = get_fesc(fesc_model, M, z, sigma_beta=sigma_beta, n_gh=n_gh)
        if xi0_escape_corr:
            xi = xi / np.maximum(1.0 - fe, 1.0e-6)
        xf = xi * fe * eff_scale
    integrand = phi * Luv * xf
    return float(integrate.simpson(integrand, x=M))


def compute_rho_uv(
    z: float,
    uvlf: str = "GLIMPSE_G26",
    M_lim: float = -13.0,
    M_bright: float = -24.0,
    dM: float = 0.05,
    dlog_phi: float = 0.0,
    dalpha: float = 0.0,
    M_turn: float = -12.3,
    beta_turn: float = 0.0,
) -> float:
    n_pts = int(round((M_lim - M_bright) / dM))
    if n_pts % 2 == 1:
        n_pts += 1
    M = np.linspace(M_bright, M_lim, n_pts + 1)
    phi = get_uvlf(uvlf, M, z, dlog_phi=dlog_phi, dalpha=dalpha, M_turn=M_turn, beta_turn=beta_turn)
    return float(integrate.simpson(phi * M_UV_to_L_UV(M), x=M))


# ---------------------------------------------------------------------------
# Gnedin (2023/2024) Mini-halo Sink Kernel (arXiv:2312.00891 Eqs. 1-4)
# ---------------------------------------------------------------------------
def gnedin23_psi(Gamma12: np.ndarray | float, mode: str = "FID") -> np.ndarray | float:
    g = np.maximum(np.asarray(Gamma12, dtype=float), 1e-6)
    if mode == "PL":
        return (g / 0.3) ** 0.3
    if mode == "FID":
        return np.where(g > 0.15, 0.87055 * (g / 0.15) ** 0.2, 0.87055 * (g / 0.15) ** 0.32)
    if mode == "SAT":
        x = (g / 0.3) ** 0.5
        return 2.25 * x / (1.0 + 1.25 * x)
    raise ValueError(f"Unknown Gnedin23 psi mode: {mode}")


def gnedin23_excess_deltaC(
    z_grid: np.ndarray,
    Q_grid: np.ndarray,
    cosmo: Cosmology,
    Gamma12_of_z: Callable[[float], float] | float = 0.15,
    mode: str = "FID",
    t100_min: float = 0.1,
    delta_var_factor: float = 1.0,
    deriv_mode: str = "const_rate",
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Causal convolution of the instantaneous rate derivative of Gnedin (2023, 2312.00891) Eq. (1):
      N_REC(t | z_i) / N_UNI(t | z_i) = 1 + A(z_i) * t_100^(-0.55),
      A(z_i) = 5 * psi(Gamma(z_i)) * ((1+z_i)/9)^(-3.8),  t_100 = (t - t_i) / (100 Myr).

    Because Eq. (1) gives the *cumulative* recombination ratio N_REC/N_UNI, the instantaneous
    excess recombination rate d(N_REC - N_UNI)/dt divided by the uniform rate R_UNI(t) is:
      - deriv_mode="const_rate" (default): approximating N_UNI(t|z_i) ~ R_UNI * (t - t_i) gives
        d/dt_100 [A * t_100^0.45] = 0.45 * A * t_100^(-0.55).
      - deriv_mode="exact_expanding": exact product-rule derivative using N_UNI(t|z_i) = int_{t_i}^t R_UNI(t') dt',
        yielding max(0, 1 - 0.55 * R_bar_UNI / R_UNI(t)) * A * t_100^(-0.55).
        (Clamped at >= 0 because the Chan+23 power-law fit t_100^-0.55 breaks down at large t/t_i
        and for t_100 < 1, regulated below t100_min.)
    (Note: the uniform-medium term '1' is already inside C_IGM >= 1.)
    Returns (delta_C_mh(z_grid), N_rec_mh_excess_per_H(z_grid)).
    """
    if deriv_mode not in ("const_rate", "exact_expanding"):
        raise ValueError(f"Unknown deriv_mode: {deriv_mode}")
    # Ensure ascending time (descending z)
    order = np.argsort(-z_grid)
    zs = z_grid[order]
    Qs = np.clip(Q_grid[order], 0.0, 1.0)
    ts = np.array([cosmo.t_cosmic_s(float(z)) for z in zs])
    R_uni_rel = (1.0 + zs) ** 3  # proportional to uniform recombination rate R_UNI(t)
    cum_R = np.zeros_like(zs)
    cum_R[1:] = integrate.cumulative_trapezoid(R_uni_rel, ts)

    dQ = np.zeros_like(Qs)
    dQ[1:] = np.maximum(np.diff(Qs), 0.0)
    dQ[0] = Qs[0]

    dC = np.zeros_like(zs)
    for k in range(len(zs)):
        if Qs[k] <= 1e-9:
            continue
        dt_s = ts[k] - ts[: k + 1]
        t100 = np.maximum(dt_s / (100.0 * MYR_S), t100_min)
        g_i = np.array([Gamma12_of_z(float(zi)) if callable(Gamma12_of_z) else float(Gamma12_of_z) for zi in zs[: k + 1]])
        psi = gnedin23_psi(g_i, mode=mode)
        A_i = 5.0 * psi * ((1.0 + zs[: k + 1]) / 9.0) ** (-3.8)
        if deriv_mode == "const_rate":
            fac = 0.45
        else:
            # R_bar_UNI = (cum_R[k] - cum_R[i]) / dt_s; at dt_s=0 (i=k), R_bar/R = 1 -> fac = 0.45
            ratio = np.ones(k + 1)
            pos = dt_s > 0.0
            ratio[pos] = (cum_R[k] - cum_R[: k + 1][pos]) / (dt_s[pos] * R_uni_rel[k])
            fac = np.maximum(0.0, 1.0 - 0.55 * ratio)
        kernel = fac * A_i * t100 ** (-0.55)
        # Weight by newly ionized fraction normalized to currently ionized volume (so it multiplies Q in Q/t_rec)
        dC[k] = delta_var_factor * float(np.sum(kernel * dQ[: k + 1]) / Qs[k])

    # Cumulative excess recombinations per cosmic H atom using uniform recombination rate at T=1e4 K Case B
    nH_z = cosmo.n_H0_cm3 * (1.0 + zs) ** 3
    rate_uni = cosmo.chi_e_HeI * alpha_B(1.0e4) * nH_z
    N_mh = np.zeros_like(zs)
    dt = np.diff(ts)
    integrand = Qs * dC * rate_uni
    N_mh[1:] = np.cumsum(0.5 * (integrand[:-1] + integrand[1:]) * dt)

    inv = np.empty_like(order)
    inv[order] = np.arange(len(order))
    return dC[inv], N_mh[inv]


# ---------------------------------------------------------------------------
# Davies+24 (2406.18186) & Asthana+24 (2412.01906) Clumping <-> MFP/Gamma
# ---------------------------------------------------------------------------
def clumping_from_gamma_mfp(
    z: float,
    Gamma12: float,
    lam_pMpc: float,
    cosmo: Cosmology = COSMO_DAVIES24,
    alpha_b: float = 1.0,
    alpha_lam: float = 1.0,
    T_K: float = 1.0e4,
    case: str = "B",
    x_HI: float = 0.0,
) -> float:
    """
    Exact dimensionally corrected Davies+24 (2406.18186) Eqs. (15) & (17)
    (see Asthana+24 2412.01906 footnote 2: Eq. 16 of Davies+24 had a typo nu_HI in denom).
    Assumes sigma_HI(nu) = sigma_0 * (nu/nu_HI)^(-3), integrated over [nu_HI, 4 nu_HI].
    """
    Gamma = Gamma12 * 1.0e-12
    lam_cm = lam_pMpc * MPC_CM
    f1 = (1.0 - 4.0 ** (-(alpha_b + 3.0))) / (alpha_b + 3.0)
    if abs(alpha_b + alpha_lam) < 1e-8:
        f2 = np.log(4.0)
    else:
        f2 = (1.0 - 4.0 ** (-(alpha_b + alpha_lam))) / (alpha_b + alpha_lam)
    four_pi_J_over_h = Gamma / (SIGMA_HI_0_CM2 * f1)
    nHz = cosmo.n_H0_cm3 * (1.0 + z) ** 3
    a_r = alpha_rec(T_K, case=case)
    return float((four_pi_J_over_h / lam_cm) * f2 / (a_r * cosmo.chi_e_HeI * ((1.0 - x_HI) ** 2) * nHz**2))


def gamma12_from_ndot_mfp(
    z: float,
    ndot_ion_cMpc3: float,
    lam_pMpc: float,
    alpha_s: float = 2.0,
    alpha_lam: float = 1.0,
) -> float:
    """
    Local-source approximation (Bosman & Davies 2024 Eq. 3-6, Becker & Bolton 2013):
      eps_nu(nu_HI) / h = ndot_ion_phys * alpha_s / (1 - 4^-alpha_s)
      Gamma_HI = (eps_nu(nu_HI)/h) * lam_phys * sigma_0 * (1 - 4^-(alpha_s-alpha_lam+3)) / (alpha_s-alpha_lam+3)
    Wait: check spectral slope sign!
      eps_nu ~ nu^-alpha_s, lam_nu ~ nu^+alpha_lam => J_nu = eps_nu * lam_nu / (4 pi) ~ nu^-(alpha_s - alpha_lam)
      So alpha_b = alpha_s - alpha_lam (Davies+24 footnote 3: alpha_eps = alpha_b + alpha_lam!).
    """
    ndot_phys = ndot_ion_cMpc3 * ((1.0 + z) / MPC_CM) ** 3
    lam_cm = lam_pMpc * MPC_CM
    f_src = (1.0 - 4.0 ** (-alpha_s)) / alpha_s
    alpha_b = alpha_s - alpha_lam
    f_sig = (1.0 - 4.0 ** (-(alpha_b + 3.0))) / (alpha_b + 3.0)
    Gamma = (ndot_phys / f_src) * lam_cm * SIGMA_HI_0_CM2 * f_sig
    return float(Gamma / 1.0e-12)


# ---------------------------------------------------------------------------
# Thomson optical depth tau_e
# ---------------------------------------------------------------------------
def tau_e_integral(
    z_grid: np.ndarray,
    Q_HII_grid: np.ndarray,
    cosmo: Cosmology,
    he2_mode: str = "tanh_3.5",
    include_residual_xe: bool = False,
) -> Tuple[float, np.ndarray]:
    """
    Exact Thomson scattering optical depth from z=0 to z_max=z_grid.max().
    HeI tracks HI (Q_HeII = Q_HII).
    he2_mode:
      - 'tanh_3.5': Ilić, Tristram+25 (2504.13254 Sec. 2): tanh((3.5 - z)/0.5)
      - 'step_4.0': Muñoz+24 (2404.07250 Sec. 3): instant HeII reionization at z=4.0
      - 'step_3.5': instant at z=3.5
    Returns (tau_total, cumulative_tau_from_0_to_z).
    """
    order = np.argsort(z_grid)
    zs = z_grid[order]
    Qs = np.clip(Q_HII_grid[order], 0.0, 1.0)
    if include_residual_xe:
        Qs = np.maximum(Qs, 2.0e-4)

    # Prepend fine low-z grid from 0 to zs[0] with Q_HII = 1.0
    if zs[0] > 0.0:
        z_low = np.linspace(0.0, zs[0], max(int(round(zs[0] / 0.02)) + 1, 51))[:-1]
        z_all = np.concatenate([z_low, zs])
        Q_all = np.concatenate([np.ones_like(z_low), Qs])
    else:
        z_all, Q_all = zs, Qs

    if he2_mode == "tanh_3.5":
        Q_HeIII = 0.5 * (1.0 + np.tanh((3.5 - z_all) / 0.5))
    elif he2_mode == "step_4.0":
        Q_HeIII = (z_all <= 4.0).astype(float)
    elif he2_mode == "step_3.5":
        Q_HeIII = (z_all <= 3.5).astype(float)
    else:
        raise ValueError(f"Unknown he2_mode: {he2_mode}")

    f_e = Q_all * (1.0 + cosmo.y_He) + Q_HeIII * cosmo.y_He
    dtau_dz = C_LIGHT_CM_S * SIGMA_T_CM2 * cosmo.n_H0_cm3 * f_e * (1.0 + z_all) ** 2 / cosmo.H(z_all)
    cum = np.zeros_like(z_all)
    cum[1:] = integrate.cumulative_trapezoid(dtau_dz, z_all)
    # Interpolate back to original z_grid
    cum_on_grid = np.interp(z_grid, z_all, cum)
    return float(cum[-1]), cum_on_grid


# ---------------------------------------------------------------------------
# Coupled Reionization ODE Solver (RK4, fixed step dz for convergence control)
# ---------------------------------------------------------------------------
@dataclass
class ReionResult:
    z: np.ndarray
    Q_HII: np.ndarray
    x_HI: np.ndarray
    ndot_ion: np.ndarray          # s^-1 cMpc^-3
    C_eff: np.ndarray
    N_emit_per_H: np.ndarray      # cumulative emitted escaping photons per H atom
    N_rec_per_H: np.ndarray       # cumulative recombinations per H atom
    tau_e: float
    tau_cum: np.ndarray
    z_50: float
    z_end: float                  # highest z where Q_HII >= 0.99 (or nan)
    z_90: float                   # highest z where Q_HII >= 0.90


def _crossing_z(z_desc: np.ndarray, Q_desc: np.ndarray, level: float) -> float:
    """Redshift where Q_HII first crosses `level` moving forward in time (decreasing z)."""
    idx = np.where(Q_desc >= level)[0]
    if len(idx) == 0:
        return float("nan")
    i = int(idx[0])
    if i == 0:
        return float(z_desc[0])
    q0, q1 = Q_desc[i - 1], Q_desc[i]
    z0, z1 = z_desc[i - 1], z_desc[i]
    if q1 == q0:
        return float(z1)
    return float(z0 + (level - q0) * (z1 - z0) / (q1 - q0))


def solve_reionization(
    ndot_func: Callable[[float], float],
    cosmo: Cosmology = COSMO_PLANCK18,
    C_func: Callable[[float, float], float] | float = 3.0,
    T_K: float = 1.0e4,
    case: str = "B",
    z_start: float = 20.0,
    z_end_grid: float = 4.0,
    dz: float = 0.02,
    he2_mode: str = "tanh_3.5",
    minihalo_mode: Optional[str] = None,
    minihalo_Gamma12: float | Callable[[float], float] = 0.15,
    minihalo_t100_min: float = 0.1,
    minihalo_delta_var: float = 1.0,
    minihalo_deriv_mode: str = "const_rate",
    minihalo_iters: int = 4,
    source_suppression_factor: float = 1.0,
    include_residual_xe: bool = False,
) -> ReionResult:
    """
    Solve the Madau+99 volume-averaged ionization ODE from z_start down to z_end_grid
    using 4th-order Runge-Kutta on a uniform redshift grid with step dz:

      dQ/dt = (ndot_ion(z) / n_H0) * source_suppression_factor - Q / t_rec(z)
      1/t_rec(z) = C_eff(z, Q) * alpha_rec(T_K, case) * chi_e * n_H0 * (1+z)^3

    Since z decreases as t increases: dQ/dz = -|dt/dz| * dQ/dt.
    Q is clamped to [0, 1] after each step (two-phase IGM saturation).
    When minihalo_mode is set ('PL', 'FID', or 'SAT'), performs fixed-point iteration
    adding causal Gnedin+23 (2312.00891) Delta C_mh(z) on top of C_func.
    """
    n_steps = int(round((z_start - z_end_grid) / dz))
    z_desc = np.linspace(z_start, z_end_grid, n_steps + 1)
    dz_act = (z_start - z_end_grid) / n_steps
    nH0_cMpc3 = cosmo.n_H0_cMpc3
    a_r = alpha_rec(T_K, case=case)

    ndot_arr = np.array([float(ndot_func(float(z))) for z in z_desc]) * source_suppression_factor
    ndot_interp = interpolate.interp1d(z_desc[::-1], ndot_arr[::-1], kind="linear", fill_value="extrapolate")

    dC_mh = np.zeros_like(z_desc)
    n_iter = minihalo_iters if minihalo_mode is not None else 1

    for _it in range(n_iter):
        dC_interp = interpolate.interp1d(z_desc[::-1], dC_mh[::-1], kind="linear", fill_value="extrapolate")

        def _C_tot(z_val: float, q_val: float) -> float:
            cb = float(C_func(z_val, q_val)) if callable(C_func) else float(C_func)
            return cb + float(dC_interp(z_val))

        def _rhs_dz(z_val: float, q_val: float) -> float:
            # dQ/dz = -|dt/dz| * (src - rec)
            src = float(ndot_interp(z_val)) / nH0_cMpc3
            rec_rate = _C_tot(z_val, q_val) * a_r * cosmo.chi_e_HeI * cosmo.n_H0_cm3 * (1.0 + z_val) ** 3
            return -float(cosmo.dt_dz(z_val)) * (src - q_val * rec_rate)

        Q = np.zeros_like(z_desc)
        C_arr = np.zeros_like(z_desc)
        C_arr[0] = _C_tot(float(z_desc[0]), 0.0)
        h = -dz_act
        for i in range(n_steps):
            zi = float(z_desc[i])
            qi = float(Q[i])
            k1 = _rhs_dz(zi, qi)
            k2 = _rhs_dz(zi + 0.5 * h, np.clip(qi + 0.5 * h * k1, 0.0, 1.0))
            k3 = _rhs_dz(zi + 0.5 * h, np.clip(qi + 0.5 * h * k2, 0.0, 1.0))
            k4 = _rhs_dz(zi + h, np.clip(qi + h * k3, 0.0, 1.0))
            qn = qi + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            Q[i + 1] = float(np.clip(qn, 0.0, 1.0))
            C_arr[i + 1] = _C_tot(float(z_desc[i + 1]), Q[i + 1])

        if minihalo_mode is not None:
            dC_new, _ = gnedin23_excess_deltaC(
                z_desc,
                Q,
                cosmo=cosmo,
                Gamma12_of_z=minihalo_Gamma12,
                mode=minihalo_mode,
                t100_min=minihalo_t100_min,
                delta_var_factor=minihalo_delta_var,
                deriv_mode=minihalo_deriv_mode,
            )
            dC_mh = 0.5 * dC_mh + 0.5 * dC_new

    # Cumulative emitted & recombined photons per H atom
    ts = np.array([cosmo.t_cosmic_s(float(z)) for z in z_desc])
    dt = np.diff(ts)
    src_rate = ndot_arr / nH0_cMpc3
    rec_rate_arr = Q * C_arr * a_r * cosmo.chi_e_HeI * cosmo.n_H0_cm3 * (1.0 + z_desc) ** 3
    N_emit = np.zeros_like(z_desc)
    N_rec = np.zeros_like(z_desc)
    N_emit[1:] = np.cumsum(0.5 * (src_rate[:-1] + src_rate[1:]) * dt)
    N_rec[1:] = np.cumsum(0.5 * (rec_rate_arr[:-1] + rec_rate_arr[1:]) * dt)

    tau_tot, tau_cum = tau_e_integral(z_desc, Q, cosmo=cosmo, he2_mode=he2_mode, include_residual_xe=include_residual_xe)

    return ReionResult(
        z=z_desc,
        Q_HII=Q,
        x_HI=1.0 - Q,
        ndot_ion=ndot_arr,
        C_eff=C_arr,
        N_emit_per_H=N_emit,
        N_rec_per_H=N_rec,
        tau_e=tau_tot,
        tau_cum=tau_cum,
        z_50=_crossing_z(z_desc, Q, 0.50),
        z_90=_crossing_z(z_desc, Q, 0.90),
        z_end=_crossing_z(z_desc, Q, 0.99),
    )


def solve_reionization_fast_vec(
    ndot_matrix: np.ndarray,
    z_desc: np.ndarray,
    C_matrix: np.ndarray,
    cosmo: Cosmology,
    T_K: float = 1.0e4,
    case: str = "B",
    he2_mode: str = "tanh_3.5",
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Vectorized RK2/trapezoidal-exact-exponential integrator over a batch of N models.
    Input:
      ndot_matrix: (N, nz) s^-1 cMpc^-3 at z_desc (descending)
      C_matrix:    (N, nz) or (N, 1) effective clumping factor
    Returns:
      Q_matrix:    (N, nz) ionized fraction in [0, 1]
      tau_vec:     (N,) Thomson optical depth integrated from 0 to z_desc[0]
    Uses exact integrating factor over each step dt:
      Q_{i+1} = Q_i * exp(-r*dt) + (s/r) * (1 - exp(-r*dt))  (unconditionally stable!)
    """
    N, nz = ndot_matrix.shape
    ts = np.array([cosmo.t_cosmic_s(float(z)) for z in z_desc])
    dt = np.diff(ts)  # (nz-1,)
    a_r = alpha_rec(T_K, case=case)
    nH0_cMpc3 = cosmo.n_H0_cMpc3
    base_rec = a_r * cosmo.chi_e_HeI * cosmo.n_H0_cm3 * (1.0 + z_desc) ** 3  # (nz,)

    if C_matrix.ndim == 1 or C_matrix.shape[1] == 1:
        C_full = np.broadcast_to(C_matrix.reshape(N, 1), (N, nz))
    else:
        C_full = C_matrix

    Q = np.zeros((N, nz), dtype=float)
    for i in range(nz - 1):
        dti = dt[i]
        s = 0.5 * (ndot_matrix[:, i] + ndot_matrix[:, i + 1]) / nH0_cMpc3
        r = 0.5 * (C_full[:, i] * base_rec[i] + C_full[:, i + 1] * base_rec[i + 1])
        rdt = r * dti
        ex = np.exp(-rdt)
        # Safe when rdt -> 0
        q_eq_fac = np.where(rdt > 1e-8, (1.0 - ex) / np.maximum(r, 1e-300), dti * (1.0 - 0.5 * rdt))
        Q[:, i + 1] = np.clip(Q[:, i] * ex + s * q_eq_fac, 0.0, 1.0)

    # Vectorized tau_e: z_low (0 to z_desc[-1]) + z_asc (z_desc[::-1])
    z_asc = z_desc[::-1]
    z_low = np.linspace(0.0, float(z_asc[0]), 201)[:-1]
    z_all = np.concatenate([z_low, z_asc])
    if he2_mode == "tanh_3.5":
        Q_HeIII = 0.5 * (1.0 + np.tanh((3.5 - z_all) / 0.5))
    elif he2_mode == "step_4.0":
        Q_HeIII = (z_all <= 4.0).astype(float)
    else:
        raise ValueError(he2_mode)
    kernel = C_LIGHT_CM_S * SIGMA_T_CM2 * cosmo.n_H0_cm3 * (1.0 + z_all) ** 2 / cosmo.H(z_all)
    # Trapezoid weights
    w = np.zeros_like(z_all)
    w[0] = 0.5 * (z_all[1] - z_all[0])
    w[-1] = 0.5 * (z_all[-1] - z_all[-2])
    w[1:-1] = 0.5 * (z_all[2:] - z_all[:-2])
    w_k = w * kernel  # (n_all,)
    n_low = len(z_low)
    tau_low = float(np.sum(w_k[:n_low] * (1.0 + cosmo.y_He + Q_HeIII[:n_low] * cosmo.y_He)))
    tau_he_hi = float(np.sum(w_k[n_low:] * (Q_HeIII[n_low:] * cosmo.y_He)))
    w_hi = w_k[n_low:] * (1.0 + cosmo.y_He)
    tau_vec = tau_low + tau_he_hi + Q[:, ::-1] @ w_hi
    return Q, tau_vec

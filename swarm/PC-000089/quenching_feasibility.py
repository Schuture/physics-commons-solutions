#!/usr/bin/env python3
"""
Coupled Finite-Time BH-Growth, Compact-Potential Energetics, and LambdaCDM Abundance
Feasibility Bounds for Earliest Massive Quiescent Galaxies (PC-000089).

Components:
1. Exact Planck 2018 LambdaCDM cosmology + full Eisenstein & Hu (1998, Eqs. 1-24) baryonic
   transfer function (plus no-wiggle sensitivity check) + Sheth-Tormen (1999), Tinker+2008,
   and Watson+2013 halo mass functions. Benchmarked against Boylan-Kolchin (2023, 2208.01611)
   and Turner+2026 (2509.16111) FLARES 2.12 dex abundance gap.
2. Prugniel-Simien deprojected Sersic (verified within <=0.58% of exact numerical Abel inversion
   across n=2.3-8.8) + truncated-at-R_vir NFW composite core & halo binding energies across all 12
   directly measured-morphology (out of 15 coordinate-deduplicated) JWST spec-z QGs:
   - Proposition 1: Thornton et al. (1998, astro-ph/9706175, Sec 4) late-stage isolated supernova
     energy deficit vs. corrected Kim & Ostriker (2015, arXiv:1410.1537, Eq. 34) density-dependent
     terminal radial momentum budget (P_SN/m_* = 2800 n_H^-0.17 km/s at 1 SN/100 Msun, cross-checked
     against Martizzi+2015 arXiv:1409.4425 Eq. 18 inhomogeneous fit simulated up to 10^4 cm^-3),
     with explicit domain (11/12 cores > 100 cm^-3), shell-velocity/cancellation, local core
     dynamical-time force-balance, and pre-cooling overlap porosity limits.
   - Proposition 2: Two-scale candidate AGN core-clearing vs halo-retention energy ratio
     R_ch = E_core / E_halo and preventative cold-stream maintenance Eddington ratio lambda_maint,
     characterizing core-vs-halo binding in RUBIES-UDS-QG-z7 and NS_274 alongside preventative
     maintenance in GS-9209 (observed log M_BH = 8.7).
   - Proposition 3: Logarithmic photon-trapping slim-disk finite-time growth rate (verified against
     DOP853 and within 2-5% of Madau+2014 Eqs. 3-6, cross-checked explicitly) coupled to Bower+2017
     SN-buoyancy BH-growth onset epoch t_onset(M_h >= M_h,onset).
3. Cosmological quenched population synthesis across z = 2.5..7.3 directly confronting ALL 7
   non-overlapping 2024-2026 JWST abundance bins (RUBIES, JADES, PRIMER z~6 high-M & low-M,
   RUBIES-UDS-QG-z7) plus FLARES (-7.92):
   - Reproduces EAGLE/FLARES success at z <= 4.5 and its ~2.1 dex shortfall at z = 7.3;
   - Demonstrates the model's "FFB Self-Trap" (boosting eps_star without accelerating BH growth lowers n_Q);
   - Maps the gated two-sided 95% CL feasibility corridor bounded below by RQG-z7/RUBIES and
     above by PRIMER z~6 dual constraints (log n_Q < -6.0 at M* > 10^10.6; -5.70 at 9.5-10.6).
4. Explicit 3-level numerical convergence table (N_k, N_m, N_r, N_zp) running one refinement
   beyond baseline, plus HMF, transfer-function, and parameter-sensitivity audits.
"""

import csv
import json
import math
import os
import time
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import interp1d
from scipy.optimize import brentq
from scipy.special import ndtr, gammaincinv

TRAPEZOID = getattr(np, "trapezoid", getattr(np, "trapz", None))

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
QG_CSV = os.path.join(SCRIPT_DIR, "jwst_highz_qg_catalog.csv")
ND_CSV = os.path.join(SCRIPT_DIR, "jwst_qg_number_densities.csv")
OUT_JSON = os.path.join(SCRIPT_DIR, "feasibility_results.json")

# Planck 2018 flat LambdaCDM parameters (Boylan-Kolchin 2023, arXiv:2208.01611)
H0 = 67.32
h = H0 / 100.0
OMEGA_M = 0.3158
OMEGA_B = 0.04938
OMEGA_C = OMEGA_M - OMEGA_B
OMEGA_L = 1.0 - OMEGA_M
F_B = OMEGA_B / OMEGA_M  # 0.156365
N_S = 0.96605
SIGMA_8_TARGET = 0.8120
T_CMB = 2.7255

# Physical constants (CGS)
G_CGS = 6.67430e-8
C_CGS = 2.99792458e10
M_SUN = 1.98847e33
PC_CM = 3.08567758149e18
MPC_CM = 1e6 * PC_CM
YR_S = 3.15576e7
GYR_S = 1e9 * YR_S
SIGMA_T = 6.6524587321e-25
M_P = 1.67262192369e-24
RHO_CRIT_0 = (3.0 * (H0 * 1e5 / MPC_CM) ** 2 / (8.0 * math.pi * G_CGS)) * (MPC_CM ** 3 / M_SUN)
RHO_M_0 = OMEGA_M * RHO_CRIT_0

T_EDD_GYR = (SIGMA_T * C_CGS / (4.0 * math.pi * G_CGS * M_P)) / GYR_S  # 0.4505 Gyr (pure H)
L_EDD_PER_MSUN = 4.0 * math.pi * G_CGS * M_SUN * M_P * C_CGS / SIGMA_T  # 1.257e38 erg/s/Msun
ETA_SN_ERG_MSUN = 1.0e49          # Core-collapse SN kinetic energy per Msun stars formed (10^51 erg / 100 Msun; Chabrier/Kroupa)
T98_EPS_KIN = 0.0852              # Thornton et al. (1998, astro-ph/9706175, Sec 4 p.35): E_Rkin = 8.52e49 erg at t_f=13 t_0
T98_EPS_TH_NORM = 0.0183          # Thornton et al. (1998, Sec 4 p.35): E_Rth = 1.83e49 n_0^-0.23 (Z/Zsun)^-0.24 erg, n_0 = rho_0/m_H = 1.4 n_H
T98_EPS_TH_ALPHA = -0.23
T98_N0_MAX_CM3 = 1330.0           # Maximum simulated n_0 = rho_0/m_H in Thornton et al. (1998, Table 2)
P_SN_KO15_NORM_KMS = 2800.0       # Kim & Ostriker (2015, arXiv:1410.1537, Eq. 34): 2.8e5 Msun km/s per SN / 100 Msun
P_SN_KO15_ALPHA = -0.17           # Density scaling exponent (simulated over n_0 = 0.1-100 cm^-3)
KO15_N_MIN_CM3 = 0.1
KO15_N_MAX_CM3 = 100.0
V_SF_KO15_NORM_KMS = 202.0        # Kim & Ostriker (2015, Eq. 9) shell-formation shock speed at n_0 = 1 cm^-3, E_51 = 1
V_SF_KO15_ALPHA = 0.13
P_SN_M15_INHOM_100_KMS = 1110.0   # Martizzi, Faucher-Giguere & Quataert (2015, arXiv:1409.4425, Eq. 18; Z=Zsun, n_H up to 10^4 cm^-3)
P_SN_M15_INHOM_ALPHA = -0.190


def sn_energy_frac_t98(n_H_cm3, z_solar=1.0):
    """
    Thornton et al. (1998, ApJ 500:95, astro-ph/9706175, Sec 4 p.35) retained SN energy fractions at t_f = 13 t_0:
      n_0 = rho_0 / m_H = 1.4 * n_H; E_Rkin = 8.52e49 erg (density-independent),
      E_Rth = 1.83e49 * n_0^-0.23 * (Z/Zsun)^-0.24 erg.
    Returns (eps_tot, eps_kin, eps_th) as fractions of E_51 = 10^51 erg.
    """
    n0 = max(1.4 * n_H_cm3, 1.33e-3)
    eps_kin = T98_EPS_KIN
    eps_th = T98_EPS_TH_NORM * (n0 ** T98_EPS_TH_ALPHA) * (z_solar ** (-0.24))
    return eps_kin + eps_th, eps_kin, eps_th


def sn_vrms_t98_kms(n_H_cm3, z_solar=1.0):
    """Thornton et al. (1998, Sec 4) late-stage (13 t_0) rms shell velocity sqrt(2 E_Rkin / M_R) [km/s]."""
    n0 = max(1.4 * n_H_cm3, 1.33e-3)
    M_R_g = 1.44e4 * (n0 ** (-0.24)) * (z_solar ** (-0.28)) * M_SUN
    return math.sqrt(2.0 * (T98_EPS_KIN * 1e51) / M_R_g) / 1e5


def sn_momentum_ko15_kms(n_H_cm3):
    """Kim & Ostriker (2015, arXiv:1410.1537, Eq. 34) two-phase terminal radial SN momentum per Msun formed [km/s] at 1 SN/100 Msun."""
    return P_SN_KO15_NORM_KMS * (max(n_H_cm3, 1e-6) ** P_SN_KO15_ALPHA)


def sn_shell_vel_ko15_kms(n_H_cm3):
    """Kim & Ostriker (2015, Eq. 9) SNR shell-formation shock velocity [km/s] for E_51 = 1."""
    return V_SF_KO15_NORM_KMS * (max(n_H_cm3, 1e-6) ** V_SF_KO15_ALPHA)


def sn_momentum_m15_inhom_kms(n_H_cm3, z_solar=1.0):
    """Martizzi et al. (2015, arXiv:1409.4425, Eq. 18) inhomogeneous-ISM terminal SN momentum per Msun formed [km/s] at 1 SN/100 Msun."""
    return P_SN_M15_INHOM_100_KMS * (z_solar ** (-0.114)) * ((max(n_H_cm3, 1e-6) / 100.0) ** P_SN_M15_INHOM_ALPHA)


# =============================================================================
# 1. EXACT COSMOLOGY, EISENSTEIN-HU (1998) FULL TRANSFER FUNCTION & HMF
# =============================================================================

def cosmic_time_gyr_exact(z):
    H0_gyr = (H0 * 1e5 / MPC_CM) * GYR_S
    val, _ = quad(lambda zp: 1.0 / ((1.0 + zp) * math.sqrt(OMEGA_M * (1.0 + zp) ** 3 + OMEGA_L)), z, np.inf, epsrel=1e-11)
    return val / H0_gyr


# Precomputed cubic spline lookup for t(z) and z(t) on z in [0, 40] (error < 3e-8 Gyr on z in [2, 25])
_Z_TAB = np.concatenate([np.linspace(0.0, 12.0, 241), np.linspace(12.2, 40.0, 140)])
_T_TAB = np.array([cosmic_time_gyr_exact(zv) for zv in _Z_TAB])
_INTERP_T_OF_Z = interp1d(_Z_TAB, _T_TAB, kind="cubic")
_INTERP_Z_OF_T = interp1d(_T_TAB[::-1], _Z_TAB[::-1], kind="cubic")


def cosmic_time_gyr(z):
    if np.ndim(z) == 0:
        return float(_INTERP_T_OF_Z(float(z)))
    return _INTERP_T_OF_Z(z)


def z_from_cosmic_time(t_gyr):
    return float(_INTERP_Z_OF_T(float(t_gyr)))


def comoving_dist_mpc(z):
    val, _ = quad(lambda zp: (C_CGS / 1e5) / (H0 * math.sqrt(OMEGA_M * (1.0 + zp) ** 3 + OMEGA_L)), 0.0, z, epsrel=1e-10)
    return val


def survey_volume_mpc3(area_arcmin2, z1, z2):
    sr = area_arcmin2 * (math.pi / (180.0 * 60.0)) ** 2
    d1, d2 = comoving_dist_mpc(z1), comoving_dist_mpc(z2)
    return (sr / 3.0) * (d2 ** 3 - d1 ** 3)


def linear_growth_factor(z):
    def unnorm(zz):
        a = 1.0 / (1.0 + zz)
        val, _ = quad(lambda ap: 1.0 / (ap * math.sqrt(OMEGA_M / ap ** 3 + OMEGA_L)) ** 3, 0.0, a, epsrel=1e-10)
        return 2.5 * OMEGA_M * math.sqrt(OMEGA_M / a ** 3 + OMEGA_L) * val
    return unnorm(z) / unnorm(0.0)


def eh98_transfer_full(k_mpc):
    """Full Eisenstein & Hu (1998, ApJ 496:605, Eqs. 1-24) baryonic + CDM transfer function (k in Mpc^-1)."""
    omh2 = OMEGA_M * h * h
    obh2 = OMEGA_B * h * h
    fb = OMEGA_B / OMEGA_M
    fc = OMEGA_C / OMEGA_M
    th = T_CMB / 2.7
    z_eq = 2.50e4 * omh2 * (th ** -4)
    k_eq = 7.46e-2 * omh2 * (th ** -2)
    b1 = 0.313 * (omh2 ** -0.419) * (1.0 + 0.607 * (omh2 ** 0.674))
    b2 = 0.238 * (omh2 ** 0.223)
    z_d = 1291.0 * (omh2 ** 0.251) / (1.0 + 0.659 * (omh2 ** 0.828)) * (1.0 + b1 * (obh2 ** b2))
    R_d = 31.5 * obh2 * (th ** -4) * (1000.0 / z_d)
    R_eq = 31.5 * obh2 * (th ** -4) * (1000.0 / z_eq)
    s = (2.0 / (3.0 * k_eq)) * math.sqrt(6.0 / R_eq) * math.log(
        (math.sqrt(1.0 + R_d) + math.sqrt(R_d + R_eq)) / (1.0 + math.sqrt(R_eq))
    )
    k_silk = 1.6 * (obh2 ** 0.52) * (omh2 ** 0.73) * (1.0 + (10.4 * omh2) ** -0.95)
    q = k_mpc / (13.41 * k_eq)
    a1 = ((46.9 * omh2) ** 0.670) * (1.0 + (32.1 * omh2) ** -0.532)
    a2 = ((12.0 * omh2) ** 0.424) * (1.0 + (45.0 * omh2) ** -0.582)
    alpha_c = (a1 ** (-fb)) * (a2 ** (-(fb ** 3)))
    b1c = 0.944 / (1.0 + (458.0 * omh2) ** -0.708)
    b2c = (0.395 * omh2) ** -0.0266
    beta_c = 1.0 / (1.0 + b1c * ((fc ** b2c) - 1.0))

    def T0_tilde(q_, ac, bc):
        C = 14.2 / ac + 386.0 / (1.0 + 69.9 * (q_ ** 1.08))
        L = np.log(math.e + 1.8 * bc * q_)
        return L / (L + C * q_ * q_)

    f = 1.0 / (1.0 + (k_mpc * s / 5.4) ** 4)
    T_c = f * T0_tilde(q, 1.0, beta_c) + (1.0 - f) * T0_tilde(q, alpha_c, beta_c)
    y = (1.0 + z_eq) / (1.0 + z_d)
    G_y = y * (-6.0 * math.sqrt(1.0 + y) + (2.0 + 3.0 * y) * math.log(
        (math.sqrt(1.0 + y) + 1.0) / (math.sqrt(1.0 + y) - 1.0)
    ))
    alpha_b = 2.07 * k_eq * s * ((1.0 + R_d) ** -0.75) * G_y
    beta_node = 8.41 * (omh2 ** 0.435)
    s_tilde = s / ((1.0 + (beta_node / (k_mpc * s)) ** 3) ** (1.0 / 3.0))
    beta_b = 0.5 + fb + (3.0 - 2.0 * fb) * math.sqrt((17.2 * omh2) ** 2 + 1.0)
    ks_t = k_mpc * s_tilde
    j0 = np.where(ks_t < 1e-4, 1.0 - ks_t * ks_t / 6.0, np.sin(ks_t) / ks_t)
    T_b = (
        T0_tilde(q, 1.0, 1.0) / (1.0 + (k_mpc * s / 5.2) ** 2)
        + alpha_b / (1.0 + (beta_b / (k_mpc * s)) ** 3) * np.exp(-((k_mpc / k_silk) ** 1.4))
    ) * j0
    return fb * T_b + fc * T_c


def eh98_transfer_no_wiggle(k_mpc):
    """Eisenstein & Hu (1998, Eqs. 29-31) smooth no-wiggle transfer function (for transfer sensitivity)."""
    omh2 = OMEGA_M * h * h
    obh2 = OMEGA_B * h * h
    fb = obh2 / omh2
    theta27 = T_CMB / 2.7
    s = 44.5 * math.log(9.83 / omh2) / math.sqrt(1.0 + 10.0 * obh2 ** 0.75)
    alpha_g = 1.0 - 0.328 * math.log(431.0 * omh2) * fb + 0.38 * math.log(22.3 * omh2) * fb * fb
    gamma_eff = OMEGA_M * h * (alpha_g + (1.0 - alpha_g) / (1.0 + (0.43 * k_mpc * s) ** 4))
    q = (k_mpc / h) * (theta27 ** 2) / gamma_eff
    L0 = np.log(2.0 * math.e + 1.8 * q)
    C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
    return L0 / (L0 + C0 * q * q)


class HaloMassFunction:
    def __init__(self, n_k=2000, n_m=600, model="ST99", transfer="EH98_full"):
        self.model = model
        self.transfer = transfer
        self.k = np.logspace(-5.0, 3.0, n_k)
        self.lnk = np.log(self.k)
        Tk = eh98_transfer_full(self.k) if transfer == "EH98_full" else eh98_transfer_no_wiggle(self.k)
        Pk_unnorm = (self.k ** N_S) * (Tk ** 2)
        s8_raw = self._sigma_R(8.0 / h, Pk_unnorm)
        self.Pk = Pk_unnorm * (SIGMA_8_TARGET / s8_raw) ** 2

        self.logM_grid = np.linspace(7.5, 16.0, n_m)
        self.M_grid = 10.0 ** self.logM_grid
        R_grid = np.power(3.0 * self.M_grid / (4.0 * math.pi * RHO_M_0), 1.0 / 3.0)
        sig_grid = np.array([self._sigma_R(R, self.Pk) for R in R_grid])
        self.ln_sig_grid = np.log(sig_grid)
        self.lnM_grid = np.log(self.M_grid)
        self.dlnsig_dlnM = np.gradient(self.ln_sig_grid, self.lnM_grid)
        self._interp_lnsig = interp1d(self.logM_grid, self.ln_sig_grid, kind="cubic")
        self._interp_dls = interp1d(self.logM_grid, self.dlnsig_dlnM, kind="cubic")
        self._Dz_cache = {}

    def _sigma_R(self, R, Pk):
        x = self.k * R
        W = np.where(x < 1e-3, 1.0 - x * x / 10.0, 3.0 * (np.sin(x) - x * np.cos(x)) / (x ** 3))
        integrand = (self.k ** 3 * Pk / (2.0 * math.pi ** 2)) * (W ** 2)
        return math.sqrt(TRAPEZOID(integrand, self.lnk))

    def _Dz(self, z):
        key = round(float(z), 5)
        if key not in self._Dz_cache:
            self._Dz_cache[key] = linear_growth_factor(z)
        return self._Dz_cache[key]

    def f_sigma(self, sig, z):
        delta_c = 1.686
        if self.model == "ST99":
            A, a, p = 0.3222, 0.707, 0.3
            nu_p = np.sqrt(a) * delta_c / sig
            return A * math.sqrt(2.0 / math.pi) * nu_p * (1.0 + nu_p ** (-2.0 * p)) * np.exp(-0.5 * nu_p ** 2)
        elif self.model == "Tinker08":
            z_e = min(z, 2.5)
            A = 0.186 * (1.0 + z_e) ** (-0.14)
            a = 1.47 * (1.0 + z_e) ** (-0.06)
            alpha = 10.0 ** (-((0.75 / math.log10(200.0 / 75.0)) ** 1.2))  # Tinker+2008 Eq. (8)
            b = 2.57 * (1.0 + z_e) ** (-alpha)
            c = 1.19
            return A * ((sig / b) ** (-a) + 1.0) * np.exp(-c / (sig * sig))
        elif self.model == "Watson13":
            A, a, b, c = 0.282, 2.163, 1.406, 1.210
            return A * ((b / sig) ** a + 1.0) * np.exp(-c / (sig * sig))
        raise ValueError(self.model)

    def dn_dlog10M(self, logM, z):
        Dz = self._Dz(z)
        sig = np.exp(self._interp_lnsig(logM)) * Dz
        dls = np.abs(self._interp_dls(logM))
        f = self.f_sigma(sig, z)
        return math.log(10.0) * (RHO_M_0 / (10.0 ** logM)) * f * dls

    def n_gt_M(self, logM_min, z, logM_max=15.5, n_pts=400):
        if logM_min >= logM_max:
            return 0.0
        grid = np.linspace(logM_min, logM_max, n_pts)
        return float(TRAPEZOID(self.dn_dlog10M(grid, z), grid))

    def halo_mass_for_density(self, n_target, z):
        if self.n_gt_M(8.0, z) < n_target:
            return np.nan
        return float(brentq(lambda lm: math.log10(max(self.n_gt_M(lm, z), 1e-30)) - math.log10(n_target), 8.0, 15.0, xtol=1e-5))


def virial_properties(M_h, z):
    Ez2 = OMEGA_M * (1.0 + z) ** 3 + OMEGA_L
    om_z = OMEGA_M * (1.0 + z) ** 3 / Ez2
    x = om_z - 1.0
    Delta_c = 18.0 * math.pi ** 2 + 82.0 * x - 39.0 * x * x
    rho_crit_z = RHO_CRIT_0 * Ez2
    R_vir_pc = ((3.0 * M_h / (4.0 * math.pi * Delta_c * rho_crit_z)) ** (1.0 / 3.0)) * 1e6
    v_vir_cgs = math.sqrt(G_CGS * M_h * M_SUN / (R_vir_pc * PC_CM))
    v_vir_kms = v_vir_cgs / 1e5
    T_vir = 0.59 * M_P * v_vir_cgs ** 2 / (2.0 * 1.380649e-16)
    return R_vir_pc, v_vir_kms, T_vir


def halo_accretion_rate_msun_yr(M_h, z):
    """Fakhouri, Ma & Boylan-Kolchin (2010) mean halo growth rate [Msun/yr]."""
    return 46.1 * ((M_h / 1e12) ** 1.1) * (1.0 + 1.11 * z) * math.sqrt(OMEGA_M * (1.0 + z) ** 3 + OMEGA_L)


# =============================================================================
# 2. EXACT SERSIC + NFW COMPOSITE BINDING ENERGY & SLIM-DISK VERIFICATION
# =============================================================================

def sersic_binding_factor(n_sersic, n_r=600):
    """Prugniel-Simien deprojected Sersic potential factor kappa_S(n) (within <=0.58% of exact Abel inversion across n=2.3-8.8)."""
    b_n = float(gammaincinv(2.0 * n_sersic, 0.5))
    p_n = 1.0 - 0.6097 / n_sersic + 0.05563 / (n_sersic ** 2)
    u = np.linspace(-4.0, 3.0, n_r)
    x = 10.0 ** u
    lnx = np.log(x)
    rho = np.power(x, -p_n) * np.exp(-b_n * np.power(x, 1.0 / n_sersic))
    dM_dlnx = (x ** 3) * rho
    M_enc = np.zeros_like(x)
    M_enc[1:] = np.cumsum(0.5 * (dM_dlnx[:-1] + dM_dlnx[1:]) * np.diff(lnx))
    M_tot = M_enc[-1]
    m_frac = M_enc / M_tot
    dm_dlnx = dM_dlnx / M_tot
    ext_integrand = dm_dlnx / x
    ext_int = np.zeros_like(x)
    ext_int[:-1] = np.cumsum((0.5 * (ext_integrand[:-1] + ext_integrand[1:]) * np.diff(lnx))[::-1])[::-1]
    phi_abs = m_frac / x + ext_int
    return float(TRAPEZOID(dm_dlnx * phi_abs, lnx))


def sersic_3d_ko15_mass_weighted(n_sersic, M_gas_msun, re_pc, R_vir_pc, n_r=1400):
    """
    Mass-weighted <P_SN,KO15(n_H(r))>_M [km/s] across the deprojected Prugniel-Simien 3D Sersic
    gas profile, returning:
      - P_mw_core: mass-weighted within the 3D half-mass core r <= 1.35 r_e (clamped >= 0.1 cm^-3)
      - P_mw_rvir: mass-weighted truncated at R_vir (clamped to KO15 lower simulated floor 0.1 cm^-3)
      - f_gt100:   fraction of total Sersic gas mass at n_H(r) > 100 cm^-3
    """
    b_n = float(gammaincinv(2.0 * n_sersic, 0.5))
    p_n = 1.0 - 0.6097 / n_sersic + 0.05563 / (n_sersic ** 2)
    u = np.linspace(-5.0, 3.5, n_r)
    x = 10.0 ** u
    lnx = np.log(x)
    rho_shape = np.power(x, -p_n) * np.exp(-b_n * np.power(x, 1.0 / n_sersic))
    dM_dlnx = (x ** 3) * rho_shape
    I_tot = float(TRAPEZOID(dM_dlnx, lnx))
    rho_cgs = (M_gas_msun * M_SUN) / (4.0 * math.pi * (re_pc * PC_CM) ** 3 * I_tot) * rho_shape
    nH_r = rho_cgs / (1.4 * M_P)
    w_tot = dM_dlnx / I_tot
    f_gt100 = float(TRAPEZOID(w_tot * (nH_r > KO15_N_MAX_CM3), lnx))
    P_r = P_SN_KO15_NORM_KMS * np.power(np.maximum(nH_r, KO15_N_MIN_CM3), P_SN_KO15_ALPHA)

    m_core = x <= 1.35
    w_core = dM_dlnx[m_core] / float(TRAPEZOID(dM_dlnx[m_core], lnx[m_core]))
    P_mw_core = float(TRAPEZOID(w_core * P_r[m_core], lnx[m_core]))

    m_rvir = x <= max(R_vir_pc / re_pc, 1.35)
    w_rvir = dM_dlnx[m_rvir] / float(TRAPEZOID(dM_dlnx[m_rvir], lnx[m_rvir]))
    P_mw_rvir = float(TRAPEZOID(w_rvir * P_r[m_rvir], lnx[m_rvir]))
    return P_mw_core, P_mw_rvir, f_gt100


def nfw_concentration_highz(M_h, z):
    c_val = 10.0 ** (0.520 + (0.905 - 0.520) * math.exp(-0.617 * (z ** 1.21))) * (M_h / 1e12) ** (-0.10)
    return max(3.5, min(c_val, 15.0))


def nfw_binding_energy_erg(M_h, M_gas, z, n_x=500, potential_mode="trunc_inf"):
    """
    Exact NFW halo gas binding energy using an NFW profile truncated at R_vir:
      - potential_mode='trunc_inf' (baseline, escape to infinity):
          |Phi_trunc(x)| = (G M_h / R_vir) * [1 + (ln(1+cx)/x - ln(1+c)) / f(c)]
          |Phi_trunc(0)| = (G M_h / R_vir) * c^2 / ((1+c) f(c))
      - potential_mode='esc_Rvir' (sensitivity, escape to R_vir):
          Delta Phi_Rvir(x) = (G M_h / R_vir) * (ln(1+cx)/x - ln(1+c)) / f(c)
          Delta Phi_Rvir(0) = (G M_h / R_vir) * (c - ln(1+c)) / f(c)
    Uses exact analytical dm/dx = c^2 x / ((1+cx)^2 f(c)).
    """
    R_vir_pc, _, _ = virial_properties(M_h, z)
    c = nfw_concentration_highz(M_h, z)
    fc = math.log(1.0 + c) - c / (1.0 + c)
    x = np.linspace(1e-5, 1.0, n_x)
    dm_dx = (c * c * x) / (((1.0 + c * x) ** 2) * fc)
    phi_rvir = (np.log(1.0 + c * x) / x - math.log(1.0 + c)) / fc
    if potential_mode == "trunc_inf":
        phi_x = 1.0 + phi_rvir
        phi_0 = (c * c) / ((1.0 + c) * fc)
    elif potential_mode == "esc_Rvir":
        phi_x = phi_rvir
        phi_0 = (c - math.log(1.0 + c)) / fc
    else:
        raise ValueError(potential_mode)
    g_nfw = float(TRAPEZOID(dm_dx * phi_x, x))
    return g_nfw * G_CGS * (M_h * M_SUN) * (M_gas * M_SUN) / (R_vir_pc * PC_CM), g_nfw, phi_0, c


_KAPPA_S_N4_FID = sersic_binding_factor(4.0, n_r=600)


def slim_disk_eps_r(mdot_norm):
    """Logarithmic photon-trapping slim-disk scaling normalized to eps_0 = 0.10 at mdot <= 1 (agrees within 2-5% in t_ef with Madau, Haardt & Dotti 2014 Eqs. 3-6)."""
    eps_0 = 0.10
    if mdot_norm <= 1.0:
        return eps_0, mdot_norm
    lam_bol = 1.0 + math.log(mdot_norm)
    eps_r = eps_0 * lam_bol / mdot_norm
    return eps_r, lam_bol


def bh_efolding_rate_gyr(mdot_eff):
    """Exact mass growth rate d(ln M_BH)/dt [Gyr^-1] for effective slim-disk accretion mdot_eff = f_duty * mdot."""
    eps_r, _ = slim_disk_eps_r(max(mdot_eff, 1e-5))
    return ((1.0 - eps_r) / 0.10) * mdot_eff / T_EDD_GYR


def min_mdot_required(M_seed, M_bh_req, dt_grow_gyr):
    if M_bh_req <= M_seed:
        return 0.0
    dt = max(dt_grow_gyr, 0.01)
    target_rate = math.log(M_bh_req / M_seed) / dt
    return float(brentq(lambda md: bh_efolding_rate_gyr(md) - target_rate, 1e-5, 300.0, xtol=1e-7))


def verify_slim_disk_ode():
    """Verify exact closed-form slim-disk BH growth against DOP853 ODE integration."""
    checks = {}
    for label, md in [("Eddington_0p8", 0.8), ("Eddington_1p0", 1.0), ("Slim_2p5", 2.5), ("Slim_5p0", 5.0)]:
        eps_r, lam_b = slim_disk_eps_r(md)
        rate = bh_efolding_rate_gyr(md)
        dt = 0.40  # Gyr
        sol = solve_ivp(lambda t, y: [rate * y[0]], (0.0, dt), [1e3], method="DOP853", rtol=1e-12, atol=1e-14)
        m_exact = 1e3 * math.exp(rate * dt)
        rel_err = abs(float(sol.y[0, -1]) - m_exact) / m_exact
        checks[label] = {
            "mdot_eff": md, "eps_r": eps_r, "lam_bol": lam_b,
            "efolding_time_Myr": 1e3 / rate, "M_final_0p4Gyr": m_exact,
            "rel_err_vs_DOP853": rel_err,
        }
    return checks


# =============================================================================
# 3. BENCHMARKS, INDIVIDUAL-GALAXY AUDIT & COSMOLOGICAL CLOSURE
# =============================================================================

def run_benchmarks(hmf_st, hmf_tk, hmf_wa):
    out = {}
    # Exact Boylan-Kolchin (2023, 2208.01611): both prose-rounded (11.0, 10.5) and Labbe+23 masses (10.89, 10.42)
    for z_bk, lms, label in [
        (7.48, 10.89, "BK23_L22_z7p48_M10p89"),
        (9.10, 10.42, "BK23_L22_z9p10_M10p42"),
        (7.50, 11.00, "BK23_nom_z7p50_M11p00"),
        (9.10, 10.50, "BK23_nom_z9p10_M10p50"),
    ]:
        lmh_1 = lms - math.log10(F_B)
        lmh_032 = lms - math.log10(0.32 * F_B)
        lmh_010 = lms - math.log10(0.10 * F_B)
        out[label] = {
            "z": z_bk, "log_mstar": lms,
            "log_n_eps1_ST99": math.log10(max(hmf_st.n_gt_M(lmh_1, z_bk), 1e-30)),
            "log_n_eps0p32_ST99": math.log10(max(hmf_st.n_gt_M(lmh_032, z_bk), 1e-30)),
            "log_n_eps0p10_ST99": math.log10(max(hmf_st.n_gt_M(lmh_010, z_bk), 1e-30)),
        }
    V_uds_45 = survey_volume_mpc3(160.0, 4.0, 5.0)
    V_rubies_7 = survey_volume_mpc3(300.0, 7.0, 8.0)
    n_rqg_obs = 10.0 ** (-5.80)
    lmh_st = hmf_st.halo_mass_for_density(n_rqg_obs, 7.29)
    lmh_tk = hmf_tk.halo_mass_for_density(n_rqg_obs, 7.29)
    lmh_wa = hmf_wa.halo_mass_for_density(n_rqg_obs, 7.29)
    lmh_zq_st = hmf_st.halo_mass_for_density(n_rqg_obs, 8.30)
    out["RQGz7_abundance_match"] = {
        "V_rubies_z7p0_8p0_Mpc3": V_rubies_7, "V_primer_uds_z4_5_Mpc3": V_uds_45,
        "log_n_obs": -5.80, "log_n_flares": -7.92, "gap_dex": 2.12,
        "log_Mh_zobs_ST99": lmh_st, "log_Mh_zobs_Tinker08": lmh_tk, "log_Mh_zobs_Watson13": lmh_wa,
        "log_Mh_zq8p3_AM_ST99": lmh_zq_st,
        "eps_star_min_zobs_ST99": (10.0 ** 10.23) / (F_B * 10.0 ** lmh_st),
        "eps_star_min_zq8p3_AM_ST99": (10.0 ** 10.23) / (F_B * 10.0 ** lmh_zq_st),
    }
    out["slim_disk_ode_verification"] = verify_slim_disk_ode()
    print("=== 1. COSMOLOGICAL & ANALYTICAL BENCHMARKS (PLANCK 2018, FULL EH98) ===")
    for k in ["BK23_L22_z7p48_M10p89", "BK23_L22_z9p10_M10p42", "BK23_nom_z7p50_M11p00", "BK23_nom_z9p10_M10p50"]:
        b = out[k]
        print(f"  {k:22s}: log n(eps=1)={b['log_n_eps1_ST99']:5.2f}, eps=0.32: {b['log_n_eps0p32_ST99']:5.2f}, eps=0.10: {b['log_n_eps0p10_ST99']:6.2f}")
    rq = out["RQGz7_abundance_match"]
    print(f"  RQG-z7 (z=7.29, z_q=8.3, logn=-5.80): logMh(z_obs)={rq['log_Mh_zobs_ST99']:.2f} (Tk:{rq['log_Mh_zobs_Tinker08']:.2f}, Wa:{rq['log_Mh_zobs_Watson13']:.2f}); AM@z_q=8.3: logMh={rq['log_Mh_zq8p3_AM_ST99']:.2f} (eps*={rq['eps_star_min_zq8p3_AM_ST99']:.3f})")
    return out


def audit_individual_galaxies(hmf_st, n_r_sersic=600, f_gas_core=0.30, eps_fb_ej=0.05, eps_fb_prev=0.05,
                              z_seed=25.0, logMh_onset=11.15, alpha_mah=0.79, potential_mode="trunc_inf",
                              r3d_factor=1.0, mstar_scale=1.0, sn_yield_scale=1.0, verbose=True):
    """
    Full 4-constraint physical audit strictly on the N=12 spectroscopically confirmed QGs
    with directly measured (r_e, n) morphology (excluding the 3 Zhang+2025 objects that lack
    published size/Sersic measurements so zero imputed sizes enter Propositions 1-2).
    Uses exact truncated-at-R_vir NFW potential ('trunc_inf' baseline; 'esc_Rvir' sensitivity)
    and Kim & Ostriker (2015, Eq. 34) density-dependent SN terminal momentum (cross-checked
    against Martizzi+2015 Eq. 18 inhomogeneous fit).
    """
    rows = []
    with open(QG_CSV) as f:
        for r in csv.DictReader(f):
            if int(r["morph_measured"]) != 1:
                continue
            rows.append({
                "id": r["id"], "z_spec": float(r["z_spec"]),
                "log_mstar": float(r["log_mstar"]), "re_pc": float(r["re_pc"]),
                "n_sersic": float(r["n_sersic"]),
                "sigma_star": float(r["sigma_star_kms"]) if r["sigma_star_kms"] != "" else np.nan,
                "z_form": float(r["z_form"]), "z_quench": float(r["z_quench"]),
                "dt_q_gyr": float(r["dt_q_gyr_est"]),
                "log_mbh_obs": float(r["log_mbh_obs"]) if r["log_mbh_obs"] != "" else np.nan,
                "area_arcmin2": float(r["survey_area_arcmin2"]),
            })

    t_seed = cosmic_time_gyr(z_seed)
    out = []
    if verbose:
        print(f"\n=== 2. INDIVIDUAL-GALAXY 4-CONSTRAINT PHYSICAL AUDIT (N={len(rows)} MEASURED-MORPHOLOGY SPEC-Z QGs, NFW={potential_mode}) ===")
        print(f"{'Galaxy':21s} {'z':4s} {'zq':4s} {'logM*':5s} {'re':4s} {'n':4s} {'n_H':6s} {'vesc':5s} {'epsSN':5s} {'ET98/Ec':7s} {'Eth/Ec':6s} {'pKO/pe':6s} {'pM15/pe':7s} {'logMBH':6s} {'md_ons':6s} {'R_ch':5s} {'lam_p':6s}")

    for g in rows:
        z = g["z_spec"]
        zq = g["z_quench"]
        zf = g["z_form"]
        M_star = mstar_scale * (10.0 ** g["log_mstar"])
        re = g["re_pc"]
        n_s = g["n_sersic"]

        t_obs = cosmic_time_gyr(z)
        t_q = cosmic_time_gyr(zq)
        t_form = cosmic_time_gyr(zf)
        dt_quiet = max(t_obs - t_q, 0.01)

        if g["id"] == "RUBIES-UDS-QG-z7":
            n_eff = 10.0 ** (-5.80)
        elif g["log_mstar"] >= 10.95:
            n_eff = 2.0e-6
        else:
            n_eff = 1.26e-5

        logMh_zobs = hmf_st.halo_mass_for_density(n_eff, z)
        logMh_zq_am = hmf_st.halo_mass_for_density(n_eff, zq)
        eps_star_zq_raw = M_star / (F_B * 10.0 ** logMh_zq_am)

        logMh_phys_floor = math.log10(M_star / (0.65 * F_B))
        logMh_zq = max(logMh_zq_am, logMh_phys_floor)
        Mh_zq = 10.0 ** logMh_zq
        R_vir_pc, v_vir_kms, T_vir = virial_properties(Mh_zq, zq)

        kappa_S = sersic_binding_factor(n_s, n_r=n_r_sersic)
        M_gas_core = f_gas_core * M_star
        E_bind_star_core = (1.0 + 0.5 * f_gas_core) * kappa_S * G_CGS * (M_star * M_SUN) * (M_gas_core * M_SUN) / (re * PC_CM)
        M_gas_halo = max(F_B * Mh_zq - M_star, M_gas_core)
        E_bind_halo, g_nfw, phi0_nfw, c_nfw = nfw_binding_energy_erg(Mh_zq, M_gas_halo, zq, potential_mode=potential_mode)
        E_bind_nfw_core = phi0_nfw * G_CGS * (Mh_zq * M_SUN) * (M_gas_core * M_SUN) / (R_vir_pc * PC_CM)
        E_bind_core = E_bind_star_core + E_bind_nfw_core

        v_esc_core_kms = math.sqrt(2.0 * E_bind_core / (M_gas_core * M_SUN)) / 1e5
        vol_core_cm3 = (4.0 / 3.0) * math.pi * (r3d_factor * re * PC_CM) ** 3
        n_H_core = (0.5 * M_gas_core * M_SUN / (1.4 * M_P)) / vol_core_cm3

        eps_t98_tot, eps_t98_kin, eps_t98_th = sn_energy_frac_t98(n_H_core, z_solar=1.0)
        in_t98_range = bool(1.4 * n_H_core <= T98_N0_MAX_CM3)
        v_rms_t98_kms = sn_vrms_t98_kms(n_H_core, z_solar=1.0)
        E_sn_tot = sn_yield_scale * ETA_SN_ERG_MSUN * M_star
        E_sn_opt = 0.10 * E_sn_tot
        E_sn_t98_tot = eps_t98_tot * E_sn_tot
        E_sn_t98_th = eps_t98_th * E_sn_tot
        eps_sn_req_uncooled = E_bind_core / E_sn_tot
        ratio_Esn_opt = E_sn_opt / E_bind_core
        ratio_Esn_t98_tot = E_sn_t98_tot / E_bind_core
        ratio_Esn_t98_th = E_sn_t98_th / E_bind_core

        P_sn_ko15_kms = sn_yield_scale * sn_momentum_ko15_kms(n_H_core)
        v_sf_ko15_kms = sn_shell_vel_ko15_kms(n_H_core)
        P_sn_m15_kms = sn_yield_scale * sn_momentum_m15_inhom_kms(n_H_core, z_solar=1.0)
        P_sn_ko15_3dcore_raw, P_sn_ko15_3drvir_raw, f_mass_gt100 = sersic_3d_ko15_mass_weighted(n_s, M_gas_core, re, R_vir_pc)
        P_sn_ko15_3dcore_kms = sn_yield_scale * P_sn_ko15_3dcore_raw
        P_sn_ko15_3drvir_kms = sn_yield_scale * P_sn_ko15_3drvir_raw
        in_ko15_range = bool(KO15_N_MIN_CM3 <= n_H_core <= KO15_N_MAX_CM3)
        ratio_p_sn_ko15 = P_sn_ko15_kms / (f_gas_core * v_esc_core_kms)
        ratio_p_sn_m15 = P_sn_m15_kms / (f_gas_core * v_esc_core_kms)
        ratio_p_sn_ko15_3dcore = P_sn_ko15_3dcore_kms / (f_gas_core * v_esc_core_kms)
        ratio_p_sn_ko15_3drvir = P_sn_ko15_3drvir_kms / (f_gas_core * v_esc_core_kms)

        # Local core gravitational restoring force from enclosed stars + enclosed NFW dark matter at r_e
        # (avoids dividing halo-scale R_vir NFW potential energy by r_e), plus 35 Myr pre-cooling porosity (KO15 Eqs. 7-8)
        sig_star_msun_pc2 = 0.5 * M_star / (math.pi * re * re)
        fc_nfw = math.log(1.0 + c_nfw) - c_nfw / (1.0 + c_nfw)
        x_e = min(re / R_vir_pc, 1.0)
        M_dm_lt_re = Mh_zq * (math.log(1.0 + c_nfw * x_e) - (c_nfw * x_e) / (1.0 + c_nfw * x_e)) / fc_nfw
        F_grav_star_core = E_bind_star_core / (re * PC_CM)
        F_grav_dm_core = G_CGS * (M_dm_lt_re * M_SUN) * (M_gas_core * M_SUN) / ((re * PC_CM) ** 2)
        F_grav_local_core = F_grav_star_core + F_grav_dm_core
        v_esc_loc_kms = math.sqrt(2.0 * F_grav_local_core * (re * PC_CM) / (M_gas_core * M_SUN)) / 1e5
        t_grav_core_myr = (2.0 * re * PC_CM / (v_esc_loc_kms * 1e5)) / (1e6 * YR_S)
        dt_sf_myr = max((t_q - t_form) * 1e3, 35.0)
        p_sn_tot_cgs = (P_sn_ko15_kms * 1e5) * (M_star * M_SUN)
        pdot_over_fgrav_35 = (p_sn_tot_cgs / (35.0e6 * YR_S)) / F_grav_local_core
        pdot_over_fgrav_sf = (p_sn_tot_cgs / (dt_sf_myr * 1e6 * YR_S)) / F_grav_local_core
        t_sf_ko15_yr = 4.4e4 * (max(n_H_core, 1e-6) ** (-0.55))
        r_sf_ko15_pc = 22.6 * (max(n_H_core, 1e-6) ** (-0.42))
        q_sf_porosity_35 = (0.5 * sn_yield_scale * M_star / 100.0) * ((r_sf_ko15_pc / (r3d_factor * re)) ** 3) * (t_sf_ko15_yr / 3.5e7)

        E_per_msun_bh = eps_fb_ej * (0.10 / 0.90) * M_SUN * C_CGS ** 2
        M_bh_req_core_E = E_bind_core / E_per_msun_bh
        M_bh_req_core_P = (E_bind_core / (g["dt_q_gyr"] * GYR_S)) / (eps_fb_ej * L_EDD_PER_MSUN)
        M_bh_req_core = max(M_bh_req_core_E, M_bh_req_core_P)
        M_bh_req_halo = E_bind_halo / E_per_msun_bh

        mdot_b_in = F_B * halo_accretion_rate_msun_yr(Mh_zq, zq)
        L_stream = 0.5 * (mdot_b_in * M_SUN / YR_S) * ((v_vir_kms * 1e5) ** 2)
        M_bh_ref = (10.0 ** g["log_mbh_obs"]) if not np.isnan(g["log_mbh_obs"]) else M_bh_req_core
        lam_maint = L_stream / (eps_fb_prev * L_EDD_PER_MSUN * M_bh_ref)

        dt_unint = max(t_q - t_seed, 0.02)
        z_onset = zq + math.log(10.0) * max(logMh_zq - logMh_onset, 0.0) / alpha_mah
        t_onset = cosmic_time_gyr(min(z_onset, z_seed))
        dt_onset = max(t_q - t_onset, 0.03)

        mdot_z25_1e3 = min_mdot_required(1e3, M_bh_req_core, dt_unint)
        mdot_z25_1e5 = min_mdot_required(1e5, M_bh_req_core, dt_unint)
        mdot_ons_1e3 = min_mdot_required(1e3, M_bh_req_core, dt_onset)
        mdot_ons_1e5 = min_mdot_required(1e5, M_bh_req_core, dt_onset)

        rec = {
            "id": g["id"], "z_spec": z, "z_form": zf, "z_quench": zq, "log_mstar": g["log_mstar"],
            "re_pc": re, "n_sersic": n_s,
            "t_obs_gyr": t_obs, "t_form_gyr": t_form, "t_q_gyr": t_q, "dt_quiet_gyr": dt_quiet,
            "log_Mh_zobs": logMh_zobs, "log_Mh_zq_AM": logMh_zq_am, "log_Mh_zq_phys": logMh_zq,
            "eps_star_zq_AM": eps_star_zq_raw,
            "R_vir_kpc_zq": R_vir_pc / 1e3, "v_vir_kms_zq": v_vir_kms,
            "kappa_S": kappa_S, "g_nfw": g_nfw, "phi0_nfw": phi0_nfw, "c_nfw": c_nfw,
            "v_esc_core_kms": v_esc_core_kms, "n_H_core_cm3": n_H_core,
            "in_KO15_density_range": in_ko15_range,
            "in_T98_density_range": in_t98_range,
            "E_bind_core_erg": E_bind_core, "E_bind_halo_erg": E_bind_halo,
            "R_ch_Ecore_over_Ehalo": E_bind_core / E_bind_halo,
            "eps_SN_req_uncooled": eps_sn_req_uncooled,
            "E_SN_10pct_over_Ecore": ratio_Esn_opt,
            "E_SN_T98_tot_over_Ecore": ratio_Esn_t98_tot,
            "E_SN_T98_th_over_Ecore": ratio_Esn_t98_th,
            "v_rms_T98_kms": v_rms_t98_kms,
            "P_SN_KO15_kms": P_sn_ko15_kms, "v_sf_KO15_kms": v_sf_ko15_kms,
            "p_SN_over_p_esc_KO15": ratio_p_sn_ko15,
            "P_SN_KO15_3Dcore_kms": P_sn_ko15_3dcore_kms,
            "p_SN_over_p_esc_KO15_3Dcore": ratio_p_sn_ko15_3dcore,
            "P_SN_KO15_3Drvir_kms": P_sn_ko15_3drvir_kms,
            "p_SN_over_p_esc_KO15_3Drvir": ratio_p_sn_ko15_3drvir,
            "f_mass_nH_gt_100": f_mass_gt100,
            "P_SN_M15_inhom_kms": P_sn_m15_kms,
            "p_SN_over_p_esc_M15_inhom": ratio_p_sn_m15,
            "log_Sigma_star_Msun_pc2": math.log10(sig_star_msun_pc2),
            "v_esc_local_core_kms": v_esc_loc_kms,
            "t_grav_core_Myr": t_grav_core_myr,
            "pdot_SN_over_Fgrav_35Myr": pdot_over_fgrav_35,
            "pdot_SN_over_Fgrav_dtSF": pdot_over_fgrav_sf,
            "Q_sf_porosity_35Myr": q_sf_porosity_35,
            "log_MBH_req_core": math.log10(M_bh_req_core),
            "log_MBH_req_halo": math.log10(M_bh_req_halo),
            "MBH_req_core_over_Mstar": M_bh_req_core / M_star,
            "mdot_b_in_Msun_yr": mdot_b_in, "L_stream_erg_s": L_stream,
            "lambda_maint_prev": lam_maint,
            "dt_unint_gyr": dt_unint, "dt_onset_gyr": dt_onset,
            "mdot_z25_seed1e3": mdot_z25_1e3, "mdot_z25_seed1e5": mdot_z25_1e5,
            "mdot_ons_seed1e3": mdot_ons_1e3, "mdot_ons_seed1e5": mdot_ons_1e5,
        }
        out.append(rec)
        if verbose:
            print(f"{g['id']:21s} {z:4.2f} {zq:4.1f} {g['log_mstar']:5.2f} {re:4.0f} {n_s:4.1f} {n_H_core:6.1f} {v_esc_core_kms:5.0f} {eps_sn_req_uncooled:5.3f} {ratio_Esn_t98_tot:7.3f} {ratio_Esn_t98_th:6.4f} {ratio_p_sn_ko15:6.2f} {ratio_p_sn_m15:7.2f} {rec['log_MBH_req_core']:6.2f} {mdot_ons_1e3:6.2f} {rec['R_ch_Ecore_over_Ehalo']:5.2f} {lam_maint:6.3f}")
    return out


def predict_quenched_density(hmf, z, logMstar_min, eps_star_ffb, logMc_hi, eps_fb, mdot_eff, M_seed,
                             eps0=0.14, z_ffb=5.5, logMc_lo=11.70, f_q_duty=0.22,
                             sig_mstar=0.20, sig_mbh=0.45, z_seed=25.0, dt_q_pre=0.08,
                             alpha_mah=0.79, f_gas_c=0.30, logMstar_max=13.5, n_m=240, n_zp=80,
                             fb_mode="radiative_slim"):
    """
    Self-consistent Coupled Cosmological Quenched Population Synthesis across z = 2..8:
      1. Behroozi+2019 double-power-law SMHM at z <= 4.5 (eps0=0.14, M_peak=10^12.15,
         gamma_lo=0.95, gamma_hi=0.65) transitioning above z_ffb=5.5 to high-z FFB efficiency
         eps_star_ffb (Dekel+2023/2025), convolved with sig_mstar=0.20 dex scatter.
      2. Continuous progenitor MAH trace with exact linear root interpolation for crossing z_on
         against Bower+2017 onset threshold transitioning from logMc_lo=11.70 to logMc_hi.
      3. Strictly energy-conserving logarithmic photon-trapping slim-disk BH growth & core-clearing
         feedback (plus exact Madau+2014 Eqs. 3-6 spin-dependent sensitivity variants):
         - Prugniel-Simien (1 + f_gas/2) * kappa_S(n=4) = 0.7759 stellar core factor
           + exact truncated-at-R_vir NFW central potential factor c^2 / ((1+c) f(c)).
         - fb_mode='radiative_slim' (baseline): growth uses 1 - eps_r(mdot) AND radiative feedback
           uses the EXACT SAME eps_r(mdot)/(1 - eps_r(mdot)) (zero double-counting of trapped photons!).
         - fb_mode='kinetic_wind' (sensitivity): growth uses thin-disk (1-0.10)/0.10 while kinetic
           wind feedback scales with mdot * L_Edd and eps_fb * (0.10/0.90) c^2.
    """
    t_obs = cosmic_time_gyr(z)
    t_seed = cosmic_time_gyr(z_seed)
    t_q = max(t_obs - dt_q_pre, t_seed + 0.03)
    zq = z_from_cosmic_time(t_q)

    lm_grid = np.linspace(10.0, 14.5, n_m)
    Mh = 10.0 ** lm_grid
    dn = hmf.dn_dlog10M(lm_grid, z)

    s_ffb = 1.0 / (1.0 + math.exp(-(zq - z_ffb) / 0.8))
    eps_peak = eps0 + (eps_star_ffb - eps0) * s_ffb
    M_pk = 10.0 ** (12.15 - 0.40 * s_ffb)
    gh = 0.65 * (1.0 - 0.65 * s_ffb)
    eps_eff = 2.0 * eps_peak / ((Mh / M_pk) ** (-0.95) + (Mh / M_pk) ** (+gh))
    logMs_mean = np.log10(eps_eff * F_B * Mh)
    p_mass = ndtr((logMstar_max - logMs_mean) / sig_mstar) - ndtr((logMstar_min - logMs_mean) / sig_mstar)

    logMh_zq = lm_grid - alpha_mah * (zq - z) / math.log(10.0)
    def logMc_of_z(zv):
        sz = 1.0 / (1.0 + np.exp(-(zv - z_ffb) / 0.8))
        return logMc_lo + (logMc_hi - logMc_lo) * sz

    logMc_zq = float(logMc_of_z(zq))
    zp_arr = np.linspace(zq, z_seed, n_zp)
    logMc_zp = logMc_of_z(zp_arr)
    diff = (logMh_zq[:, None] - alpha_mah * (zp_arr[None, :] - zq) / math.log(10.0)) - logMc_zp[None, :]
    above = diff >= 0.0
    has_on = np.any(above, axis=1)
    idx_on = np.where(has_on, (len(zp_arr) - 1) - np.argmax(above[:, ::-1], axis=1), 0)
    z_on = np.full_like(logMh_zq, zq)
    m_all_above = has_on & (idx_on == len(zp_arr) - 1)
    m_interp = has_on & (idx_on < len(zp_arr) - 1)
    z_on[m_all_above] = z_seed
    if np.any(m_interp):
        rows_i = np.where(m_interp)[0]
        j0 = idx_on[m_interp]
        d0 = diff[rows_i, j0]
        d1 = diff[rows_i, j0 + 1]
        frac = np.clip(d0 / np.maximum(d0 - d1, 1e-15), 0.0, 1.0)
        z_on[m_interp] = zp_arr[j0] + frac * (zp_arr[j0 + 1] - zp_arr[j0])
    t_on = cosmic_time_gyr(z_on)
    dt_grow = np.where(has_on, np.maximum(t_q - t_on, 0.0), 0.0)

    if fb_mode == "radiative_slim":
        rate_bh = bh_efolding_rate_gyr(mdot_eff)
        eps_r_md, lam_bol = slim_disk_eps_r(max(mdot_eff, 0.3))
        E_per = eps_fb * (eps_r_md / (1.0 - eps_r_md)) * M_SUN * C_CGS ** 2
        pow_fac = max(lam_bol, 0.3)
    elif fb_mode == "kinetic_wind":
        # 10% total accretion efficiency split into kinetic winds + radiation; rest accretes (1 - 0.10)
        rate_bh = ((1.0 - 0.10) / 0.10) * max(mdot_eff, 1e-5) / T_EDD_GYR
        E_per = eps_fb * (0.10 / 0.90) * M_SUN * C_CGS ** 2
        pow_fac = max(mdot_eff, 0.3)
    elif fb_mode in ("madau14_a0p0", "madau14_a0p7"):
        # Smooth Madau, Haardt & Dotti (2014, arXiv:1402.6995, Eqs. 3-6) spin-dependent slim-disk fit across all mdot
        a_spin = 0.0 if fb_mode == "madau14_a0p0" else 0.7
        A_s = (0.9663 - 0.9292 * a_spin) ** (-0.5639)
        B_s = (4.627 - 4.445 * a_spin) ** (-0.5524)
        C_s = (827.3 - 718.1 * a_spin) ** (-0.7060)
        md_pos = max(mdot_eff, 1e-5)
        r_mhd = 0.625 * md_pos  # mdot / mdot_E with mdot_E = 16 L_E / c^2
        lam_bol = A_s * (0.985 / (1.0 / r_mhd + B_s) + 0.015 / (1.0 / r_mhd + C_s))
        eps_r_md = lam_bol / (10.0 * md_pos)
        rate_bh = ((1.0 - eps_r_md) / 0.10) * md_pos / T_EDD_GYR
        E_per = eps_fb * (eps_r_md / (1.0 - eps_r_md)) * M_SUN * C_CGS ** 2
        pow_fac = max(lam_bol, 0.3)
    else:
        raise ValueError(fb_mode)

    logM_bh_grown = math.log10(M_seed) + (rate_bh * dt_grow) / math.log(10.0)
    Mstar_typ = 10.0 ** np.maximum(logMs_mean, logMstar_min)
    logM_bh_cap = np.log10(0.03 * Mstar_typ)
    logM_bh_att = -np.log10(10.0 ** (-logM_bh_grown) + 10.0 ** (-logM_bh_cap))

    # Self-consistent Prugniel-Simien (1 + f_gas/2)*kappa_S(n=4) + truncated-at-R_vir NFW central potential
    re_pc = 330.0 * np.power(Mstar_typ / (10.0 ** 10.5), 0.45) * (((1.0 + z) / 5.5) ** (-1.0))
    M_gas_core = f_gas_c * Mstar_typ
    E_core = (1.0 + 0.5 * f_gas_c) * _KAPPA_S_N4_FID * G_CGS * (Mstar_typ * M_SUN) * (M_gas_core * M_SUN) / (re_pc * PC_CM)
    Mh_zq_arr = np.maximum(10.0 ** logMh_zq, 1e9)
    R_vir_12, _, _ = virial_properties(1e12, zq)
    R_vir_arr = R_vir_12 * np.power(Mh_zq_arr / 1e12, 1.0 / 3.0)
    c_arr = np.clip(10.0 ** (0.520 + (0.905 - 0.520) * math.exp(-0.617 * (zq ** 1.21))) * np.power(Mh_zq_arr / 1e12, -0.10), 3.5, 15.0)
    fc_arr = np.log(1.0 + c_arr) - c_arr / (1.0 + c_arr)
    phi0_arr = (c_arr * c_arr) / ((1.0 + c_arr) * fc_arr)
    E_core = E_core + phi0_arr * G_CGS * (Mh_zq_arr * M_SUN) * (M_gas_core * M_SUN) / (R_vir_arr * PC_CM)

    M_bh_req = np.maximum(
        E_core / E_per,
        (E_core / (0.08 * GYR_S)) / (eps_fb * pow_fac * L_EDD_PER_MSUN)
    )
    p_onset = ndtr((logMh_zq - logMc_zq) / 0.25)
    p_bh = ndtr((logM_bh_att - np.log10(M_bh_req)) / sig_mbh)
    p_q = f_q_duty * p_onset * p_bh
    return float(TRAPEZOID(dn * p_mass * p_q, lm_grid)), float(TRAPEZOID(dn * p_mass, lm_grid))


# 7 non-overlapping JWST abundance bins (published central densities; RUBIES/JADES sig_o includes
# ~0.05-0.08 dex cosmic-variance/systematic floor in quadrature; PRIMER photometric bins use 0.30 dex):
#   - Yang+2025 (2510.12235 Abstract & Sec IV.2): n ~ 2e-6 (-5.70) for 9.5<logM*<10.6; n < 1e-6 (-6.00) at z>6 (~1e-6 at z~6) for logM*>10.6
#   - Weibel+2025 (2409.03829 Sec V.4 & Fig 6): log n = -5.80+0.50-0.80 for logM* > 10.0 at z = 7-8 (symmetrized 0.65; exact asymmetric audited below)
OBS_BINS = [
    ("RUBIES_z2p5",  2.50, 10.5, 13.5, math.log10(7.70e-5), 0.22, False),
    ("RUBIES_z3p5",  3.50, 10.5, 13.5, math.log10(2.74e-5), 0.20, False),
    ("RUBIES_z4p5",  4.50, 10.5, 13.5, math.log10(1.26e-5), 0.28, False),
    ("JADES_z4p5",   4.50, 10.0, 13.5, math.log10(1.28e-5), 0.28, False),
    ("PRIMER_z6_hi", 6.00, 10.6, 13.5, -6.00,               0.30, True),
    ("PRIMER_z6_lo", 6.00,  9.5, 10.6, math.log10(2.00e-6), 0.30, False),
    ("RQGz7_z7p3",   7.29, 10.0, 13.5, -5.80,               0.65, False),
]


def eval_chi2(hmf, eps_ffb, logMc_hi, eps_fb, md, ms, obs_bins=None, **kw):
    bins = OBS_BINS if obs_bins is None else obs_bins
    preds = {}
    chi2 = 0.0
    for pname, zv, lm1, lm2, log_obs, sig_o, is_ul in bins:
        nq, ntot = predict_quenched_density(hmf, zv, lm1, eps_ffb, logMc_hi, eps_fb, md, ms, logMstar_max=lm2, **kw)
        lnq = math.log10(max(nq, 1e-18))
        lnt = math.log10(max(ntot, 1e-18))
        preds[pname] = {"log_nQ": lnq, "log_ntot": lnt, "log_obs": log_obs}
        if is_ul:
            if lnq > log_obs:
                chi2 += ((lnq - log_obs) / sig_o) ** 2
        else:
            chi2 += ((lnq - log_obs) / sig_o) ** 2
    return chi2, preds


def eval_chi2_md_vec(hmf, eps_ffb, logMc_hi, eps_fb, md_arr, M_seed,
                     eps0=0.14, z_ffb=5.5, logMc_lo=11.70, f_q_duty=0.22,
                     sig_mstar=0.20, sig_mbh=0.45, z_seed=25.0, dt_q_pre=0.08,
                     alpha_mah=0.79, f_gas_c=0.30, n_m=160, n_zp=60,
                     fb_mode="radiative_slim", obs_bins=None):
    """Exact vectorized evaluation of chi2 and OBS_BINS across an array of mdot_eff (agrees to ~1e-14 with eval_chi2)."""
    md_arr = np.asarray(md_arr, dtype=float)
    n_md = len(md_arr)
    rate_bh = np.zeros(n_md)
    E_per = np.zeros(n_md)
    pow_fac = np.zeros(n_md)
    for k, md in enumerate(md_arr):
        if fb_mode == "radiative_slim":
            rate_bh[k] = bh_efolding_rate_gyr(md)
            eps_r_md, lam_bol = slim_disk_eps_r(max(md, 0.3))
            E_per[k] = eps_fb * (eps_r_md / (1.0 - eps_r_md)) * M_SUN * C_CGS ** 2
            pow_fac[k] = max(lam_bol, 0.3)
        elif fb_mode == "kinetic_wind":
            rate_bh[k] = ((1.0 - 0.10) / 0.10) * max(md, 1e-5) / T_EDD_GYR
            E_per[k] = eps_fb * (0.10 / 0.90) * M_SUN * C_CGS ** 2
            pow_fac[k] = max(md, 0.3)
        elif fb_mode in ("madau14_a0p0", "madau14_a0p7"):
            a_spin = 0.0 if fb_mode == "madau14_a0p0" else 0.7
            A_s = (0.9663 - 0.9292 * a_spin) ** (-0.5639)
            B_s = (4.627 - 4.445 * a_spin) ** (-0.5524)
            C_s = (827.3 - 718.1 * a_spin) ** (-0.7060)
            md_pos = max(md, 1e-5)
            r_mhd = 0.625 * md_pos
            lam_bol = A_s * (0.985 / (1.0 / r_mhd + B_s) + 0.015 / (1.0 / r_mhd + C_s))
            eps_r_md = lam_bol / (10.0 * md_pos)
            rate_bh[k] = ((1.0 - eps_r_md) / 0.10) * md_pos / T_EDD_GYR
            E_per[k] = eps_fb * (eps_r_md / (1.0 - eps_r_md)) * M_SUN * C_CGS ** 2
            pow_fac[k] = max(lam_bol, 0.3)
        else:
            raise ValueError(fb_mode)

    t_seed = cosmic_time_gyr(z_seed)
    lm_grid = np.linspace(10.0, 14.5, n_m)
    Mh = 10.0 ** lm_grid
    chi2 = np.zeros(n_md)
    out_bins = {}

    bins = OBS_BINS if obs_bins is None else obs_bins
    for pname, z, lm1, lm2, log_obs, sig_o, is_ul in bins:
        t_obs = cosmic_time_gyr(z)
        t_q = max(t_obs - dt_q_pre, t_seed + 0.03)
        zq = z_from_cosmic_time(t_q)
        dn = hmf.dn_dlog10M(lm_grid, z)

        s_ffb = 1.0 / (1.0 + math.exp(-(zq - z_ffb) / 0.8))
        eps_peak = eps0 + (eps_ffb - eps0) * s_ffb
        M_pk = 10.0 ** (12.15 - 0.40 * s_ffb)
        gh = 0.65 * (1.0 - 0.65 * s_ffb)
        eps_eff = 2.0 * eps_peak / ((Mh / M_pk) ** (-0.95) + (Mh / M_pk) ** (+gh))
        logMs_mean = np.log10(eps_eff * F_B * Mh)
        p_mass = ndtr((lm2 - logMs_mean) / sig_mstar) - ndtr((lm1 - logMs_mean) / sig_mstar)

        logMh_zq = lm_grid - alpha_mah * (zq - z) / math.log(10.0)
        sz_q = 1.0 / (1.0 + math.exp(-(zq - z_ffb) / 0.8))
        logMc_zq = logMc_lo + (logMc_hi - logMc_lo) * sz_q

        zp_arr = np.linspace(zq, z_seed, n_zp)
        logMc_zp = logMc_lo + (logMc_hi - logMc_lo) / (1.0 + np.exp(-(zp_arr - z_ffb) / 0.8))
        diff = (logMh_zq[:, None] - alpha_mah * (zp_arr[None, :] - zq) / math.log(10.0)) - logMc_zp[None, :]
        above = diff >= 0.0
        has_on = np.any(above, axis=1)
        idx_on = np.where(has_on, (len(zp_arr) - 1) - np.argmax(above[:, ::-1], axis=1), 0)
        z_on = np.full_like(logMh_zq, zq)
        m_all = has_on & (idx_on == len(zp_arr) - 1)
        m_int = has_on & (idx_on < len(zp_arr) - 1)
        z_on[m_all] = z_seed
        if np.any(m_int):
            ri = np.where(m_int)[0]
            j0 = idx_on[m_int]
            d0 = diff[ri, j0]; d1 = diff[ri, j0 + 1]
            frac = np.clip(d0 / np.maximum(d0 - d1, 1e-15), 0.0, 1.0)
            z_on[m_int] = zp_arr[j0] + frac * (zp_arr[j0 + 1] - zp_arr[j0])
        dt_grow = np.where(has_on, np.maximum(t_q - cosmic_time_gyr(z_on), 0.0), 0.0)

        Mstar_typ = 10.0 ** np.maximum(logMs_mean, lm1)
        logM_bh_cap = np.log10(0.03 * Mstar_typ)
        re_pc = 330.0 * np.power(Mstar_typ / (10.0 ** 10.5), 0.45) * (((1.0 + z) / 5.5) ** (-1.0))
        M_gas_core = f_gas_c * Mstar_typ
        E_core = (1.0 + 0.5 * f_gas_c) * _KAPPA_S_N4_FID * G_CGS * (Mstar_typ * M_SUN) * (M_gas_core * M_SUN) / (re_pc * PC_CM)
        Mh_zq_arr = np.maximum(10.0 ** logMh_zq, 1e9)
        R_vir_12, _, _ = virial_properties(1e12, zq)
        R_vir_arr = R_vir_12 * np.power(Mh_zq_arr / 1e12, 1.0 / 3.0)
        c_arr = np.clip(10.0 ** (0.520 + (0.905 - 0.520) * math.exp(-0.617 * (zq ** 1.21))) * np.power(Mh_zq_arr / 1e12, -0.10), 3.5, 15.0)
        fc_arr = np.log(1.0 + c_arr) - c_arr / (1.0 + c_arr)
        phi0_arr = (c_arr * c_arr) / ((1.0 + c_arr) * fc_arr)
        E_core = E_core + phi0_arr * G_CGS * (Mh_zq_arr * M_SUN) * (M_gas_core * M_SUN) / (R_vir_arr * PC_CM)
        p_onset = ndtr((logMh_zq - logMc_zq) / 0.25)

        logM_bh_grown = math.log10(M_seed) + (rate_bh[:, None] * dt_grow[None, :]) / math.log(10.0)
        logM_bh_att = -np.log10(10.0 ** (-logM_bh_grown) + 10.0 ** (-logM_bh_cap[None, :]))
        M_bh_req = np.maximum(
            E_core[None, :] / E_per[:, None],
            (E_core[None, :] / (0.08 * GYR_S)) / (eps_fb * pow_fac[:, None] * L_EDD_PER_MSUN)
        )
        p_bh = ndtr((logM_bh_att - np.log10(M_bh_req)) / sig_mbh)
        integrand = (dn * p_mass * f_q_duty * p_onset)[None, :] * p_bh
        nq = TRAPEZOID(integrand, lm_grid, axis=1)
        lnq = np.log10(np.maximum(nq, 1e-18))
        out_bins[pname] = lnq
        if is_ul:
            chi2 += np.where(lnq > log_obs, ((lnq - log_obs) / sig_o) ** 2, 0.0)
        else:
            chi2 += ((lnq - log_obs) / sig_o) ** 2
    return chi2, out_bins


def map_feasibility_frontier(hmf_st):
    scenarios = [
        ("S0_FLARES_EAGLE_ref",   0.14, 11.45, 0.05, 0.90, 1e5, "EAGLE/FLARES baseline (standard eps*=0.14, Bower onset, Edd f*m=0.9, 1e5)"),
        ("S1_FFB_only_SelfTrap",  0.45, 11.45, 0.05, 0.90, 1e5, "High-z FFB eps*=0.45 ONLY (unchanged Bower onset & Edd BH -> FFB Self-Trap!)"),
        ("S2_SupEd_stdSF",        0.14, 11.35, 0.05, 3.00, 1e5, "Slim-disk super-Eddington f*m=3.0 + heavy seed 1e5 (standard eps*=0.14)"),
        ("S3_ModFFB_ModOn_Heavy", 0.25, 11.25, 0.05, 2.40, 1e5, "Moderate FFB eps*=0.25 + mild onset 11.25 + slim-disk f*m=2.4 + 1e5 seed"),
        ("S4_ModFFB_ModOn_Light", 0.25, 11.25, 0.05, 3.50, 1e3, "Moderate FFB eps*=0.25 + mild onset 11.25 + slim-disk f*m=3.5 + 1e3 seed"),
        ("S5_HiFFB_LoOn_Overprd", 0.50, 10.50, 0.05, 2.00, 1e4, "Extreme FFB eps*=0.50 + early unlocking 10.50 -> overproduces PRIMER z~6!"),
        ("S6_PopIII_Edd_only",    0.25, 11.25, 0.05, 0.95, 1e2, "Pop III 100 Msun seed, Eddington-capped (f*m=0.95) -> strongly disfavored in this model"),
        ("S7_Heavy_Edd_LoOn",     0.20, 11.00, 0.05, 1.00, 1e5, "Heavy seed 1e5 + Eddington-capped f*m=1.0 + lowered onset 11.00"),
        ("S8_HighFB_0p15_Heavy",  0.22, 11.25, 0.15, 1.80, 1e5, "High coupling eps_fb=0.15 + mild super-Edd f*m=1.8 + 1e5 seed"),
    ]

    print("\n=== 3. COSMOLOGICAL ABUNDANCE CLOSURE ACROSS z=2.5..7.3 (7 JWST BINS + FLARES -7.92) ===")
    scen_out = {}
    z_curve = np.linspace(2.0, 8.0, 49)
    for name, eps_f, lm_hi, eps_fb, md, ms, desc in scenarios:
        chi2, preds = eval_chi2(hmf_st, eps_f, lm_hi, eps_fb, md, ms)
        curve_10p5 = [math.log10(max(predict_quenched_density(hmf_st, zv, 10.5, eps_f, lm_hi, eps_fb, md, ms, n_m=180)[0], 1e-18)) for zv in z_curve]
        curve_10p0 = [math.log10(max(predict_quenched_density(hmf_st, zv, 10.0, eps_f, lm_hi, eps_fb, md, ms, n_m=180)[0], 1e-18)) for zv in z_curve]
        scen_out[name] = {
            "description": desc, "eps_star_ffb": eps_f, "logMc_hi": lm_hi,
            "eps_fb": eps_fb, "mdot_eff": md, "M_seed": ms,
            "chi2_total": chi2, "predictions": preds,
            "z_curve": z_curve.tolist(), "log_nQ_M10p5_curve": curve_10p5, "log_nQ_M10p0_curve": curve_10p0,
        }
        p = preds
        print(f"  {name:22s} | chi2={chi2:6.1f} | z2.5:{p['RUBIES_z2p5']['log_nQ']:5.2f} | z4.5:{p['RUBIES_z4p5']['log_nQ']:5.2f} | z6hi:{p['PRIMER_z6_hi']['log_nQ']:5.2f} | z6lo:{p['PRIMER_z6_lo']['log_nQ']:5.2f} | z7.3:{p['RQGz7_z7p3']['log_nQ']:5.2f}")

    # MAP A: 2D (eps_star_ffb x mdot_eff) at logMc_hi = 11.30, eps_fb = 0.05 across M_seed in {1e2, 1e3, 1e4, 1e5}
    # Statistical corridor definition: 2D 95% confidence contour (Delta chi2 <= 5.99 from grid chi2_min)
    # COMBINED WITH explicit per-bin 2-sigma physical feasibility gates:
    #   RQG-z7 >= -7.10 (within 2sigma of -5.80+-0.65), PRIMER_z6_hi <= -5.40 (within 2sigma of <-6.0),
    #   and PRIMER_z6_lo in [-6.30, -5.10] (within 2sigma of -5.70+-0.30).
    eps_grid = np.linspace(0.14, 0.58, 23)
    md_grid = np.linspace(0.50, 4.50, 41)
    map_a = {}
    for ms in [1e2, 1e3, 1e4, 1e5]:
        c2_g = np.zeros((len(eps_grid), len(md_grid)))
        z7_g = np.zeros_like(c2_g)
        z6hi_g = np.zeros_like(c2_g)
        z6lo_g = np.zeros_like(c2_g)
        for ie, es in enumerate(eps_grid):
            for im, md in enumerate(md_grid):
                c2, pr = eval_chi2(hmf_st, es, 11.30, 0.05, md, ms, n_m=160, n_zp=60)
                c2_g[ie, im] = c2
                z7_g[ie, im] = pr["RQGz7_z7p3"]["log_nQ"]
                z6hi_g[ie, im] = pr["PRIMER_z6_hi"]["log_nQ"]
                z6lo_g[ie, im] = pr["PRIMER_z6_lo"]["log_nQ"]
        ij = np.unravel_index(np.argmin(c2_g), c2_g.shape)
        c2_min = float(c2_g[ij])
        gates = (z7_g >= -7.10) & (z6hi_g <= -5.40) & (z6lo_g >= -6.30) & (z6lo_g <= -5.10)
        viable = ((c2_g - c2_min) <= 5.99) & gates
        viab_eps = [float(eps_grid[i]) for i in range(len(eps_grid)) if np.any(viable[i, :])]
        viab_md = [float(md_grid[j]) for j in range(len(md_grid)) if np.any(viable[:, j])]
        map_a[f"Mseed_1e{int(round(math.log10(ms)))}"] = {
            "eps_grid": eps_grid.tolist(), "md_grid": md_grid.tolist(),
            "chi2_grid": c2_g.tolist(), "log_nQ_z7p3": z7_g.tolist(),
            "log_nQ_z6hi": z6hi_g.tolist(), "log_nQ_z6lo": z6lo_g.tolist(),
            "best_point": {
                "eps_star_ffb": float(eps_grid[ij[0]]), "mdot_eff": float(md_grid[ij[1]]),
                "chi2": c2_min, "log_nQ_z7p3": float(z7_g[ij]),
                "log_nQ_z6hi": float(z6hi_g[ij]), "log_nQ_z6lo": float(z6lo_g[ij]),
            },
            "viable_dchi2_5p99_gated_eps_range": [min(viab_eps), max(viab_eps)] if viab_eps else None,
            "viable_dchi2_5p99_gated_mdot_range": [min(viab_md), max(viab_md)] if viab_md else None,
        }
        bp = map_a[f"Mseed_1e{int(round(math.log10(ms)))}"]['best_point']
        vr_e = map_a[f"Mseed_1e{int(round(math.log10(ms)))}"]['viable_dchi2_5p99_gated_eps_range']
        vr_m = map_a[f"Mseed_1e{int(round(math.log10(ms)))}"]['viable_dchi2_5p99_gated_mdot_range']
        print(f"  [Map A M_seed=1e{int(round(math.log10(ms)))}] best=(eps*={bp['eps_star_ffb']:.2f}, f*m={bp['mdot_eff']:.2f}, chi2={bp['chi2']:.2f}, z7={bp['log_nQ_z7p3']:.2f}, z6hi={bp['log_nQ_z6hi']:.2f}, z6lo={bp['log_nQ_z6lo']:.2f}) | dchi2<=5.99+2sig eps*={vr_e}, f*m={vr_m}")

    # MAP B: 2D (logMc_hi x mdot_eff) at eps_star_ffb = 0.22, eps_fb = 0.05, M_seed = 1e4
    mc_grid = np.linspace(10.50, 11.75, 26)
    c2_b = np.zeros((len(mc_grid), len(md_grid)))
    z7_b = np.zeros_like(c2_b)
    z6hi_b = np.zeros_like(c2_b)
    z6lo_b = np.zeros_like(c2_b)
    for ic, mc in enumerate(mc_grid):
        for im, md in enumerate(md_grid):
            c2, pr = eval_chi2(hmf_st, 0.22, mc, 0.05, md, 1e4, n_m=160, n_zp=60)
            c2_b[ic, im] = c2
            z7_b[ic, im] = pr["RQGz7_z7p3"]["log_nQ"]
            z6hi_b[ic, im] = pr["PRIMER_z6_hi"]["log_nQ"]
            z6lo_b[ic, im] = pr["PRIMER_z6_lo"]["log_nQ"]
    ij_b = np.unravel_index(np.argmin(c2_b), c2_b.shape)
    c2_bmin = float(c2_b[ij_b])
    gates_b = (z7_b >= -7.10) & (z6hi_b <= -5.40) & (z6lo_b >= -6.30) & (z6lo_b <= -5.10)
    viab_b = ((c2_b - c2_bmin) <= 5.99) & gates_b
    viab_mc = [float(mc_grid[i]) for i in range(len(mc_grid)) if np.any(viab_b[i, :])]
    viab_mdb = [float(md_grid[j]) for j in range(len(md_grid)) if np.any(viab_b[:, j])]
    map_b = {
        "logMc_hi_grid": mc_grid.tolist(), "md_grid": md_grid.tolist(),
        "chi2_grid": c2_b.tolist(), "log_nQ_z7p3": z7_b.tolist(),
        "log_nQ_z6hi": z6hi_b.tolist(), "log_nQ_z6lo": z6lo_b.tolist(),
        "best_point": {
            "logMc_hi": float(mc_grid[ij_b[0]]), "mdot_eff": float(md_grid[ij_b[1]]),
            "chi2": c2_bmin, "log_nQ_z7p3": float(z7_b[ij_b]),
            "log_nQ_z6hi": float(z6hi_b[ij_b]), "log_nQ_z6lo": float(z6lo_b[ij_b]),
        },
        "viable_dchi2_5p99_gated_logMc_range": [min(viab_mc), max(viab_mc)] if viab_mc else None,
        "viable_dchi2_5p99_gated_mdot_range": [min(viab_mdb), max(viab_mdb)] if viab_mdb else None,
    }
    print(f"  [Map B eps*=0.22, 1e4] best=(logMc={map_b['best_point']['logMc_hi']:.2f}, f*m={map_b['best_point']['mdot_eff']:.2f}, chi2={map_b['best_point']['chi2']:.2f}, z7={map_b['best_point']['log_nQ_z7p3']:.2f}) | dchi2<=5.99+2sig logMc={map_b['viable_dchi2_5p99_gated_logMc_range']}, f*m={map_b['viable_dchi2_5p99_gated_mdot_range']}")
    return {"scenarios": scen_out, "frontier_map_A": map_a, "frontier_map_B": map_b}


def convergence_and_sensitivity_audit():
    print("\n=== 4. 3-LEVEL NUMERICAL CONVERGENCE & SYSTEMATIC SENSITIVITY AUDIT ===")
    conv = []
    for label, nk, nm, nr, nzp in [
        ("Coarse",    600,  200,  200,  40),
        ("Baseline", 2000,  600,  600,  80),
        ("Refined+1",6000, 1800, 1800, 200),
    ]:
        hmf = HaloMassFunction(n_k=nk, n_m=nm, model="ST99", transfer="EH98_full")
        lmh_rqg = hmf.halo_mass_for_density(10.0 ** (-5.80), 7.29)
        kap_24 = sersic_binding_factor(2.4, n_r=nr)
        kap_47 = sersic_binding_factor(4.7, n_r=nr)
        nq7, _ = predict_quenched_density(hmf, 7.29, 10.0, 0.25, 11.25, 0.05, 2.40, 1e5, n_m=nm, n_zp=nzp)
        nq45, _ = predict_quenched_density(hmf, 4.50, 10.5, 0.25, 11.25, 0.05, 2.40, 1e5, n_m=nm, n_zp=nzp)
        c2, _ = eval_chi2(hmf, 0.25, 11.25, 0.05, 2.40, 1e5, n_m=nm, n_zp=nzp)
        rec = {
            "level": label, "n_k": nk, "n_m": nm, "n_r": nr, "n_zp": nzp,
            "log_Mh_RQGz7": lmh_rqg, "kappa_S_n2p4": kap_24, "kappa_S_n4p7": kap_47,
            "log_nQ_z7p3": math.log10(max(nq7, 1e-18)), "log_nQ_z4p5": math.log10(max(nq45, 1e-18)),
            "chi2_S3": c2,
        }
        conv.append(rec)
        print(f"  {label:10s} (Nk={nk:4d},Nm={nm:4d},Nr={nr:4d},Nzp={nzp:3d}) | logMh={lmh_rqg:.6f} | kap2.4={kap_24:.6f} | kap4.7={kap_47:.6f} | z7.3={rec['log_nQ_z7p3']:.5f} | chi2={c2:.4f}")

    # Systematic sensitivity across HMFs, transfer function, slim-disk fb_mode, f_q_duty, scatter,
    # progenitor MAH slope, core gas fraction, pre-observation lag, and CAPERS 50% PRIMER purity
    # Includes BOTH single-scenario checks (S0/S1/S2) AND full-resolution gated 95% CL corridor bounds!
    obs_capers = [
        (r[0], r[1], r[2], r[3], -6.30, r[5], r[6]) if r[0] == "PRIMER_z6_hi"
        else ((r[0], r[1], r[2], r[3], math.log10(1.0e-6), r[5], r[6]) if r[0] == "PRIMER_z6_lo" else r)
        for r in OBS_BINS
    ]
    sys_sens = {}
    corridor_sens = {}
    eps_g = np.linspace(0.14, 0.58, 23)
    mc_g = np.linspace(10.50, 11.75, 26)
    md_g = np.linspace(0.50, 4.50, 41)
    hmf_cache = {}
    for s_label, m_name, tf_name, kw, gates_cfg in [
        ("ST99_EH98full_base",  "ST99",     "EH98_full",   {},                             (-7.10, -5.40, -6.30, -5.10)),
        ("ST99_EH98nowig",      "ST99",     "EH98_nowig",  {},                             (-7.10, -5.40, -6.30, -5.10)),
        ("Tinker08_HMF",        "Tinker08", "EH98_full",   {},                             (-7.10, -5.40, -6.30, -5.10)),
        ("Watson13_HMF",        "Watson13", "EH98_full",   {},                             (-7.10, -5.40, -6.30, -5.10)),
        ("kinetic_slim_wind",   "ST99",     "EH98_full",   {"fb_mode": "kinetic_wind"},    (-7.10, -5.40, -6.30, -5.10)),
        ("madau14_exact_a0p7",  "ST99",     "EH98_full",   {"fb_mode": "madau14_a0p7"},    (-7.10, -5.40, -6.30, -5.10)),
        ("madau14_exact_a0p0",  "ST99",     "EH98_full",   {"fb_mode": "madau14_a0p0"},    (-7.10, -5.40, -6.30, -5.10)),
        ("fq_duty_0p15",        "ST99",     "EH98_full",   {"f_q_duty": 0.15},             (-7.10, -5.40, -6.30, -5.10)),
        ("fq_duty_0p30",        "ST99",     "EH98_full",   {"f_q_duty": 0.30},             (-7.10, -5.40, -6.30, -5.10)),
        ("sig_mbh_0p30",        "ST99",     "EH98_full",   {"sig_mbh": 0.30},              (-7.10, -5.40, -6.30, -5.10)),
        ("sig_mbh_0p60",        "ST99",     "EH98_full",   {"sig_mbh": 0.60},              (-7.10, -5.40, -6.30, -5.10)),
        ("sig_mstar_0p30",      "ST99",     "EH98_full",   {"sig_mstar": 0.30},            (-7.10, -5.40, -6.30, -5.10)),
        ("alpha_MAH_0p65",      "ST99",     "EH98_full",   {"alpha_mah": 0.65},            (-7.10, -5.40, -6.30, -5.10)),
        ("fgas_core_0p15",      "ST99",     "EH98_full",   {"f_gas_c": 0.15},              (-7.10, -5.40, -6.30, -5.10)),
        ("dt_q_pre_0p04",       "ST99",     "EH98_full",   {"dt_q_pre": 0.04},             (-7.10, -5.40, -6.30, -5.10)),
        ("PRIMER_50pct_purity", "ST99",     "EH98_full",   {"obs_bins": obs_capers},       (-7.10, -5.70, -6.60, -5.40)),
    ]:
        g_z7, g_z6h, g_z6l_lo, g_z6l_hi = gates_cfg
        hkey = (m_name, tf_name)
        if hkey not in hmf_cache:
            hmf_cache[hkey] = HaloMassFunction(n_k=2000, n_m=600, model=m_name, transfer=tf_name)
        hm = hmf_cache[hkey]
        lmh7 = hm.halo_mass_for_density(10.0 ** (-5.80), 7.29)
        c2_flares, p_fl = eval_chi2(hm, 0.14, 11.45, 0.05, 0.90, 1e5, **kw)
        c2_s2, p_s2 = eval_chi2(hm, 0.14, 11.35, 0.05, 3.00, 1e5, **kw)
        c2_s1, p_s1 = eval_chi2(hm, 0.45, 11.45, 0.05, 0.90, 1e5, **kw)
        sys_sens[s_label] = {
            "log_Mh_RQGz7": lmh7,
            "FLARES_z7p3": p_fl["RQGz7_z7p3"]["log_nQ"], "FLARES_chi2": c2_flares,
            "FFBonly_z7p3": p_s1["RQGz7_z7p3"]["log_nQ"], "FFBonly_chi2": c2_s1,
            "SupEd_z7p3": p_s2["RQGz7_z7p3"]["log_nQ"], "SupEd_chi2": c2_s2,
        }
        # Vectorized full-resolution corridor boundaries (Map B: 26x41; Map A: 23x41 for M_seed=1e5,1e4,1e3)
        c2_b = np.zeros((len(mc_g), len(md_g)))
        z7_b = np.zeros_like(c2_b); z6h_b = np.zeros_like(c2_b); z6l_b = np.zeros_like(c2_b)
        for ic, mc in enumerate(mc_g):
            c2_b[ic], ob = eval_chi2_md_vec(hm, 0.22, mc, 0.05, md_g, 1e4, n_m=160, n_zp=60, **kw)
            z7_b[ic] = ob["RQGz7_z7p3"]; z6h_b[ic] = ob["PRIMER_z6_hi"]; z6l_b[ic] = ob["PRIMER_z6_lo"]
        c2_bmin = float(np.min(c2_b))
        viab_b = ((c2_b - c2_bmin) <= 5.99) & (z7_b >= g_z7) & (z6h_b <= g_z6h) & (z6l_b >= g_z6l_lo) & (z6l_b <= g_z6l_hi)
        vmc = [float(mc_g[i]) for i in range(len(mc_g)) if np.any(viab_b[i, :])]
        ma_bounds = {}
        for ms in (1e5, 1e4, 1e3):
            c2_a = np.zeros((len(eps_g), len(md_g)))
            z7_a = np.zeros_like(c2_a); z6h_a = np.zeros_like(c2_a); z6l_a = np.zeros_like(c2_a)
            for ie, es in enumerate(eps_g):
                c2_a[ie], ob = eval_chi2_md_vec(hm, es, 11.30, 0.05, md_g, ms, n_m=160, n_zp=60, **kw)
                z7_a[ie] = ob["RQGz7_z7p3"]; z6h_a[ie] = ob["PRIMER_z6_hi"]; z6l_a[ie] = ob["PRIMER_z6_lo"]
            c2_amin = float(np.min(c2_a))
            viab_a = ((c2_a - c2_amin) <= 5.99) & (z7_a >= g_z7) & (z6h_a <= g_z6h) & (z6l_a >= g_z6l_lo) & (z6l_a <= g_z6l_hi)
            ve = [float(eps_g[i]) for i in range(len(eps_g)) if np.any(viab_a[i, :])]
            vm = [float(md_g[j]) for j in range(len(md_g)) if np.any(viab_a[:, j])]
            ma_bounds[f"Mseed_1e{int(round(math.log10(ms)))}"] = {
                "chi2_min": c2_amin,
                "mdot_min": float(min(vm)) if vm else None,
                "eps_max": float(max(ve)) if ve else None,
            }
        corridor_sens[s_label] = {
            "MapB_chi2_min": c2_bmin,
            "MapB_logMc_range": [float(min(vmc)), float(max(vmc))] if vmc else None,
            "MapA": ma_bounds,
        }
        if s_label == "PRIMER_50pct_purity":
            # Also evaluate Map A at shifted optimal onset logMc_hi = 11.40 (center of Map B [11.35, 11.45])
            ma_1140 = {}
            for ms in (1e5, 1e4, 1e3):
                c2_a = np.zeros((len(eps_g), len(md_g)))
                z7_a = np.zeros_like(c2_a); z6h_a = np.zeros_like(c2_a); z6l_a = np.zeros_like(c2_a)
                for ie, es in enumerate(eps_g):
                    c2_a[ie], ob = eval_chi2_md_vec(hm, es, 11.40, 0.05, md_g, ms, n_m=160, n_zp=60, **kw)
                    z7_a[ie] = ob["RQGz7_z7p3"]; z6h_a[ie] = ob["PRIMER_z6_hi"]; z6l_a[ie] = ob["PRIMER_z6_lo"]
                c2_amin = float(np.min(c2_a))
                viab_a = ((c2_a - c2_amin) <= 5.99) & (z7_a >= g_z7) & (z6h_a <= g_z6h) & (z6l_a >= g_z6l_lo) & (z6l_a <= g_z6l_hi)
                ve = [float(eps_g[i]) for i in range(len(eps_g)) if np.any(viab_a[i, :])]
                vm = [float(md_g[j]) for j in range(len(md_g)) if np.any(viab_a[:, j])]
                ma_1140[f"Mseed_1e{int(round(math.log10(ms)))}"] = {
                    "chi2_min": c2_amin,
                    "mdot_min": float(min(vm)) if vm else None,
                    "eps_max": float(max(ve)) if ve else None,
                }
            corridor_sens[s_label]["MapA_at_logMc11p40"] = ma_1140
        mc_str = f"[{min(vmc):.2f},{max(vmc):.2f}]" if vmc else "None"
        m5 = ma_bounds["Mseed_1e5"]["mdot_min"]
        m4 = ma_bounds["Mseed_1e4"]["mdot_min"]
        m3 = ma_bounds["Mseed_1e3"]["mdot_min"]
        e5 = ma_bounds["Mseed_1e5"]["eps_max"]
        print(f"  [Sens {s_label:18s}] logMh={lmh7:.3f} | S0={p_fl['RQGz7_z7p3']['log_nQ']:6.2f}({c2_flares:4.1f}) | S1={p_s1['RQGz7_z7p3']['log_nQ']:6.2f} | S2={p_s2['RQGz7_z7p3']['log_nQ']:5.2f}({c2_s2:4.1f}) | MapB={mc_str} | md_min={m5}/{m4}/{m3} | eps5max={e5}")

    return {"grid_convergence": conv, "systematic_sensitivity": sys_sens, "corridor_sensitivity": corridor_sens}


def run_auxiliary_audits(hmf_st, ig):
    """
    Deterministic auxiliary verification checks archived directly in feasibility_results.json so
    every verification statistic cited in solution.md and result.json is reproduced by run_all.py:
      1. Exact numerical Abel deprojection vs Prugniel-Simien across n = 2.3, 4.0, 8.8;
      2. Kinematic sigma_* cross-check (scalar virial & Cappellari+2006) across 6 galaxies;
      3. Deterministic N=2000 Monte Carlo observational uncertainty propagation;
      4. Individual-galaxy +-0.5 dex host halo mass perturbation;
      5. Exact asymmetric-error audit & 7-bin leave-one-bin-out jackknife on Proposition 3.
    """
    # 1. Exact Abel deprojection check
    t_grid = np.concatenate([
        np.linspace(0.0, 2.0, 100),
        np.linspace(2.0, 10.0, 120)[1:],
        np.linspace(10.0, 28.0, 140)[1:],
    ])
    cosh_t = np.cosh(t_grid)
    abel_out = {}
    for n_s in (2.3, 4.0, 8.8):
        b_n = float(gammaincinv(2.0 * n_s, 0.5))
        r = 10.0 ** np.linspace(-5.0, 3.5, 360)
        lnr = np.log(r)
        j = np.zeros_like(r)
        for i, rv in enumerate(r):
            R = rv * cosh_t
            arg = b_n * np.power(R, 1.0 / n_s)
            m = arg < 500.0
            if np.any(m):
                j[i] = (b_n / (math.pi * n_s)) * float(TRAPEZOID(np.power(R[m], 1.0 / n_s - 1.0) * np.exp(-arg[m]), t_grid[m]))
        dL = 4.0 * math.pi * (r ** 3) * j
        M_enc = np.zeros_like(r)
        M_enc[1:] = np.cumsum(0.5 * (dL[:-1] + dL[1:]) * np.diff(lnr))
        mf = M_enc / M_enc[-1]; dm = dL / M_enc[-1]
        ext = np.zeros_like(r)
        eg = dm / r
        ext[:-1] = np.cumsum((0.5 * (eg[:-1] + eg[1:]) * np.diff(lnr))[::-1])[::-1]
        kap_ex = float(TRAPEZOID(dm * (mf / r + ext), lnr))
        kap_ps = sersic_binding_factor(n_s, n_r=600)
        r3d_ex = float(np.interp(0.5, mf, r))
        abel_out[f"n_{n_s:.1f}"] = {
            "kappa_PS": kap_ps, "kappa_Abel": kap_ex,
            "rel_diff_pct": 100.0 * (kap_ps - kap_ex) / kap_ex,
            "r_half_3D_over_re": r3d_ex,
        }

    # 2. Kinematic sigma_* cross-check
    ig_by_id = {g["id"]: g for g in ig}
    kin_out = {}
    cat_err = {}
    with open(QG_CSV) as f:
        for r in csv.DictReader(f):
            if int(r["morph_measured"]) == 1:
                cat_err[r["id"]] = float(r["err_log_mstar"])
            if r["sigma_star_kms"] != "" and r["id"] in ig_by_id:
                g = ig_by_id[r["id"]]
                sig_obs = float(r["sigma_star_kms"])
                M_s = 10.0 ** g["log_mstar"]; re = g["re_pc"]; n_s = g["n_sersic"]
                sig_vir = math.sqrt(g["kappa_S"] * G_CGS * (M_s * M_SUN) / (6.0 * re * PC_CM)) / 1e5
                Kv = 8.87 - 0.831 * n_s + 0.0241 * n_s * n_s
                sig_cap = math.sqrt(G_CGS * (M_s * M_SUN) / (Kv * re * PC_CM)) / 1e5
                kin_out[r["id"]] = {
                    "sigma_obs_kms": sig_obs, "sigma_vir_1D_kms": sig_vir,
                    "sigma_Cap06_kms": sig_cap, "vesc_over_sigma_obs": g["v_esc_core_kms"] / sig_obs,
                }

    # 3. Deterministic N=2000 MC observational error propagation
    rng = np.random.default_rng(42)
    re_rel = {"RUBIES-UDS-QG-z7": 0.14, "GS-9209": 0.09, "RUBIES-EGS-QG-1": 0.10}
    n_rel = {"RUBIES-UDS-QG-z7": 0.50, "GS-9209": 0.13, "RUBIES-EGS-QG-1": 0.02}
    n_grd = np.linspace(0.8, 12.0, 120)
    k_grd = np.array([sersic_binding_factor(nv, n_r=400) for nv in n_grd])
    mc_out = {}
    for g in ig:
        gid = g["id"]
        lm_s = rng.normal(g["log_mstar"], cat_err[gid], 2000)
        re_s = g["re_pc"] * np.exp(rng.normal(0.0, re_rel.get(gid, 0.20), 2000))
        n_s = np.clip(g["n_sersic"] * np.exp(rng.normal(0.0, n_rel.get(gid, 0.30), 2000)), 0.8, 12.0)
        kap_s = np.interp(n_s, n_grd, k_grd)
        M_s = 10.0 ** lm_s; Mg_s = 0.30 * M_s
        Mh_s = np.maximum(10.0 ** g["log_Mh_zq_AM"], M_s / (0.65 * F_B))
        Rvir12, _, _ = virial_properties(1e12, g["z_quench"])
        Rvir_s = Rvir12 * np.power(Mh_s / 1e12, 1.0 / 3.0)
        c_s = np.clip(10.0 ** (0.520 + (0.905 - 0.520) * math.exp(-0.617 * (g["z_quench"] ** 1.21))) * np.power(Mh_s / 1e12, -0.10), 3.5, 15.0)
        fc_s = np.log(1.0 + c_s) - c_s / (1.0 + c_s)
        phi0_s = (c_s * c_s) / ((1.0 + c_s) * fc_s)
        Ec_s = (1.15 * kap_s * G_CGS * (M_s * M_SUN) * (Mg_s * M_SUN) / (re_s * PC_CM)
                + phi0_s * G_CGS * (Mh_s * M_SUN) * (Mg_s * M_SUN) / (Rvir_s * PC_CM))
        nH_s = (0.5 * Mg_s * M_SUN / (1.4 * M_P)) / ((4.0 / 3.0) * math.pi * (re_s * PC_CM) ** 3)
        eps_t98_s = T98_EPS_KIN + T98_EPS_TH_NORM * np.power(np.maximum(1.4 * nH_s, 1.33e-3), T98_EPS_TH_ALPHA)
        et98_s = eps_t98_s * ETA_SN_ERG_MSUN * M_s / Ec_s
        mc_out[gid] = {
            "P_ET98_lt_1_pct": float(100.0 * np.mean(et98_s < 1.0)),
            "P_nH_gt_100_pct": float(100.0 * np.mean(nH_s > 100.0)),
            "ET98_p16_p84": [float(np.percentile(et98_s, 16)), float(np.percentile(et98_s, 84))],
        }

    # 4. Individual-galaxy +-0.5 dex halo-mass perturbation
    mh_pert = {}
    for dlm in (-0.5, 0.5):
        et98s, pkos, rchs, lmbhs = [], [], [], []
        for g in ig:
            M_s = 10.0 ** g["log_mstar"]; Mg = 0.30 * M_s; re = g["re_pc"]
            Mh = max(10.0 ** (g["log_Mh_zq_phys"] + dlm), M_s / F_B)
            Rvir, _, _ = virial_properties(Mh, g["z_quench"])
            E_h, _, phi0, _ = nfw_binding_energy_erg(Mh, max(F_B * Mh - M_s, Mg), g["z_quench"])
            E_c = (1.15 * g["kappa_S"] * G_CGS * (M_s * M_SUN) * (Mg * M_SUN) / (re * PC_CM)
                   + phi0 * G_CGS * (Mh * M_SUN) * (Mg * M_SUN) / (Rvir * PC_CM))
            vesc = math.sqrt(2.0 * E_c / (Mg * M_SUN)) / 1e5
            eps_t98, _, _ = sn_energy_frac_t98(g["n_H_core_cm3"])
            et98s.append(eps_t98 * ETA_SN_ERG_MSUN * M_s / E_c)
            pkos.append(g["P_SN_KO15_kms"] / (0.30 * vesc))
            rchs.append(E_c / E_h)
            lmbhs.append(math.log10(E_c / (0.05 * (0.10 / 0.90) * M_SUN * C_CGS ** 2)))
        mh_pert[f"dlogMh_{dlm:+.1f}"] = {
            "E_SN_T98_tot_over_Ecore": [min(et98s), max(et98s)],
            "p_SN_over_p_esc_KO15": [min(pkos), max(pkos)],
            "R_ch_Ecore_over_Ehalo": [min(rchs), max(rchs)],
            "log_MBH_req_core": [min(lmbhs), max(lmbhs)],
        }

    # 5. Asymmetric-error audit & 7-bin leave-one-bin-out jackknife on Proposition 3
    mc_g = np.linspace(10.50, 11.75, 26); eps_g = np.linspace(0.14, 0.58, 23); md_g = np.linspace(0.50, 4.50, 41)
    asym_sig = {
        "RUBIES_z2p5": (0.158, 0.233), "RUBIES_z3p5": (0.131, 0.155),
        "RUBIES_z4p5": (0.185, 0.275), "JADES_z4p5": (0.204, 0.243),
        "PRIMER_z6_hi": (0.300, 0.300), "PRIMER_z6_lo": (0.300, 0.300), "RQGz7_z7p3": (0.800, 0.500),
    }
    def eval_asym(es, mc, md_a, ms):
        _, ob = eval_chi2_md_vec(hmf_st, es, mc, 0.05, md_a, ms, n_m=160, n_zp=60)
        c2 = np.zeros(len(md_a))
        for pname, _, _, _, lobs, _, is_ul in OBS_BINS:
            lnq = ob[pname]; slo, shi = asym_sig[pname]
            if is_ul:
                c2 += np.where(lnq > lobs, ((lnq - lobs) / shi) ** 2, 0.0)
            else:
                c2 += ((lnq - lobs) / np.where(lnq < lobs, slo, shi)) ** 2
        return c2, ob
    c0_a, _ = eval_asym(0.14, 11.45, np.array([0.90]), 1e5)
    c1_a, _ = eval_asym(0.45, 11.45, np.array([0.90]), 1e5)
    c2_a, _ = eval_asym(0.14, 11.35, np.array([3.00]), 1e5)
    c2_b = np.zeros((len(mc_g), len(md_g)))
    z7_b = np.zeros_like(c2_b); z6h_b = np.zeros_like(c2_b); z6l_b = np.zeros_like(c2_b)
    for ic, mc in enumerate(mc_g):
        c2_b[ic], ob = eval_asym(0.22, mc, md_g, 1e4)
        z7_b[ic] = ob["RQGz7_z7p3"]; z6h_b[ic] = ob["PRIMER_z6_hi"]; z6l_b[ic] = ob["PRIMER_z6_lo"]
    cmin_b = float(np.min(c2_b))
    vb = ((c2_b - cmin_b) <= 5.99) & (z7_b >= -7.40) & (z6h_b <= -5.40) & (z6l_b >= -6.30) & (z6l_b <= -5.10)
    vmc_a = [float(mc_g[i]) for i in range(len(mc_g)) if np.any(vb[i, :])]
    ma_asym = {}
    for ms in (1e5, 1e4, 1e3):
        c2_m = np.zeros((len(eps_g), len(md_g)))
        z7_m = np.zeros_like(c2_m); z6h_m = np.zeros_like(c2_m); z6l_m = np.zeros_like(c2_m)
        for ie, es in enumerate(eps_g):
            c2_m[ie], ob = eval_asym(es, 11.30, md_g, ms)
            z7_m[ie] = ob["RQGz7_z7p3"]; z6h_m[ie] = ob["PRIMER_z6_hi"]; z6l_m[ie] = ob["PRIMER_z6_lo"]
        cmin_m = float(np.min(c2_m))
        va = ((c2_m - cmin_m) <= 5.99) & (z7_m >= -7.40) & (z6h_m <= -5.40) & (z6l_m >= -6.30) & (z6l_m <= -5.10)
        vm_a = [float(md_g[j]) for j in range(len(md_g)) if np.any(va[:, j])]
        ma_asym[f"Mseed_1e{int(round(math.log10(ms)))}"] = float(min(vm_a)) if vm_a else None

    jackknife = {}
    for idx_d, b_d in enumerate(OBS_BINS):
        sub_b = [b for j, b in enumerate(OBS_BINS) if j != idx_d]
        c2_j = np.zeros((len(mc_g), len(md_g)))
        for ic, mc in enumerate(mc_g):
            c2_j[ic], _ = eval_chi2_md_vec(hmf_st, 0.22, mc, 0.05, md_g, 1e4, n_m=160, n_zp=60, obs_bins=sub_b)
        vj = (c2_j - float(np.min(c2_j))) <= 5.99
        vmc_j = [float(mc_g[i]) for i in range(len(mc_g)) if np.any(vj[i, :])]
        vmd_j = [float(md_g[j]) for j in range(len(md_g)) if np.any(vj[:, j])]
        jackknife[f"drop_{b_d[0]}"] = {
            "MapB_pure_dchi2_logMc": [min(vmc_j), max(vmc_j)] if vmc_j else None,
            "MapB_pure_dchi2_mdot_min": min(vmd_j) if vmd_j else None,
        }

    # Joint 3D slice check at logMc_hi=11.20 for dt_q_pre=0.04 & fgas=0.15 (M_seed=1e5)
    joint_3d_subed = {}
    for lab, kw in [("dt_q_pre_0p04", {"dt_q_pre": 0.04}), ("fgas_core_0p15", {"f_gas_c": 0.15})]:
        c2_3, ob_3 = eval_chi2_md_vec(hmf_st, 0.16, 11.20, 0.05, md_g, 1e5, n_m=160, n_zp=60, **kw)
        gates_3 = (ob_3["RQGz7_z7p3"] >= -7.10) & (ob_3["PRIMER_z6_hi"] <= -5.40) & (ob_3["PRIMER_z6_lo"] >= -6.30) & (ob_3["PRIMER_z6_lo"] <= -5.10)
        # Compare against the same grid's minimum over logMc in [11.20, 11.60]
        c_min_ref = float(np.min(c2_3))
        for mc_r in (11.25, 11.30, 11.35, 11.40, 11.45, 11.50, 11.55, 11.60):
            cr, _ = eval_chi2_md_vec(hmf_st, 0.16, mc_r, 0.05, md_g, 1e5, n_m=160, n_zp=60, **kw)
            c_min_ref = min(c_min_ref, float(np.min(cr)))
        ok_3 = ((c2_3 - c_min_ref) <= 5.99) & gates_3
        joint_3d_subed[lab] = {"logMc_hi": 11.20, "eps_star_ffb": 0.16, "mdot_min_1e5": float(np.min(md_g[ok_3])) if np.any(ok_3) else None}

    return {
        "exact_abel_deprojection": abel_out,
        "kinematic_sigma_star": kin_out,
        "mc_observational_errors_N2000": mc_out,
        "halo_mass_perturbation_0p5dex": mh_pert,
        "asymmetric_error_audit": {
            "S0_chi2": float(c0_a[0]), "S1_chi2": float(c1_a[0]), "S2_chi2": float(c2_a[0]),
            "MapB_logMc_range_gate_m7p40": [min(vmc_a), max(vmc_a)] if vmc_a else None,
            "MapA_mdot_min_gate_m7p40": ma_asym,
        },
        "leave_one_bin_out_jackknife": jackknife,
        "joint_3d_onset11p20_1e5_check": joint_3d_subed,
    }


def main():
    t0 = time.time()
    hmf_st = HaloMassFunction(n_k=2000, n_m=600, model="ST99", transfer="EH98_full")
    hmf_tk = HaloMassFunction(n_k=2000, n_m=600, model="Tinker08", transfer="EH98_full")
    hmf_wa = HaloMassFunction(n_k=2000, n_m=600, model="Watson13", transfer="EH98_full")

    results = {}
    results["benchmarks"] = run_benchmarks(hmf_st, hmf_tk, hmf_wa)
    results["individual_galaxies"] = audit_individual_galaxies(hmf_st, verbose=True)
    ig = results["individual_galaxies"]
    results["individual_summary"] = {
        "n_galaxies": len(ig),
        "n_in_KO15_density_range": sum(1 for r in ig if r["in_KO15_density_range"]),
        "n_above_KO15_100cm3": sum(1 for r in ig if r["n_H_core_cm3"] > KO15_N_MAX_CM3),
        "n_in_T98_density_range": sum(1 for r in ig if r["in_T98_density_range"]),
        "n_above_T98_n0_1330cm3": sum(1 for r in ig if not r["in_T98_density_range"]),
        "n_H_core_cm3_range": [min(r["n_H_core_cm3"] for r in ig), max(r["n_H_core_cm3"] for r in ig)],
        "v_esc_core_kms_range": [min(r["v_esc_core_kms"] for r in ig), max(r["v_esc_core_kms"] for r in ig)],
        "eps_SN_req_uncooled_range_median": [
            min(r["eps_SN_req_uncooled"] for r in ig),
            max(r["eps_SN_req_uncooled"] for r in ig),
            float(np.median([r["eps_SN_req_uncooled"] for r in ig])),
        ],
        "E_SN_10pct_over_Ecore_range_median": [
            min(r["E_SN_10pct_over_Ecore"] for r in ig),
            max(r["E_SN_10pct_over_Ecore"] for r in ig),
            float(np.median([r["E_SN_10pct_over_Ecore"] for r in ig])),
        ],
        "E_SN_T98_tot_over_Ecore_range_median": [
            min(r["E_SN_T98_tot_over_Ecore"] for r in ig),
            max(r["E_SN_T98_tot_over_Ecore"] for r in ig),
            float(np.median([r["E_SN_T98_tot_over_Ecore"] for r in ig])),
        ],
        "E_SN_T98_th_over_Ecore_range_median": [
            min(r["E_SN_T98_th_over_Ecore"] for r in ig),
            max(r["E_SN_T98_th_over_Ecore"] for r in ig),
            float(np.median([r["E_SN_T98_th_over_Ecore"] for r in ig])),
        ],
        "v_rms_T98_kms_range": [min(r["v_rms_T98_kms"] for r in ig), max(r["v_rms_T98_kms"] for r in ig)],
        "P_SN_KO15_kms_range_median": [
            min(r["P_SN_KO15_kms"] for r in ig),
            max(r["P_SN_KO15_kms"] for r in ig),
            float(np.median([r["P_SN_KO15_kms"] for r in ig])),
        ],
        "v_sf_KO15_kms_range": [min(r["v_sf_KO15_kms"] for r in ig), max(r["v_sf_KO15_kms"] for r in ig)],
        "p_SN_over_p_esc_KO15_range_median": [
            min(r["p_SN_over_p_esc_KO15"] for r in ig),
            max(r["p_SN_over_p_esc_KO15"] for r in ig),
            float(np.median([r["p_SN_over_p_esc_KO15"] for r in ig])),
        ],
        "p_SN_over_p_esc_KO15_3Dcore_range_median": [
            min(r["p_SN_over_p_esc_KO15_3Dcore"] for r in ig),
            max(r["p_SN_over_p_esc_KO15_3Dcore"] for r in ig),
            float(np.median([r["p_SN_over_p_esc_KO15_3Dcore"] for r in ig])),
        ],
        "p_SN_over_p_esc_KO15_3Drvir_range_median": [
            min(r["p_SN_over_p_esc_KO15_3Drvir"] for r in ig),
            max(r["p_SN_over_p_esc_KO15_3Drvir"] for r in ig),
            float(np.median([r["p_SN_over_p_esc_KO15_3Drvir"] for r in ig])),
        ],
        "p_SN_over_p_esc_M15_inhom_range_median": [
            min(r["p_SN_over_p_esc_M15_inhom"] for r in ig),
            max(r["p_SN_over_p_esc_M15_inhom"] for r in ig),
            float(np.median([r["p_SN_over_p_esc_M15_inhom"] for r in ig])),
        ],
        "log_Sigma_star_compact11_range": [
            min(r["log_Sigma_star_Msun_pc2"] for r in ig if r["id"] != "JADES-80660"),
            max(r["log_Sigma_star_Msun_pc2"] for r in ig if r["id"] != "JADES-80660"),
        ],
        "t_grav_core_Myr_compact11_range": [
            min(r["t_grav_core_Myr"] for r in ig if r["id"] != "JADES-80660"),
            max(r["t_grav_core_Myr"] for r in ig if r["id"] != "JADES-80660"),
        ],
        "pdot_SN_over_Fgrav_35Myr_compact11_range": [
            min(r["pdot_SN_over_Fgrav_35Myr"] for r in ig if r["id"] != "JADES-80660"),
            max(r["pdot_SN_over_Fgrav_35Myr"] for r in ig if r["id"] != "JADES-80660"),
        ],
        "pdot_SN_over_Fgrav_dtSF_compact11_range": [
            min(r["pdot_SN_over_Fgrav_dtSF"] for r in ig if r["id"] != "JADES-80660"),
            max(r["pdot_SN_over_Fgrav_dtSF"] for r in ig if r["id"] != "JADES-80660"),
        ],
        "Q_sf_porosity_35Myr_compact11_range": [
            min(r["Q_sf_porosity_35Myr"] for r in ig if r["id"] != "JADES-80660"),
            max(r["Q_sf_porosity_35Myr"] for r in ig if r["id"] != "JADES-80660"),
        ],
        "log_MBH_req_core_range": [min(r["log_MBH_req_core"] for r in ig), max(r["log_MBH_req_core"] for r in ig)],
    }

    sens_ind = {}
    for label, kw in [
        ("eps_fb_0p01",           {"eps_fb_ej": 0.01, "eps_fb_prev": 0.01}),
        ("eps_fb_0p15",           {"eps_fb_ej": 0.15, "eps_fb_prev": 0.15}),
        ("fgas_0p15",             {"f_gas_core": 0.15}),
        ("fgas_0p60",             {"f_gas_core": 0.60}),
        ("onset_11p5",            {"logMh_onset": 11.50}),
        ("alpha_mah_0p65",        {"alpha_mah": 0.65}),
        ("escape_to_Rvir",        {"potential_mode": "esc_Rvir"}),
        ("r3d_halfmass_1p35",     {"r3d_factor": 1.35}),
        ("top_heavy_imf_m0p3dex", {"mstar_scale": 0.5, "sn_yield_scale": 2.0}),
    ]:
        sub_out = audit_individual_galaxies(hmf_st, verbose=False, **kw)
        sens_ind[label] = {
            "_all12_ranges": {
                "E_SN_T98_tot_over_Ecore": [min(r["E_SN_T98_tot_over_Ecore"] for r in sub_out), max(r["E_SN_T98_tot_over_Ecore"] for r in sub_out)],
                "E_SN_T98_th_over_Ecore": [min(r["E_SN_T98_th_over_Ecore"] for r in sub_out), max(r["E_SN_T98_th_over_Ecore"] for r in sub_out)],
                "E_SN_10pct_over_Ecore": [min(r["E_SN_10pct_over_Ecore"] for r in sub_out), max(r["E_SN_10pct_over_Ecore"] for r in sub_out)],
                "p_SN_over_p_esc_KO15": [min(r["p_SN_over_p_esc_KO15"] for r in sub_out), max(r["p_SN_over_p_esc_KO15"] for r in sub_out)],
                "p_SN_over_p_esc_M15_inhom": [min(r["p_SN_over_p_esc_M15_inhom"] for r in sub_out), max(r["p_SN_over_p_esc_M15_inhom"] for r in sub_out)],
                "pdot_SN_over_Fgrav_35Myr_compact11": [
                    min(r["pdot_SN_over_Fgrav_35Myr"] for r in sub_out if r["id"] != "JADES-80660"),
                    max(r["pdot_SN_over_Fgrav_35Myr"] for r in sub_out if r["id"] != "JADES-80660"),
                ],
                "log_MBH_req_core": [min(r["log_MBH_req_core"] for r in sub_out), max(r["log_MBH_req_core"] for r in sub_out)],
                "R_ch_Ecore_over_Ehalo": [min(r["R_ch_Ecore_over_Ehalo"] for r in sub_out), max(r["R_ch_Ecore_over_Ehalo"] for r in sub_out)],
            },
            **{
                r["id"]: {
                    "n_H_core_cm3": r["n_H_core_cm3"],
                    "eps_SN_req_uncooled": r["eps_SN_req_uncooled"],
                    "E_SN_10pct_over_Ecore": r["E_SN_10pct_over_Ecore"],
                    "E_SN_T98_tot_over_Ecore": r["E_SN_T98_tot_over_Ecore"],
                    "E_SN_T98_th_over_Ecore": r["E_SN_T98_th_over_Ecore"],
                    "P_SN_KO15_kms": r["P_SN_KO15_kms"],
                    "p_SN_over_p_esc_KO15": r["p_SN_over_p_esc_KO15"],
                    "p_SN_over_p_esc_M15_inhom": r["p_SN_over_p_esc_M15_inhom"],
                    "log_MBH_req_core": r["log_MBH_req_core"],
                    "mdot_z25_seed1e3": r["mdot_z25_seed1e3"],
                    "mdot_ons_seed1e3": r["mdot_ons_seed1e3"],
                    "mdot_ons_seed1e5": r["mdot_ons_seed1e5"],
                    "R_ch_Ecore_over_Ehalo": r["R_ch_Ecore_over_Ehalo"],
                    "lambda_maint_prev": r["lambda_maint_prev"],
                }
                for r in sub_out if r["id"] in ("RUBIES-UDS-QG-z7", "GS-9209", "RUBIES-EGS-QG-1", "PRIMER-EXCELS-109760")
            },
        }
    results["individual_sensitivity"] = sens_ind
    results["cosmological_abundance"] = map_feasibility_frontier(hmf_st)
    results["convergence"] = convergence_and_sensitivity_audit()
    results["auxiliary_audits"] = run_auxiliary_audits(hmf_st, ig)

    # Omit wall-clock runtime from JSON so sha256sum is strictly deterministic across runs
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, allow_nan=False)
    print(f"\nSaved complete deterministic PC-000089 feasibility results to {OUT_JSON} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()

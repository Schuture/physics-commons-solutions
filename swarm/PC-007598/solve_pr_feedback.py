#!/usr/bin/env python3
"""
PC-007598: Self-consistent coupled Park-Ricotti radiative feedback, 1D
photoionization-thermal equilibrium, disk-vs-spherical transition, and dark-age
CMB bounds on stellar-mass PBHs (M = 10 - 10^4 Msun).

Physical relation to prior literature:
  - Ricotti, Ostriker & Mack (2008, ApJ 680, 829; arXiv:0709.0524, Sec. IV.2.1,
    Eq. 36 & Fig. 5) already balanced H I photoionization heating against CMB
    inverse-Compton cooling in the ionized region around accreting PBHs,
    finding a luminosity-independent equilibrium temperature T_HII ~ 2,100 K at
    z ~ 500 (~56% above T_CMB for spectral index beta=0.5) and concluding that
    local thermal feedback is negligible in their Bondi-type dark-age model.
  - Later dark-age Park-Ricotti (PR) CMB studies (Facchinetti, Lucca & Clesse
    2022/2024, arXiv:2212.07969; Agius et al. 2024, arXiv:2403.18895) adopted
    c_{s,in} = 23 km/s (T_II ~ 4e4 K) from local-ISM (T_CMB = 0) simulations
    (Park & Ricotti 2013; Sugimura & Ricotti 2020), omitting CMB Compton cooling.
  - This solver couples 1D steady-state H+He photoionization-thermal equilibrium
    (with secondary electrons [Shull & van Steenberg 1985], X-ray Compton
    heating, CMB inverse-Compton cooling, Case-B recombination, collisional
    excitation/ionization, and free-free cooling) iteratively to the PR
    D/shock/R-type jump conditions across the 3D Maxwell-Boltzmann relative-
    velocity distribution, DM mini-halos, PR-internal Compton drag, Eddington
    capping, SED soft-UV cutoff sensitivity (E_min = 13.6 vs 100 eV), H II
    bubble trapping/fallback, and the f_PBH-dependent Poulin et al. (2017)
    Eq. (17) disk-vs-spherical transition (fixing the flipped inequality/exponent
    typo in Agius et al. 2024 Sec. 4.1).

Numerical grids (matched across calibration and self-consistent runs):
  - Redshift range z in [15, 1200] with N_z = 48 log-spaced nodes.
  - Velocity quadrature N_v = 128 points on x = v/v_rms in [1e-3, 4.2].
  - Bubble radial grid N_r = 40 log-spaced shells and threshold-aligned
    composite Gauss-Legendre photon-energy quadrature (N_w = 80 target nodes
    split at max(I_HI, E_min), I_HeI, I_HeII, 100 eV, 1e5 eV) eliminating the
    first-bin truncation and He-edge straddling of unaligned geometric grids.
  - Peebles + AK17 energy-deposition ODE with n_sub = 8 substeps per redshift
    interval (calibrated consistently with a single scalar PCA threshold).
  - Optional Numba acceleration for the 1D RT & Brent root-finding kernels,
    with an exact pure-NumPy fallback when Numba is unavailable.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u solve_pr_feedback.py --workers 2
"""
from __future__ import annotations
import argparse
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scipy import optimize

try:
    from numba import njit
    HAS_NUMBA = True
except ImportError:
    HAS_NUMBA = False
    def njit(*args, **kwargs):
        def _dec(fn):
            return fn
        return _dec

OUT = Path(__file__).resolve().parent / "results"
OUT.mkdir(parents=True, exist_ok=True)
DIG_DIR = Path(__file__).resolve().parent.parent / "PC-004940" / "data" / "digitized"

# ---------------------------------------------------------------------------
# Default production grid parameters (matched across calibration & SC runs)
# ---------------------------------------------------------------------------
Z_MIN_PROD = 15.0
Z_MAX_PROD = 1200.0
NZ_PROD = 48
NV_PROD = 128          # headline curves, calibration, spherical & coupled
NV_SENS = 64           # secondary sensitivity variants (<0.6% vs N_v=128)
V_XMIN_PROD = 1e-3
V_XMAX_PROD = 4.2
NR_PROD = 40
NW_PROD = 80
ODE_NSUB_PROD = 8
SC_TOL_PROD = 1e-3
SC_MAX_ITER_PROD = 20

# Precomputed 64-point Gauss-Legendre nodes/weights for fast SED normalization
_GL64_U, _GL64_W = np.polynomial.legendre.leggauss(64)

# Self-contained digitized Agius et al. (2024, arXiv:2403.18895) Fig. 6 curves
# at M_grid = [10, 30, 100, 300, 1000, 3000, 10000] Msun (so script runs
# standalone without external files; falls back cleanly if DIG_DIR is absent).
AGIUS2024_REF = {
    "pr": (
        np.log10([10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0]),
        np.log10([
            0.09469019261993744, 0.016131346668605828, 0.0027336820430622325,
            0.0006284462417525308, 0.00013072510520093267,
            2.179347636738914e-05, 2.4808585328383646e-06,
        ]),
    ),
    "pr_halo": (
        np.log10([10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0]),
        np.log10([
            0.08783973158117533, 0.014161652945847668, 0.0023269015023108953,
            0.000465939657161534, 7.827372461652546e-05,
            7.370834234463031e-06, 6.462194123064285e-07,
        ]),
    ),
    "bhl": (
        np.log10([10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0]),
        np.log10([
            0.27313414784103635, 0.04552234390764889, 0.0073923581548260104,
            0.0015198935278525323, 0.00029847227784874465,
            6.0348002294739315e-05, 8.15706644587764e-06,
        ]),
    ),
    "bhl_halo": (
        np.log10([10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0]),
        np.log10([
            0.04778955648136699, 0.0017775392676277943, 3.0979114512455585e-05,
            2.092354469748216e-06, 2.9958978410005567e-07,
            8.866343691683587e-08, 2.432260013285528e-08,
        ]),
    ),
    "conservative_sph": (
        np.log10([300.0, 1000.0, 3000.0, 10000.0]),
        np.log10([
            0.3877067085096263, 0.027970614003922048,
            0.0028201333826467687, 0.0002744308937494323,
        ]),
    ),
}

# ---------------------------------------------------------------------------
# Physical constants (CGS) & Planck 2018 cosmology matching Agius+2024
# ---------------------------------------------------------------------------
C_LIGHT = 2.99792458e10      # cm/s
G_N = 6.67430e-8             # cm^3 / (g s^2)
M_P = 1.67262192e-24         # g
M_E = 9.10938370e-28         # g
K_B = 1.380649e-16           # erg/K
EV_ERG = 1.602176634e-12     # erg/eV
SIGMA_T = 6.65245873e-25     # cm^2
A_RAD = 7.5657e-15           # erg / (cm^3 K^4)
ALPHA_FS = 1.0 / 137.035999  # fine structure constant
M_SUN = 1.98847e33           # g
PC_CM = 3.08567758e18        # cm
YR_S = 3.15576e7             # s
MPC_CM = 3.08567758e24       # cm
SIGMA_SB = 5.67037442e-5

# Cosmology (2403.18895 Fig. 1 caption)
OMEGA_B_H2 = 0.02231
OMEGA_C_H2 = 0.1198
H_LITTLE = 0.6790
H0_CGS = H_LITTLE * 100.0e5 / MPC_CM
OMEGA_B = OMEGA_B_H2 / (H_LITTLE**2)
OMEGA_C = OMEGA_C_H2 / (H_LITTLE**2)
OMEGA_M = OMEGA_B + OMEGA_C
T_CMB0 = 2.7255
N_EFF = 3.046
RHO_CRIT0 = 3.0 * H0_CGS**2 / (8.0 * math.pi * G_N)
OMEGA_G = (A_RAD * T_CMB0**4 / C_LIGHT**2) / RHO_CRIT0
OMEGA_R = OMEGA_G * (1.0 + 0.2271 * N_EFF)
OMEGA_L = 1.0 - OMEGA_M - OMEGA_R
Y_HE = 0.245
F_HE = Y_HE / (4.0 * (1.0 - Y_HE))  # n_He / n_H ~ 0.0811

# Ionization potentials [eV]
I_HI = 13.5984
I_HEI = 24.5874
I_HEII = 54.4178
E_LYA_ERG = 10.20 * EV_ERG
LAMBDA_LYA = 1.21567e-5      # cm
LAMBDA_2S1S = 8.22458        # s^-1

# Background helpers
def hubble(z: np.ndarray | float) -> np.ndarray | float:
    zp1 = 1.0 + z
    return H0_CGS * np.sqrt(OMEGA_M * zp1**3 + OMEGA_R * zp1**4 + OMEGA_L)

def n_H_bar(z: np.ndarray | float) -> np.ndarray | float:
    return (1.0 - Y_HE) * OMEGA_B * RHO_CRIT0 * (1.0 + z)**3 / M_P

def rho_b_bar(z: np.ndarray | float) -> np.ndarray | float:
    return OMEGA_B * RHO_CRIT0 * (1.0 + z)**3

def rho_dm_bar(z: np.ndarray | float) -> np.ndarray | float:
    return OMEGA_C * RHO_CRIT0 * (1.0 + z)**3

def T_cmb(z: np.ndarray | float) -> np.ndarray | float:
    return T_CMB0 * (1.0 + z)

def v_rms_cgs(z: np.ndarray | float) -> np.ndarray | float:
    # Linear Tseliakhovich-Hirata rms relative velocity (2403.18895 Eq. 3)
    return np.minimum(1.0, (1.0 + z) / 1000.0) * 30.0e5

def cs_bg(T: float, xe: float, gamma_ad: float = 5.0 / 3.0) -> float:
    return math.sqrt(gamma_ad * (1.0 + xe + F_HE) * K_B * T / ((1.0 + 4.0 * F_HE) * M_P))

# ---------------------------------------------------------------------------
# A. Atomic physics: photoionization, recombination, cooling, secondary e-
# ---------------------------------------------------------------------------
def sigma_HI_cm2(E_eV: np.ndarray) -> np.ndarray:
    """Exact hydrogenic ground-state photoionization cross section (Osterbrock)."""
    s = np.zeros_like(E_eV, dtype=float)
    m = E_eV >= I_HI
    if not np.any(m):
        return s
    x = E_eV[m] / I_HI
    eps = np.sqrt(np.maximum(x - 1.0, 1e-12))
    arg = np.where(eps < 1e-3, 4.0 - 4.0 * (1.0 - eps**2 / 3.0), 4.0 - 4.0 * np.arctan(eps) / eps)
    denom = np.where(eps < 0.05, 1.0, 1.0 - np.exp(-2.0 * math.pi / eps))
    s[m] = 6.304e-18 * (x**-4) * np.exp(arg) / denom
    return s

def sigma_HeII_cm2(E_eV: np.ndarray) -> np.ndarray:
    """Hydrogenic Z=2 cross section: sigma_HeII(E) = sigma_HI(E/4) / 4."""
    s = np.zeros_like(E_eV, dtype=float)
    m = E_eV >= I_HEII
    if not np.any(m):
        return s
    s[m] = 0.25 * sigma_HI_cm2(E_eV[m] / 4.0)
    return s

def sigma_HeI_cm2(E_eV: np.ndarray) -> np.ndarray:
    """Verner et al. (1996, ApJ 465, 487) exact He I ground-state fit."""
    s = np.zeros_like(E_eV, dtype=float)
    m = E_eV >= I_HEI
    if not np.any(m):
        return s
    E = E_eV[m]
    E0, sigma0, ya, P, yw, y0, y1 = 13.61, 9.492e-16, 1.469, 3.188, 2.039, 0.4434, 2.136
    x = E / E0 - y0
    y = np.sqrt(x**2 + y1**2)
    s[m] = sigma0 * ((x - 1.0)**2 + yw**2) * (y**(0.5 * P - 5.5)) * (1.0 + np.sqrt(y / ya))**(-P)
    return s

def alpha_B_HI(T: float) -> float:
    """Hui & Gnedin (1997, MNRAS 292, 27) Case-B H I recombination [cm^3/s]."""
    lam = 2.0 * 157807.0 / max(T, 1.0)
    return 2.753e-14 * (lam**1.5) / (1.0 + (lam / 2.74)**0.407)**2.242

def alpha_B_HeII(T: float) -> float:
    """Hui & Gnedin (1997) Case-B He I recombination (He II + e -> He I) [cm^3/s]."""
    return 1.26e-14 * (570670.0 / max(T, 1.0))**0.75

def alpha_B_HeIII(T: float) -> float:
    """Hui & Gnedin (1997) Case-B He II recombination (He III + e -> He II) [cm^3/s]."""
    lam = 2.0 * 631515.0 / max(T, 1.0)
    return 2.0 * 2.753e-14 * (lam**1.5) / (1.0 + (lam / 2.74)**0.407)**2.242

def gamma_coll_ion(T: float) -> tuple[float, float, float]:
    """Cen (1992, ApJS 78, 341) collisional ionization rates [cm^3/s] (HI, HeI, HeII)."""
    t = max(T, 100.0)
    t5 = t / 1e5
    sq = math.sqrt(t) / (1.0 + math.sqrt(t5))
    g_HI = 5.85e-11 * sq * math.exp(-min(157809.1 / t, 500.0))
    g_HeI = 2.38e-11 * sq * math.exp(-min(285335.4 / t, 500.0))
    g_HeII = 5.68e-12 * sq * math.exp(-min(631515.0 / t, 500.0))
    return g_HI, g_HeI, g_HeII

def cooling_atomic(T: float, n_HI: float, n_HII: float, n_HeI: float, n_HeII: float,
                   n_HeIII: float, n_e: float) -> float:
    """Total atomic + free-free cooling rate Lambda [erg cm^-3 s^-1] (Hui & Gnedin 97 / Cen 92)."""
    t = max(T, 100.0)
    t5 = t / 1e5
    sq_fac = 1.0 / (1.0 + math.sqrt(t5))
    lH = 2.0 * 157807.0 / t
    r_HI = 3.435e-30 * t * (lH**1.970) / (1.0 + (lH / 2.250)**0.376)**3.720 * n_e * n_HII
    r_HeI = 1.26e-14 * K_B * t * (570670.0 / t)**0.75 * 0.6 * n_e * n_HeII
    lHe = 2.0 * 631515.0 / t
    r_HeII = 8.0 * 3.435e-30 * t * (lHe**1.970) / (1.0 + (lHe / 2.250)**0.376)**3.720 * n_e * n_HeIII
    ex_HI = 7.50e-19 * sq_fac * math.exp(-min(118348.0 / t, 500.0)) * n_e * n_HI
    ex_HeI = 9.10e-27 * (t**-0.1687) * sq_fac * math.exp(-min(13179.0 / t, 500.0)) * n_e * n_e * n_HeII
    ex_HeII = 5.54e-17 * (t**-0.397) * sq_fac * math.exp(-min(473638.0 / t, 500.0)) * n_e * n_HeII
    g_HI, g_HeI, g_HeII = gamma_coll_ion(t)
    ci_HI = (I_HI * EV_ERG) * g_HI * n_e * n_HI
    ci_HeI = (I_HEI * EV_ERG) * g_HeI * n_e * n_HeI
    ci_HeII = (I_HEII * EV_ERG) * g_HeII * n_e * n_HeII
    ff = 1.42e-27 * 1.2 * math.sqrt(t) * n_e * (n_HII + n_HeII + 4.0 * n_HeIII)
    return r_HI + r_HeI + r_HeII + ex_HI + ex_HeI + ex_HeII + ci_HI + ci_HeI + ci_HeII + ff

def shull_van_steenberg(xe: float) -> tuple[float, float, float]:
    """Shull & van Steenberg (1985) secondary electron energy fractions (f_heat, f_ionH, f_exc)."""
    x = min(max(xe, 1e-4), 1.0)
    f_heat = 0.9971 * (1.0 - (1.0 - x**0.2663)**1.3163)
    f_ionH = 0.3908 * (1.0 - x**0.4092)**1.7592
    f_exc = 0.4766 * (1.0 - x**0.2735)**1.5221
    return max(min(f_heat, 1.0), 0.1), max(f_ionH, 0.0), max(f_exc, 0.0)

# ---------------------------------------------------------------------------
# B. Accretion models: PR + DM mini-halos, AK17 spherical, Xie & Yuan ADAF
# ---------------------------------------------------------------------------
def pr_jump_conditions(rho_b: float, v_rel: float, cs_b: float, cs_in: float) -> tuple[float, float, str]:
    """Exact Park-Ricotti jump conditions (2403.18895 App. A Eqs. 23-27)."""
    a = v_rel * v_rel + cs_b * cs_b
    disc = a * a - 4.0 * v_rel * v_rel * cs_in * cs_in
    if cs_in <= cs_b:
        return rho_b, v_rel, "no_jump"
    rad = math.sqrt(cs_in * cs_in - cs_b * cs_b)
    v_R = cs_in + rad
    v_D = max(cs_in - rad, 0.0)
    if v_rel >= v_R:
        sq = math.sqrt(max(disc, 0.0))
        rho_in = rho_b * (a - sq) / (2.0 * cs_in * cs_in)
        v_in = rho_b * v_rel / max(rho_in, 1e-40)
        return rho_in, v_in, "R"
    elif v_rel <= v_D:
        sq = math.sqrt(max(disc, 0.0))
        rho_in = rho_b * (a + sq) / (2.0 * cs_in * cs_in)
        v_in = rho_b * v_rel / max(rho_in, 1e-40)
        return rho_in, v_in, "D"
    else:
        rho_in = rho_b * a / (2.0 * cs_in * cs_in)
        v_in = cs_in
        return rho_in, v_in, "shock"

def solve_rB_eff(M_g: float, z: float, v_eff: float, use_halo: bool = True,
                 alpha_halo: float = 2.25, z_halo_freeze: float = 0.0,
                 halo_mass_scale: float = 1.0) -> float:
    """Solve v_eff^2 = GM/r - phi_h(r) for effective Bondi radius (2403.18895 Sec. 3.1, Eqs. 12-16)."""
    r_b0 = G_N * M_g / (v_eff * v_eff)
    if not use_halo or halo_mass_scale <= 0.0:
        return r_b0
    alpha = alpha_halo
    z_eff = max(z, z_halo_freeze)
    M_h = halo_mass_scale * (3000.0 / (1.0 + z_eff)) * M_g
    r_h = 58.0 * PC_CM / (1.0 + z_eff) * (M_h / M_SUN)**(1.0 / 3.0)
    def rhs(r: float) -> float:
        if r >= r_h:
            return G_N * (M_g + M_h) / r
        if abs(alpha - 2.0) < 1e-6:
            return G_N * M_g / r + (G_N * M_h / r_h) * (1.0 + math.log(r_h / r))
        return G_N * M_g / r + (G_N * M_h / ((alpha - 2.0) * r)) * ((r / r_h)**(3.0 - alpha) - (3.0 - alpha) * (r / r_h))
    v2 = v_eff * v_eff
    r_max = G_N * (M_g + M_h) / v2
    if rhs(r_b0) <= v2:
        return r_b0
    if rhs(r_max) >= v2:
        return r_max
    return math.exp(optimize.brentq(lambda lr: rhs(math.exp(lr)) - v2, math.log(r_b0), math.log(r_max * 1.001), rtol=1e-7))

def ak17_drag_factor(beta_in: float) -> float:
    """AK17 Eq. (33) Compton-drag suppression factor lam(beta)/lam_iso (1 at beta=0)."""
    lam_iso = 0.25 * math.exp(1.5)
    return math.exp(4.5 / (3.0 + max(beta_in, 0.0)**0.75)) / (((math.sqrt(1.0 + max(beta_in, 0.0)) + 1.0)**2) * lam_iso)

def mdot_pr(M_g: float, z: float, rho_b: float, v_rel: float, cs_b: float, cs_in: float,
            use_halo: bool = True, include_compton_drag: bool = False,
            alpha_halo: float = 2.25, z_halo_freeze: float = 0.0,
            halo_mass_scale: float = 1.0) -> tuple[float, float, float, float, str]:
    rho_in, v_in, reg = pr_jump_conditions(rho_b, v_rel, cs_b, cs_in)
    v_eff = math.sqrt(v_in * v_in + cs_in * cs_in)
    r_b_eff = solve_rB_eff(M_g, z, v_eff, use_halo=use_halo,
                           alpha_halo=alpha_halo, z_halo_freeze=z_halo_freeze,
                           halo_mass_scale=halo_mass_scale)
    drag = 1.0
    if include_compton_drag:
        U_cmb = A_RAD * T_cmb(z)**4
        beta_in = (4.0 / 3.0) * 1.0 * SIGMA_T * U_cmb / (M_P * C_LIGHT) * (r_b_eff / max(v_eff, 1e-30))
        drag = ak17_drag_factor(beta_in)
    mdot = 4.0 * math.pi * rho_in * v_eff * r_b_eff * r_b_eff * drag
    return mdot, rho_in, v_in, r_b_eff, reg

def mdot_bhl(M_g: float, z: float, rho_b: float, v_rel: float, cs_b: float,
             lam: float = 0.01, use_halo: bool = False) -> tuple[float, float]:
    v_eff = math.sqrt(v_rel * v_rel + cs_b * cs_b)
    r_b_eff = solve_rB_eff(M_g, z, v_eff, use_halo=use_halo)
    return 4.0 * math.pi * lam * rho_b * v_eff * r_b_eff * r_b_eff, r_b_eff

def eddington_lum(M_g: float) -> float:
    return 4.0 * math.pi * G_N * M_g * M_P * C_LIGHT / SIGMA_T

def adaf_efficiency(mdot_norm: float, delta: float = 0.1) -> float:
    """Xie & Yuan (2012) Table 1 piecewise ADAF radiative efficiency (2403.18895 Eq. 18-19)."""
    x = max(mdot_norm / 10.0, 1e-20)
    if abs(delta - 0.5) < 1e-6:
        if x < 2.9e-5: e0, a = 1.58, 0.65
        elif x < 3.3e-3: e0, a = 0.055, 0.076
        elif x < 5.3e-3: e0, a = 0.17, 1.12
        else: return 0.1
    elif abs(delta - 0.1) < 1e-6:
        if x < 9.4e-5: e0, a = 0.12, 0.59
        elif x < 5.0e-3: e0, a = 0.026, 0.27
        elif x < 6.6e-3: e0, a = 0.50, 4.53
        else: return 0.1
    elif abs(delta - 1e-3) < 1e-6:
        if x < 7.6e-5: e0, a = 0.065, 0.71
        elif x < 4.5e-3: e0, a = 0.020, 0.47
        elif x < 7.1e-3: e0, a = 0.26, 3.67
        else: return 0.1
    else:
        raise ValueError(f"Unsupported delta={delta}")
    return min(0.1, e0 * (x / 0.01)**a)

def ak17_spherical(M_g: float, z: float, xe_bg: float, T_bg: float, v_rel: float,
                   mode: str = "collisional") -> tuple[float, float, float, float]:
    """Exact Ali-Haimoud & Kamionkowski (2017, arXiv:1612.05644) spherical accretion."""
    v_b0 = math.sqrt((1.0 + xe_bg) * K_B * T_bg / M_P)
    v_b = math.sqrt(v_b0 * v_b0 + v_rel * v_rel)
    r_b = G_N * M_g / (v_b * v_b)
    t_b = r_b / v_b
    U_cmb = A_RAD * T_cmb(z)**4
    beta = (4.0 / 3.0) * max(xe_bg, 1e-10) * SIGMA_T * U_cmb / (M_P * C_LIGHT) * t_b
    gamma = (2.0 * M_P / (M_E * (1.0 + xe_bg))) * beta
    lam_ad = 0.25 * (0.6)**1.5
    lam_iso = 0.25 * math.exp(1.5)
    lam_g = lam_ad + (lam_iso - lam_ad) * (gamma**2 / (88.0 + gamma**2))**0.22
    lam_b = math.exp(4.5 / (3.0 + beta**0.75)) / (math.sqrt(1.0 + beta) + 1.0)**2
    lam = lam_g * lam_b / lam_iso
    mdot = 4.0 * math.pi * lam * rho_b_bar(z) * r_b * r_b * v_b
    L_edd = eddington_lum(M_g)
    mdot_norm = mdot * C_LIGHT**2 / L_edd
    tau_ad = 1.5 / (5.0 + gamma**(2.0 / 3.0))
    chi = ((2.0 / (1.0 + xe_bg))**12) if mode == "collisional" else 1.0
    Y_s = (chi**(-2.0 / 3.0)) * (2.0 / (1.0 + xe_bg)) * (tau_ad / 4.0) * ((max(1.0 - 2.5 * tau_ad, 0.01))**(1.0 / 3.0)) * (M_P / M_E)
    X_s = Y_s * (1.0 + Y_s / 0.27)**(-1.0 / 3.0)
    T_s_K = X_s * M_E * C_LIGHT**2 / K_B
    if X_s < 1.0:
        J_x = (4.0 / math.pi) * math.sqrt(2.0 / math.pi) * (X_s**-0.5) * (1.0 + 5.5 * X_s**1.25)
    else:
        J_x = (27.0 / (2.0 * math.pi)) * (math.log(2.0 * X_s * math.exp(-0.57721566) + 0.08) + 4.0 / 3.0)
    eps_over_mdot = ALPHA_FS * X_s * (M_E / M_P) * J_x
    eps = min(0.1, eps_over_mdot * mdot_norm)
    L = eps * mdot * C_LIGHT**2
    return mdot, L, eps, T_s_K

# ---------------------------------------------------------------------------
# C. 1D Steady-State Coupled Photoionization-Thermal Equilibrium Solver
# ---------------------------------------------------------------------------
def build_sed(E_eV: np.ndarray, L_bol: float, sed_type: str = "adaf",
              alpha_spec: float = 0.9, E_min_eV: float = 13.6, E_cut_keV: float = 100.0,
              T_brem_K: float = 1e10) -> np.ndarray:
    """Return L_E [erg s^-1 eV^-1] normalized to L_bol over [E_min_eV, 1e6 eV]."""
    L_E = np.zeros_like(E_eV, dtype=float)
    if L_bol <= 0.0:
        return L_E
    e_lo = max(E_min_eV, 1.0)
    la, lb = math.log(e_lo), math.log(1e6)
    E_norm = np.exp(0.5 * (lb - la) * _GL64_U + 0.5 * (lb + la))
    w_norm = E_norm * 0.5 * (lb - la) * _GL64_W
    if sed_type == "adaf":
        shape_n = (E_norm**-alpha_spec) * np.exp(-E_norm / (E_cut_keV * 1e3))
        norm = float(np.sum(shape_n * w_norm))
        m = E_eV >= E_min_eV * (1.0 - 1e-12)
        L_E[m] = L_bol * (E_eV[m]**-alpha_spec) * np.exp(-E_eV[m] / (E_cut_keV * 1e3)) / norm
    elif sed_type == "brem":
        kT_eV = max(K_B * T_brem_K / EV_ERG, 1e3)
        shape_n = np.exp(-E_norm / kT_eV)
        norm = float(np.sum(shape_n * w_norm))
        m = E_eV >= 13.6 * (1.0 - 1e-12)
        L_E[m] = L_bol * np.exp(-E_eV[m] / kT_eV) / norm
    else:
        raise ValueError(sed_type)
    return L_E

def build_energy_quadrature(n_w: int = 80, E_min_eV: float = 13.6,
                            legacy_unaligned: bool = False) -> tuple[np.ndarray, np.ndarray]:
    """
    Build photon energy grid E_grid [eV] and integration weights wE [eV].
    Default (legacy_unaligned=False): composite Gauss-Legendre in ln(E) split
    at exact ionization thresholds (max(I_HI, E_min_eV), I_HeI, I_HeII, 100 eV,
    1e5 eV), yielding 10-digit exact photoionization/heating integrals without
    first-bin truncation (13.5984 < 13.6 eV) or He-edge straddling.
    """
    if legacy_unaligned:
        E_grid = np.geomspace(I_HI, 1e5, n_w)
        dE = np.diff(E_grid)
        wE = np.zeros(n_w)
        wE[0] = 0.5 * dE[0]
        wE[-1] = 0.5 * dE[-1]
        wE[1:-1] = 0.5 * (dE[:-1] + dE[1:])
        return E_grid, wE
    e0 = max(I_HI, E_min_eV)
    pts = [e0] + [p for p in (I_HEI, I_HEII, 100.0, 1e5) if p > e0 + 1e-4]
    log_w = [math.log(pts[i + 1] / pts[i]) for i in range(len(pts) - 1)]
    tot_lw = sum(log_w)
    ns = [max(8, int(round(n_w * lw / tot_lw))) for lw in log_w]
    E_list, w_list = [], []
    for (a, b), n in zip(zip(pts[:-1], pts[1:]), ns):
        la, lb = math.log(a), math.log(b)
        u, wu = np.polynomial.legendre.leggauss(n)
        E = np.exp(0.5 * (lb - la) * u + 0.5 * (lb + la))
        w = E * 0.5 * (lb - la) * wu
        E_list.append(E)
        w_list.append(w)
    return np.concatenate(E_list), np.concatenate(w_list)

@njit(cache=False)
def _rt_integrals_numba(n_H, n_He, x_HI, x_HeI, x_HeII, s_HI, s_HeI, s_HeII,
                        dr, L_E, inv_4pi_r2, W_mat):
    M, n_r = x_HI.shape
    n_w = s_HI.shape[0]
    G_HI = np.zeros((M, n_r)); G_HeI = np.zeros((M, n_r)); G_HeII = np.zeros((M, n_r))
    H_HI = np.zeros((M, n_r)); H_HeI = np.zeros((M, n_r)); H_HeII = np.zeros((M, n_r))
    fb_E = np.zeros((M, n_r)); fEm = np.zeros((M, n_r))
    for i in range(M):
        nH = n_H[i]; nHe = n_He[i]
        for k in range(n_w):
            Le = L_E[i, k]
            if Le <= 0.0:
                continue
            s1 = s_HI[k]; s2 = s_HeI[k]; s3 = s_HeII[k]
            w0 = W_mat[k, 0]; w1 = W_mat[k, 1]
            w2 = W_mat[k, 2]; w3 = W_mat[k, 3]; w4 = W_mat[k, 4]
            w5 = W_mat[k, 5]; w6 = W_mat[k, 6]; w7 = W_mat[k, 7]
            tau = 0.0
            kap_prev = nH * x_HI[i, 0] * s1 + nHe * (x_HeI[i, 0] * s2 + x_HeII[i, 0] * s3)
            for j in range(n_r):
                if j > 0:
                    kap_cur = nH * x_HI[i, j] * s1 + nHe * (x_HeI[i, j] * s2 + x_HeII[i, j] * s3)
                    tau += 0.5 * (kap_prev + kap_cur) * dr[i, j - 1]
                    kap_prev = kap_cur
                if tau < 500.0:
                    fe = Le * inv_4pi_r2[i, j] * math.exp(-tau)
                    fb_E[i, j] += fe * w0; fEm[i, j] += fe * w1
                    G_HI[i, j] += fe * w2; G_HeI[i, j] += fe * w3; G_HeII[i, j] += fe * w4
                    H_HI[i, j] += fe * w5; H_HeI[i, j] += fe * w6; H_HeII[i, j] += fe * w7
                else:
                    break
    return fb_E, fEm, G_HI, G_HeI, G_HeII, H_HI, H_HeI, H_HeII

@njit(cache=False)
def _eval_net_scalar(t_in, nH, nHe, G_HI, G_HeI, G_HeII, H_HI_raw, H_HeI_raw, H_HeII_raw,
                     fb_E, fEm, xh_in, T_bg_cmb, cmb_pref, use_cmb_cool,
                     f_he, ev_erg, k_b, i_hi, i_hei, i_heii, inv_i_hi, comp_bh_pref):
    t = t_in if t_in > 100.0 else 100.0
    sqt = math.sqrt(t)
    sq_fac = 1.0 / (1.0 + sqt * 0.0031622776601683794)
    sq = sqt * sq_fac
    inv_t = 1.0 / t
    lamH = 315614.0 * inv_t
    aH = 2.753e-14 * (lamH * math.sqrt(lamH)) / ((1.0 + (lamH * 0.36496350364963503)**0.407)**2.242)
    aHe1 = 1.26e-14 * ((570670.0 * inv_t)**0.75)
    lamHe = 1263030.0 * inv_t
    aHe2 = 5.506e-14 * (lamHe * math.sqrt(lamHe)) / ((1.0 + (lamHe * 0.36496350364963503)**0.407)**2.242)
    gH = 5.85e-11 * sq * math.exp(-min(157809.1 * inv_t, 500.0))
    gHe1 = 2.38e-11 * sq * math.exp(-min(285335.4 * inv_t, 500.0))
    gHe2 = 5.68e-12 * sq * math.exp(-min(631515.0 * inv_t, 500.0))
    xh = xh_in; xhe2 = 0.2; xhe3 = 0.7
    for _ in range(5):
        xh_old = xh; xhe2_old = xhe2; xhe3_old = xhe3
        xc = xh
        if xc < 1e-4: xc = 1e-4
        elif xc > 1.0: xc = 1.0
        ne_f = xh + f_he * (xhe2 + 2.0 * xhe3)
        if ne_f < 1e-6: ne_f = 1e-6
        n_e = ne_f * nH
        if xc >= 0.999999:
            f_ionH = 0.0
        else:
            f_ionH = 0.3908 * ((1.0 - xc**0.4092)**1.7592)
            if f_ionH < 0.0: f_ionH = 0.0
        xhe1 = 1.0 - xhe2 - xhe3
        if xhe1 < 0.0: xhe1 = 0.0
        omx = 1.0 - xh
        omx_c = omx if omx > 1e-6 else 1e-6
        sec_H = f_ionH * (omx * H_HI_raw + f_he * xhe1 * H_HeI_raw + f_he * xhe2 * H_HeII_raw) * inv_i_hi / omx_c
        cap_s = 100.0 * (G_HI + 1e-40)
        if sec_H > cap_s: sec_H = cap_s
        tot_GH = G_HI + sec_H + n_e * gH
        xh = tot_GH / (tot_GH + n_e * aH)
        d1 = n_e * aHe1
        if d1 < 1e-40: d1 = 1e-40
        d2 = n_e * aHe2
        if d2 < 1e-40: d2 = 1e-40
        r1 = (G_HeI + n_e * gHe1) / d1
        r2 = (G_HeII + n_e * gHe2) / d2
        dh = 1.0 + r1 + r1 * r2
        xhe2 = r1 / dh; xhe3 = (r1 * r2) / dh
        if abs(xh - xh_old) < 1e-7 and abs(xhe2 - xhe2_old) < 1e-7 and abs(xhe3 - xhe3_old) < 1e-7:
            break
    xhe1 = 1.0 - xhe2 - xhe3
    if xhe1 < 0.0: xhe1 = 0.0
    n_HI = (1.0 - xh) * nH; n_HII = xh * nH
    n_HeI = xhe1 * nHe; n_HeII = xhe2 * nHe; n_HeIII = xhe3 * nHe
    n_e = n_HII + n_HeII + 2.0 * n_HeIII
    xc = xh
    if xc < 1e-4: xc = 1e-4
    elif xc > 1.0: xc = 1.0
    if xc >= 0.999999:
        f_heat = 0.9971
    else:
        f_heat = 0.9971 * (1.0 - (1.0 - xc**0.2663)**1.3163)
        if f_heat < 0.1: f_heat = 0.1
        elif f_heat > 1.0: f_heat = 1.0
    heat_ph = f_heat * (n_HI * H_HI_raw + n_HeI * H_HeI_raw + n_HeII * H_HeII_raw)
    heat_comp_bh = n_e * comp_bh_pref * (fEm * ev_erg - 4.0 * k_b * t * fb_E)
    heat_comp_cmb = n_e * cmb_pref * (T_bg_cmb - t) if use_cmb_cool else 0.0
    r_HI = 3.435e-30 * t * (lamH**1.970) / ((1.0 + (lamH * 0.4444444444444444)**0.376)**3.720) * n_e * n_HII
    r_HeI = aHe1 * k_b * t * 0.6 * n_e * n_HeII
    r_HeII = 2.748e-29 * t * (lamHe**1.970) / ((1.0 + (lamHe * 0.4444444444444444)**0.376)**3.720) * n_e * n_HeIII
    ex_HI = 7.50e-19 * sq_fac * math.exp(-min(118348.0 * inv_t, 500.0)) * n_e * n_HI
    ex_HeI = 9.10e-27 * (t**-0.1687) * sq_fac * math.exp(-min(13179.0 * inv_t, 500.0)) * n_e * n_e * n_HeII
    ex_HeII = 5.54e-17 * (t**-0.397) * sq_fac * math.exp(-min(473638.0 * inv_t, 500.0)) * n_e * n_HeII
    ci_HI = (i_hi * ev_erg) * gH * n_e * n_HI
    ci_HeI = (i_hei * ev_erg) * gHe1 * n_e * n_HeI
    ci_HeII = (i_heii * ev_erg) * gHe2 * n_e * n_HeII
    ff = 1.704e-27 * sqt * n_e * (n_HII + n_HeII + 4.0 * n_HeIII)
    cool_at = r_HI + r_HeI + r_HeII + ex_HI + ex_HeI + ex_HeII + ci_HI + ci_HeI + ci_HeII + ff
    return (heat_ph + heat_comp_bh + heat_comp_cmb) - cool_at, xh, xhe2, xhe3

@njit(cache=False)
def _solve_T_brent_numba(n_H, n_He, G_HI, G_HeI, G_HeII, H_HI_raw, H_HeI_raw, H_HeII_raw,
                         fb_E, fEm, x_HII, lT_prev, has_prev, lo_lT_base, hi_lT_base,
                         T_bg_cmb, cmb_pref, use_cmb_cool,
                         f_he, ev_erg, k_b, i_hi, i_hei, i_heii, inv_i_hi, comp_bh_pref):
    M, n_r = G_HI.shape
    lT_out = np.empty((M, n_r))
    T_prof = np.empty((M, n_r))
    xh_out = np.empty((M, n_r))
    xhe2_out = np.empty((M, n_r))
    xhe3_out = np.empty((M, n_r))
    for i in range(M):
        nH = n_H[i]; nHe = n_He[i]
        for j in range(n_r):
            g1 = G_HI[i, j]; g2 = G_HeI[i, j]; g3 = G_HeII[i, j]
            h1 = H_HI_raw[i, j]; h2 = H_HeI_raw[i, j]; h3 = H_HeII_raw[i, j]
            fe = fb_E[i, j]; fm_e = fEm[i, j]; x0 = x_HII[i, j]
            bracketed = False
            a = lo_lT_base; b = hi_lT_base; fa = 0.0; fb = 0.0
            if has_prev:
                p = lT_prev[i, j]
                a_t = p - 0.05 if p - 0.05 > lo_lT_base else lo_lT_base
                b_t = p + 0.05 if p + 0.05 < hi_lT_base else hi_lT_base
                fa_t, _, _, _ = _eval_net_scalar(math.exp(a_t), nH, nHe, g1, g2, g3, h1, h2, h3, fe, fm_e, x0,
                                                 T_bg_cmb, cmb_pref, use_cmb_cool, f_he, ev_erg, k_b, i_hi, i_hei, i_heii, inv_i_hi, comp_bh_pref)
                fb_t, _, _, _ = _eval_net_scalar(math.exp(b_t), nH, nHe, g1, g2, g3, h1, h2, h3, fe, fm_e, x0,
                                                 T_bg_cmb, cmb_pref, use_cmb_cool, f_he, ev_erg, k_b, i_hi, i_hei, i_heii, inv_i_hi, comp_bh_pref)
                if fa_t > 0.0 and fb_t < 0.0:
                    a = a_t; b = b_t; fa = fa_t; fb = fb_t; bracketed = True
            if not bracketed:
                a = lo_lT_base; b = hi_lT_base
                fa, _, _, _ = _eval_net_scalar(math.exp(a), nH, nHe, g1, g2, g3, h1, h2, h3, fe, fm_e, x0,
                                               T_bg_cmb, cmb_pref, use_cmb_cool, f_he, ev_erg, k_b, i_hi, i_hei, i_heii, inv_i_hi, comp_bh_pref)
                fb, _, _, _ = _eval_net_scalar(math.exp(b), nH, nHe, g1, g2, g3, h1, h2, h3, fe, fm_e, x0,
                                               T_bg_cmb, cmb_pref, use_cmb_cool, f_he, ev_erg, k_b, i_hi, i_hei, i_heii, inv_i_hi, comp_bh_pref)
            if fa <= 0.0:
                lT = lo_lT_base
            elif fb >= 0.0:
                lT = hi_lT_base
            else:
                c = a; fc = fa; d = b - a; e = d
                for _ in range(30):
                    if (fb > 0.0 and fc > 0.0) or (fb < 0.0 and fc < 0.0):
                        c = a; fc = fa; d = b - a; e = d
                    if abs(fc) < abs(fb):
                        a = b; b = c; c = a
                        fa = fb; fb = fc; fc = fa
                    tol1 = 4e-5
                    xm = 0.5 * (c - b)
                    if abs(xm) <= tol1 or fb == 0.0:
                        break
                    if abs(e) >= tol1 and abs(fa) > abs(fb):
                        s = fb / fa
                        if a == c:
                            p_v = 2.0 * xm * s
                            q_v = 1.0 - s
                        else:
                            q_v = fa / fc; r_v = fb / fc
                            p_v = s * (2.0 * xm * q_v * (q_v - r_v) - (b - a) * (r_v - 1.0))
                            q_v = (q_v - 1.0) * (r_v - 1.0) * (s - 1.0)
                        if p_v > 0.0:
                            q_v = -q_v
                        p_v = abs(p_v)
                        min1 = 3.0 * xm * q_v - abs(tol1 * q_v)
                        min2 = abs(e * q_v)
                        if 2.0 * p_v < (min1 if min1 < min2 else min2):
                            e = d; d = p_v / q_v
                        else:
                            d = xm; e = d
                    else:
                        d = xm; e = d
                    a = b; fa = fb
                    if abs(d) > tol1:
                        b += d
                    else:
                        b += tol1 if xm >= 0.0 else -tol1
                    fb, _, _, _ = _eval_net_scalar(math.exp(b), nH, nHe, g1, g2, g3, h1, h2, h3, fe, fm_e, x0,
                                                   T_bg_cmb, cmb_pref, use_cmb_cool, f_he, ev_erg, k_b, i_hi, i_hei, i_heii, inv_i_hi, comp_bh_pref)
                lT = b
            T_val = math.exp(lT)
            _, xh, xh2, xh3 = _eval_net_scalar(T_val, nH, nHe, g1, g2, g3, h1, h2, h3, fe, fm_e, x0,
                                               T_bg_cmb, cmb_pref, use_cmb_cool, f_he, ev_erg, k_b, i_hi, i_hei, i_heii, inv_i_hi, comp_bh_pref)
            lT_out[i, j] = lT; T_prof[i, j] = T_val
            xh_out[i, j] = xh; xhe2_out[i, j] = xh2; xhe3_out[i, j] = xh3
    return lT_out, T_prof, xh_out, xhe2_out, xhe3_out

def _solve_T_numpy_batch(n_H, n_He, G_HI, G_HeI, G_HeII, H_HI_raw, H_HeI_raw, H_HeII_raw,
                         fb_E, fEm, x_HII, lo_lT_base, hi_lT_base, T_bg_cmb, cmb_pref, use_cmb_cool):
    """Exact pure-NumPy batch fallback when Numba is not installed."""
    nH_c = n_H[:, None]; nHe_c = n_He[:, None]
    inv_I_HI = 1.0 / (I_HI * EV_ERG)
    comp_bh_pref = SIGMA_T / (M_E * C_LIGHT**2)
    def eval_net(T_vec):
        t = np.maximum(T_vec, 100.0)
        sqt = np.sqrt(t); sq_fac = 1.0 / (1.0 + sqt * 0.0031622776601683794); sq = sqt * sq_fac
        inv_t = 1.0 / t; lamH = 315614.0 * inv_t
        aH = 2.753e-14 * (lamH * np.sqrt(lamH)) / (1.0 + (lamH / 2.74)**0.407)**2.242
        aHe1 = 1.26e-14 * (570670.0 * inv_t)**0.75
        lamHe = 1263030.0 * inv_t
        aHe2 = 5.506e-14 * (lamHe * np.sqrt(lamHe)) / (1.0 + (lamHe / 2.74)**0.407)**2.242
        gH = 5.85e-11 * sq * np.exp(-np.minimum(157809.1 * inv_t, 500.0))
        gHe1 = 2.38e-11 * sq * np.exp(-np.minimum(285335.4 * inv_t, 500.0))
        gHe2 = 5.68e-12 * sq * np.exp(-np.minimum(631515.0 * inv_t, 500.0))
        xh = x_HII.copy(); xhe2 = np.full_like(xh, 0.2); xhe3 = np.full_like(xh, 0.7)
        for _ in range(5):
            xc = np.clip(xh, 1e-4, 1.0)
            n_e = np.maximum(xh + F_HE * (xhe2 + 2.0 * xhe3), 1e-6) * nH_c
            f_ionH = np.maximum(0.3908 * (1.0 - xc**0.4092)**1.7592, 0.0)
            xhe1 = np.maximum(1.0 - xhe2 - xhe3, 0.0)
            sec_H = f_ionH * ((1.0 - xh) * H_HI_raw + F_HE * xhe1 * H_HeI_raw + F_HE * xhe2 * H_HeII_raw) * inv_I_HI / np.maximum(1.0 - xh, 1e-6)
            sec_H = np.minimum(sec_H, 100.0 * (G_HI + 1e-40))
            tot_GH = G_HI + sec_H + n_e * gH
            xh = tot_GH / (tot_GH + n_e * aH)
            r1 = (G_HeI + n_e * gHe1) / np.maximum(n_e * aHe1, 1e-40)
            r2 = (G_HeII + n_e * gHe2) / np.maximum(n_e * aHe2, 1e-40)
            dh = 1.0 + r1 + r1 * r2
            xhe2 = r1 / dh; xhe3 = (r1 * r2) / dh
        xhe1 = np.maximum(1.0 - xhe2 - xhe3, 0.0)
        n_HI = (1.0 - xh) * nH_c; n_HII = xh * nH_c
        n_HeI = xhe1 * nHe_c; n_HeII = xhe2 * nHe_c; n_HeIII = xhe3 * nHe_c
        n_e = n_HII + n_HeII + 2.0 * n_HeIII
        xc = np.clip(xh, 1e-4, 1.0)
        f_heat = np.clip(0.9971 * (1.0 - (1.0 - xc**0.2663)**1.3163), 0.1, 1.0)
        heat_ph = f_heat * (n_HI * H_HI_raw + n_HeI * H_HeI_raw + n_HeII * H_HeII_raw)
        heat_comp_bh = n_e * comp_bh_pref * (fEm * EV_ERG - 4.0 * K_B * t * fb_E)
        heat_comp_cmb = n_e * cmb_pref * (T_bg_cmb - t) if use_cmb_cool else 0.0
        r_HI = 3.435e-30 * t * (lamH**1.970) / (1.0 + (lamH / 2.250)**0.376)**3.720 * n_e * n_HII
        r_HeI = aHe1 * K_B * t * 0.6 * n_e * n_HeII
        r_HeII = 2.748e-29 * t * (lamHe**1.970) / (1.0 + (lamHe / 2.250)**0.376)**3.720 * n_e * n_HeIII
        ex_HI = 7.50e-19 * sq_fac * np.exp(-np.minimum(118348.0 * inv_t, 500.0)) * n_e * n_HI
        ex_HeI = 9.10e-27 * (t**-0.1687) * sq_fac * np.exp(-np.minimum(13179.0 * inv_t, 500.0)) * n_e * n_e * n_HeII
        ex_HeII = 5.54e-17 * (t**-0.397) * sq_fac * np.exp(-np.minimum(473638.0 * inv_t, 500.0)) * n_e * n_HeII
        ci_HI = (I_HI * EV_ERG) * gH * n_e * n_HI
        ci_HeI = (I_HEI * EV_ERG) * gHe1 * n_e * n_HeI
        ci_HeII = (I_HEII * EV_ERG) * gHe2 * n_e * n_HeII
        ff = 1.704e-27 * sqt * n_e * (n_HII + n_HeII + 4.0 * n_HeIII)
        cool_at = r_HI + r_HeI + r_HeII + ex_HI + ex_HeI + ex_HeII + ci_HI + ci_HeI + ci_HeII + ff
        return (heat_ph + heat_comp_bh + heat_comp_cmb) - cool_at, xh, xhe2, xhe3
    lo = np.full_like(G_HI, lo_lT_base); hi = np.full_like(G_HI, hi_lT_base)
    f_lo = eval_net(np.exp(lo))[0]; f_hi = eval_net(np.exp(hi))[0]
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        go_hi = eval_net(np.exp(mid))[0] > 0.0
        lo = np.where(go_hi, mid, lo); hi = np.where(go_hi, hi, mid)
    lT_sol = np.where(f_lo <= 0.0, lo_lT_base, np.where(f_hi >= 0.0, hi_lT_base, 0.5 * (lo + hi)))
    T_prof = np.exp(lT_sol)
    _, xh, xh2, xh3 = eval_net(T_prof)
    return lT_sol, T_prof, xh, xh2, xh3

def solve_bubble_batch(M_g: float, z: float, rho_in: np.ndarray, r_b_eff: np.ndarray,
                       L_bol: np.ndarray, sed_type: str = "adaf", alpha_spec: float = 0.9,
                       E_min_eV: float = 13.6, E_cut_keV: float = 100.0,
                       T_brem_K: np.ndarray | float = 1e10, n_r: int = NR_PROD, n_w: int = NW_PROD,
                       use_cmb_cool: bool = True, gamma_cs: float = 1.0,
                       T_eval_mode: str = "at_rB", legacy_unaligned_E: bool = False) -> dict:
    """
    Vectorized batch 1D steady-state H+He photoionization & heating/cooling
    balance across N_v velocities simultaneously (uses Numba if available,
    otherwise exact pure-NumPy fallback).
    """
    N_v = len(rho_in)
    T_bg_cmb = T_cmb(z)
    cs_cmb = cs_bg(T_bg_cmb, 1e-4, gamma_cs)
    T_eff_out = np.full(N_v, T_bg_cmb)
    cs_eff_out = np.full(N_v, cs_cmb)
    r_S_out = np.zeros(N_v)
    r_S_over_rB_out = np.zeros(N_v)
    xe_rB_out = np.zeros(N_v)
    trapped_out = np.ones(N_v, dtype=bool)
    t_ratio_out = np.zeros(N_v)

    e_min_grid = 13.6 if sed_type == "brem" else E_min_eV
    E_grid, wE = build_energy_quadrature(n_w=n_w, E_min_eV=e_min_grid, legacy_unaligned=legacy_unaligned_E)
    n_w_eff = len(E_grid)
    s_HI = sigma_HI_cm2(E_grid)
    s_HeI = sigma_HeI_cm2(E_grid)
    s_HeII = sigma_HeII_cm2(E_grid)

    if sed_type == "adaf":
        L_E_unit = build_sed(E_grid, 1.0, sed_type="adaf", alpha_spec=alpha_spec,
                             E_min_eV=E_min_eV, E_cut_keV=E_cut_keV)
        L_E_all = L_bol[:, None] * L_E_unit[None, :]
    else:
        Tb_arr = np.broadcast_to(np.asarray(T_brem_K, dtype=float), (N_v,))
        kT_eV = np.maximum(K_B * Tb_arr / EV_ERG, 1e3)
        la, lb = math.log(13.6), math.log(1e6)
        E_norm = np.exp(0.5 * (lb - la) * _GL64_U + 0.5 * (lb + la))
        w_norm = E_norm * 0.5 * (lb - la) * _GL64_W
        norms = np.exp(-E_norm[None, :] / kT_eV[:, None]) @ w_norm
        m_b = E_grid >= 13.6 * (1.0 - 1e-12)
        L_E_all = np.zeros((N_v, n_w_eff))
        active_L = L_bol > 1e20
        if np.any(active_L):
            L_E_all[np.ix_(active_L, m_b)] = (
                (L_bol[active_L] / np.maximum(norms[active_L], 1e-300))[:, None]
                * np.exp(-E_grid[None, m_b] / kT_eV[active_L, None])
            )

    n_H_all = rho_in / ((1.0 + 4.0 * F_HE) * M_P)
    n_He_all = F_HE * n_H_all
    alpha_ref = alpha_B_HI(2.5e4)
    inv_E_wE = wE / (E_grid * EV_ERG)
    Ndot_all = L_E_all @ inv_E_wE
    r_S_est_all = np.where(
        L_bol > 1e20,
        (3.0 * np.maximum(Ndot_all, 0.0) / (4.0 * math.pi * n_H_all * n_H_all * alpha_ref))**(1.0 / 3.0),
        0.0,
    )

    active_mask = L_bol > 1e20
    check_trap = active_mask & (r_S_est_all < 0.05 * r_b_eff)
    if np.any(check_trap):
        idx_c = np.where(check_trap)[0]
        tau_rB = (n_H_all[idx_c, None] * s_HI[None, :] + n_He_all[idx_c, None] * s_HeI[None, :]) * r_b_eff[idx_c, None]
        F_rB = (L_E_all[idx_c] / (4.0 * math.pi * r_b_eff[idx_c, None]**2)) * np.exp(-np.minimum(tau_rB, 500.0))
        G_rB = F_rB @ (inv_E_wE * s_HI)
        deeply_trapped = (G_rB / np.maximum(n_H_all[idx_c] * alpha_ref, 1e-40)) < 0.1
        for k, is_dt in zip(idx_c, deeply_trapped):
            if is_dt:
                active_mask[k] = False
                r_S_out[k] = r_S_est_all[k]
                r_S_over_rB_out[k] = r_S_est_all[k] / r_b_eff[k]

    idx_act = np.where(active_mask)[0]
    M = len(idx_act)
    if M == 0:
        return {"T_eff": T_eff_out, "cs_in_eff": cs_eff_out, "r_S": r_S_out,
                "r_S_over_rB": r_S_over_rB_out, "xe_at_rB": xe_rB_out,
                "trapped": trapped_out, "t_th_over_t_flow": t_ratio_out}

    n_H = np.ascontiguousarray(n_H_all[idx_act])
    n_He = np.ascontiguousarray(n_He_all[idx_act])
    rb = r_b_eff[idx_act]
    rs_est = r_S_est_all[idx_act]
    L_E = np.ascontiguousarray(L_E_all[idx_act])

    r_in = np.minimum(np.maximum(0.25 * rb, 1e-4 * rs_est), 0.9 * np.maximum(rs_est, rb))
    r_out = np.maximum(2.2 * rs_est, 1.5 * rb)
    u_r = np.linspace(0.0, 1.0, n_r)[None, :]
    r_grid = r_in[:, None] * ((r_out / r_in)[:, None] ** u_r)
    dr = np.ascontiguousarray(np.diff(r_grid, axis=1))
    U_cmb = A_RAD * T_bg_cmb**4
    cmb_pref = (4.0 * SIGMA_T * U_cmb / (M_E * C_LIGHT)) * K_B
    lo_lT_base = math.log(max(50.0, 0.5 * T_bg_cmb))
    hi_lT_base = math.log(5.0e6)

    W_mat = np.ascontiguousarray(np.column_stack([
        wE,
        E_grid * wE,
        inv_E_wE * s_HI,
        inv_E_wE * s_HeI,
        inv_E_wE * s_HeII,
        inv_E_wE * s_HI * ((E_grid - I_HI) * EV_ERG),
        inv_E_wE * s_HeI * ((E_grid - I_HEI) * EV_ERG),
        inv_E_wE * s_HeII * ((E_grid - I_HEII) * EV_ERG),
    ]))
    inv_I_HI = 1.0 / (I_HI * EV_ERG)
    comp_bh_pref = SIGMA_T / (M_E * C_LIGHT**2)
    inv_4pi_r2 = np.ascontiguousarray(1.0 / (4.0 * math.pi * r_grid * r_grid))

    x_HI = np.full((M, n_r), 1e-3)
    x_HII = 1.0 - x_HI
    x_HeI = np.full((M, n_r), 1e-3)
    x_HeII = np.full((M, n_r), 0.5)
    x_HeIII = 1.0 - x_HeI - x_HeII
    lT_prev = np.full((M, n_r), math.log(2.5e4))

    for _it in range(4):
        if HAS_NUMBA:
            fb_E, fEm, G_HI, G_HeI, G_HeII, H_HI, H_HeI, H_HeII = _rt_integrals_numba(
                n_H, n_He, x_HI, x_HeI, x_HeII, s_HI, s_HeI, s_HeII, dr, L_E, inv_4pi_r2, W_mat
            )
            lT_prev, T_prof, x_HII, x_HeII, x_HeIII = _solve_T_brent_numba(
                n_H, n_He, G_HI, G_HeI, G_HeII, H_HI, H_HeI, H_HeII, fb_E, fEm, x_HII,
                lT_prev, _it > 0, lo_lT_base, hi_lT_base, T_bg_cmb, cmb_pref, use_cmb_cool,
                F_HE, EV_ERG, K_B, I_HI, I_HEI, I_HEII, inv_I_HI, comp_bh_pref
            )
        else:
            kappa = (n_H[:, None, None] * x_HI[:, :, None]) * s_HI[None, None, :] + \
                    (n_He[:, None, None] * x_HeI[:, :, None]) * s_HeI[None, None, :] + \
                    (n_He[:, None, None] * x_HeII[:, :, None]) * s_HeII[None, None, :]
            dtau = 0.5 * (kappa[:, :-1, :] + kappa[:, 1:, :]) * dr[:, :, None]
            tau = np.zeros((M, n_r, n_w_eff))
            tau[:, 1:, :] = np.cumsum(dtau, axis=1)
            F_E = (L_E[:, None, :] * inv_4pi_r2[:, :, None]) * np.exp(-np.minimum(tau, 500.0))
            ints = F_E @ W_mat
            fb_E, fEm, G_HI, G_HeI, G_HeII, H_HI, H_HeI, H_HeII = [ints[:, :, k] for k in range(8)]
            lT_prev, T_prof, x_HII, x_HeII, x_HeIII = _solve_T_numpy_batch(
                n_H, n_He, G_HI, G_HeI, G_HeII, H_HI, H_HeI, H_HeII, fb_E, fEm, x_HII,
                lo_lT_base, hi_lT_base, T_bg_cmb, cmb_pref, use_cmb_cool
            )
        x_HI = 1.0 - x_HII
        x_HeI = np.maximum(1.0 - x_HeII - x_HeIII, 0.0)

    for m_i, k in enumerate(idx_act):
        rg = r_grid[m_i]; xh = x_HII[m_i]; tp = T_prof[m_i]
        xh2 = x_HeII[m_i]; xh3 = x_HeIII[m_i]
        if xh[0] < 0.5:
            r_S_num = 0.0
        elif xh[-1] >= 0.5:
            r_S_num = float(rg[-1])
        else:
            idx = int(np.where(xh >= 0.5)[0][-1])
            r_S_num = float(np.interp(0.5, [xh[idx + 1], xh[idx]], [rg[idx + 1], rg[idx]]))
        if T_eval_mode == "at_rB":
            lrb = math.log(max(float(rb[m_i]), float(rg[0])))
            lrg = np.log(rg)
            T_eff = float(np.interp(lrb, lrg, tp))
            xe_rB = float(np.interp(lrb, lrg, xh))
            xhe2_rB = float(np.interp(lrb, lrg, xh2))
            xhe3_rB = float(np.interp(lrb, lrg, xh3))
        else:
            mask = (rg >= rb[m_i]) & (rg <= max(rb[m_i] * 2.0, min(r_S_num, 10.0 * rb[m_i])))
            if not np.any(mask):
                mask = np.ones(n_r, dtype=bool)
            wt = rg[mask]**3
            T_eff = float(np.sum(tp[mask] * wt) / np.sum(wt))
            xe_rB = float(np.sum(xh[mask] * wt) / np.sum(wt))
            xhe2_rB = float(np.sum(xh2[mask] * wt) / np.sum(wt))
            xhe3_rB = float(np.sum(xh3[mask] * wt) / np.sum(wt))
        nH_k = float(n_H_all[k]); nHe_k = float(n_He_all[k])
        n_tot_eff = nH_k * (1.0 + xe_rB + F_HE * (1.0 + xhe2_rB + 2.0 * xhe3_rB))
        cs_eff = math.sqrt(gamma_cs * n_tot_eff * K_B * T_eff / float(rho_in[k]))
        trapped = (r_S_num < rb[m_i]) or (xe_rB < 0.1)
        n_e_b = nH_k * (xe_rB + F_HE * (xhe2_rB + 2.0 * xhe3_rB))
        cool_b = cooling_atomic(T_eff, (1.0 - xe_rB) * nH_k, xe_rB * nH_k,
                                (1.0 - xhe2_rB - xhe3_rB) * nHe_k, xhe2_rB * nHe_k, xhe3_rB * nHe_k, n_e_b)
        if use_cmb_cool and T_eff > T_bg_cmb:
            cool_b += n_e_b * cmb_pref * (T_eff - T_bg_cmb)
        t_th = (1.5 * n_tot_eff * K_B * T_eff) / max(cool_b, 1e-60)
        t_flow = float(rb[m_i]) / max(cs_eff, 1e4)
        T_eff_out[k] = T_eff
        cs_eff_out[k] = cs_eff
        r_S_out[k] = r_S_num
        r_S_over_rB_out[k] = r_S_num / max(float(rb[m_i]), 1e-30)
        xe_rB_out[k] = xe_rB
        trapped_out[k] = trapped
        t_ratio_out[k] = t_th / max(t_flow, 1e-30)

    return {
        "T_eff": T_eff_out, "cs_in_eff": cs_eff_out, "r_S": r_S_out,
        "r_S_over_rB": r_S_over_rB_out, "xe_at_rB": xe_rB_out,
        "trapped": trapped_out, "t_th_over_t_flow": t_ratio_out,
    }

def solve_bubble_equilibrium(M_g: float, z: float, rho_in: float, r_b_eff: float,
                             L_bol: float, sed_type: str = "adaf", alpha_spec: float = 0.9,
                             E_min_eV: float = 13.6, E_cut_keV: float = 100.0,
                             T_brem_K: float = 1e10, n_r: int = NR_PROD, n_w: int = NW_PROD,
                             use_cmb_cool: bool = True, gamma_cs: float = 1.0,
                             T_eval_mode: str = "at_rB", legacy_unaligned_E: bool = False) -> dict:
    """Single-point wrapper around solve_bubble_batch for diagnostics & API compatibility."""
    b = solve_bubble_batch(
        M_g, z, np.array([rho_in], dtype=float), np.array([r_b_eff], dtype=float),
        np.array([L_bol], dtype=float), sed_type=sed_type, alpha_spec=alpha_spec,
        E_min_eV=E_min_eV, E_cut_keV=E_cut_keV, T_brem_K=T_brem_K,
        n_r=n_r, n_w=n_w, use_cmb_cool=use_cmb_cool, gamma_cs=gamma_cs,
        T_eval_mode=T_eval_mode, legacy_unaligned_E=legacy_unaligned_E,
    )
    return {k: (bool(v[0]) if k == "trapped" else float(v[0])) for k, v in b.items()}

def solve_self_consistent_batch(M_g: float, z: float, xe_bg: float, T_bg: float, vr_arr: np.ndarray,
                                delta: float = 0.1, use_halo: bool = True,
                                sed_type: str = "adaf", alpha_spec: float = 0.9,
                                E_min_eV: float = 13.6, E_cut_keV: float = 100.0,
                                n_r: int = NR_PROD, n_w: int = NW_PROD, gamma_cs: float = 1.0,
                                seed_cs_kms: np.ndarray | float = 23.0, use_cmb_cool: bool = True,
                                allow_trap_fallback: bool = True,
                                include_compton_drag: bool = False, cap_edd: bool = False,
                                T_eval_mode: str = "at_rB", tol: float = SC_TOL_PROD,
                                max_iter: int = SC_MAX_ITER_PROD, legacy_unaligned_E: bool = False,
                                eval_final_at_cs_new: bool = True,
                                adaptive_damp: bool = True,
                                alpha_halo: float = 2.25, z_halo_freeze: float = 0.0,
                                halo_mass_scale: float = 1.0) -> dict:
    """Iterate (c_{s,in} -> PR+halo Mdot -> L, SED -> 1D HII bubble -> c_{s,in}) across N_v velocities."""
    N_v = len(vr_arr)
    rho_b = rho_b_bar(z)
    cs_b = cs_bg(T_bg, xe_bg, 5.0 / 3.0)
    L_edd = eddington_lum(M_g)
    cs_in = np.broadcast_to(np.asarray(seed_cs_kms, dtype=float) * 1e5, (N_v,)).copy()
    prev_step = np.zeros(N_v)
    active = np.ones(N_v, dtype=bool)

    mdot_arr = np.zeros(N_v); rho_in_arr = np.zeros(N_v); r_b_arr = np.zeros(N_v)
    L_raw_arr = np.zeros(N_v); L_use_arr = np.zeros(N_v)
    T_eff_arr = np.zeros(N_v); cs_out_arr = np.zeros(N_v)
    trap_arr = np.zeros(N_v, dtype=bool); t_rat_arr = np.zeros(N_v)

    sph_eps = np.zeros(N_v); sph_Tb = np.full(N_v, 1e10)
    if sed_type != "adaf":
        for j in range(N_v):
            _, _, sph_eps[j], sph_Tb[j] = ak17_spherical(M_g, z, xe_bg, T_bg, float(vr_arr[j]), mode="photoionization")

    for it in range(max_iter):
        idx = np.where(active)[0]
        if len(idx) == 0:
            break
        cs_use = np.maximum(cs_in[idx], 1.05 * cs_b)
        ri_sub = np.empty(len(idx)); rb_sub = np.empty(len(idx))
        Lr_sub = np.empty(len(idx)); Lu_sub = np.empty(len(idx)); md_sub = np.empty(len(idx))
        for m_i, j in enumerate(idx):
            md, ri, vi, rb, _ = mdot_pr(
                M_g, z, rho_b, float(vr_arr[j]), cs_b, float(cs_use[m_i]),
                use_halo=use_halo, include_compton_drag=include_compton_drag,
                alpha_halo=alpha_halo, z_halo_freeze=z_halo_freeze,
                halo_mass_scale=halo_mass_scale,
            )
            md_sub[m_i] = md; ri_sub[m_i] = ri; rb_sub[m_i] = rb
            if sed_type == "adaf":
                eps = adaf_efficiency(md * C_LIGHT**2 / L_edd, delta=delta)
                Lr = eps * md * C_LIGHT**2
            else:
                Lr = sph_eps[j] * md * C_LIGHT**2
            Lr_sub[m_i] = Lr
            Lu_sub[m_i] = min(Lr, L_edd) if cap_edd else Lr

        eq = solve_bubble_batch(
            M_g, z, ri_sub, rb_sub, Lu_sub, sed_type=sed_type, alpha_spec=alpha_spec,
            E_min_eV=E_min_eV, E_cut_keV=E_cut_keV, T_brem_K=sph_Tb[idx],
            n_r=n_r, n_w=n_w, use_cmb_cool=use_cmb_cool, gamma_cs=gamma_cs,
            T_eval_mode=T_eval_mode, legacy_unaligned_E=legacy_unaligned_E,
        )
        cs_new = np.maximum(eq["cs_in_eff"], 1.05 * cs_b)
        mdot_arr[idx] = md_sub; rho_in_arr[idx] = ri_sub; r_b_arr[idx] = rb_sub
        L_raw_arr[idx] = Lr_sub; L_use_arr[idx] = Lu_sub
        T_eff_arr[idx] = eq["T_eff"]; cs_out_arr[idx] = cs_new
        trap_arr[idx] = eq["trapped"]; t_rat_arr[idx] = eq["t_th_over_t_flow"]

        rel_err = np.abs(cs_new - cs_use) / cs_use
        conv_sub = (rel_err < tol) | (eq["trapped"] & (it >= 2))
        step = np.log(cs_new) - np.log(cs_use)
        if adaptive_damp:
            osc = (prev_step[idx] * step) < 0.0
            w_new = np.where(eq["trapped"], 1.0, np.where(osc, 0.30, 0.65))
        else:
            w_new = 0.45
        cs_next = np.exp(np.log(cs_use) + w_new * step)
        prev_step[idx] = step
        cs_in[idx] = np.where(conv_sub, cs_new, cs_next)
        active[idx] = ~conv_sub

    # Re-evaluate (mdot, L, r_b_eff) consistently at the converged cs_out
    if eval_final_at_cs_new:
        for j in range(N_v):
            if not trap_arr[j]:
                cs_f = max(float(cs_out_arr[j]), 1.05 * cs_b)
                md, ri, vi, rb, _ = mdot_pr(
                    M_g, z, rho_b, float(vr_arr[j]), cs_b, cs_f,
                    use_halo=use_halo, include_compton_drag=include_compton_drag,
                    alpha_halo=alpha_halo, z_halo_freeze=z_halo_freeze,
                    halo_mass_scale=halo_mass_scale,
                )
                if sed_type == "adaf":
                    eps = adaf_efficiency(md * C_LIGHT**2 / L_edd, delta=delta)
                    Lr = eps * md * C_LIGHT**2
                else:
                    Lr = sph_eps[j] * md * C_LIGHT**2
                mdot_arr[j] = md; r_b_arr[j] = rb; L_raw_arr[j] = Lr
                L_use_arr[j] = min(Lr, L_edd) if cap_edd else Lr

    L_eddcap_arr = np.minimum(L_raw_arr, L_edd)
    if allow_trap_fallback and np.any(trap_arr):
        for j in np.where(trap_arr)[0]:
            vr = float(vr_arr[j])
            if sed_type == "adaf":
                md_c, _ = mdot_bhl(M_g, z, rho_b, vr, cs_b, lam=0.01, use_halo=use_halo)
                eps_c = adaf_efficiency(md_c * C_LIGHT**2 / L_edd, delta=delta)
                Lr = eps_c * md_c * C_LIGHT**2
            else:
                _, Lr, _, _ = ak17_spherical(M_g, z, xe_bg, T_bg, vr, mode="collisional")
            L_raw_arr[j] = Lr
            L_eddcap_arr[j] = min(Lr, L_edd)
            L_use_arr[j] = min(Lr, L_edd) if cap_edd else Lr

    return {
        "L": L_use_arr, "L_raw": L_raw_arr, "L_eddcap": L_eddcap_arr,
        "cs_in_kms": cs_out_arr / 1e5, "T_eff": T_eff_arr, "trapped": trap_arr,
        "r_b_eff": r_b_arr, "t_th_over_t_flow": t_rat_arr,
        "n_unconv": int(np.sum(active)),
    }

def solve_self_consistent_state(M_g: float, z: float, xe_bg: float, T_bg: float, v_rel: float,
                                **kw) -> dict:
    """Single-velocity wrapper around solve_self_consistent_batch."""
    b = solve_self_consistent_batch(M_g, z, xe_bg, T_bg, np.array([v_rel], dtype=float), **kw)
    return {
        "L": float(b["L"][0]), "L_raw": float(b["L_raw"][0]), "L_eddcap": float(b["L_eddcap"][0]),
        "cs_in_kms": float(b["cs_in_kms"][0]), "T_eff": float(b["T_eff"][0]),
        "trapped": bool(b["trapped"][0]), "r_b_eff": float(b["r_b_eff"][0]),
        "t_th_over_t_flow": float(b["t_th_over_t_flow"][0]), "converged": b["n_unconv"] == 0,
    }

# ---------------------------------------------------------------------------
# D. Disk-vs-Spherical Transition (Poulin+2017 Eqs. 13-17, fixing 2403.18895 typo)
# ---------------------------------------------------------------------------
def disk_formation_ratio(M_g: float, z: float, f_pbh: float, r_cap: float, d_ref_pc: float = 0.05) -> float:
    """r_circ / r_ISCO from Poulin et al. (2017, arXiv:1707.04206) Eqs. (13)-(16)."""
    z_eq = 3400.0
    d_cm = d_ref_pc * PC_CM * ((M_g / M_SUN) / max(f_pbh, 1e-12))**(1.0 / 3.0) * (3400.0 / (1.0 + z_eq))
    a_cm = 0.5 * d_cm
    omega = math.sqrt(2.0 * G_N * M_g / (a_cm**3))
    l_spec = omega * r_cap * r_cap
    r_circ = l_spec * l_spec / (G_N * M_g)
    r_isco = 6.0 * G_N * M_g / (C_LIGHT * C_LIGHT)
    return r_circ / r_isco

# ---------------------------------------------------------------------------
# E. Recombination (3-level Peebles) & AK17 Energy Deposition ODE
# ---------------------------------------------------------------------------
def alpha_B_recfast(T: float) -> float:
    """Pequignot, Petitjean & Boisson (1991) Case-B H I coeff (RecFast F=1.14)."""
    t4 = max(T, 1.0) / 1e4
    return 1.14 * 1e-13 * 4.309 * (t4**-0.6166) / (1.0 + 0.6703 * (t4**0.5300))

def solve_recombination(z_arr: np.ndarray, rho_inj_fn=None, dep_mode: str = "ak17_ck04",
                        n_sub: int = ODE_NSUB_PROD) -> dict:
    """Semi-implicit 3-level Peebles recombination + AK17 Eq. (44) energy-deposition ODE."""
    la0, la1 = -math.log(1.0 + z_arr[0]), -math.log(1.0 + z_arr[-1])
    N = (len(z_arr) - 1) * n_sub + 1
    la_g = np.linspace(la0, la1, N)
    z_g = np.exp(-la_g) - 1.0
    H_g = hubble(z_g)
    nH_g = n_H_bar(z_g)
    Tc_g = T_cmb(z_g)
    xe = np.empty(N); Tb = np.empty(N); rd = np.empty(N)
    pref_b = (2.0 * math.pi * M_E * K_B / (6.62607015e-27**2))**1.5
    saha = (pref_b * (Tc_g[0]**1.5) / nH_g[0]) * math.exp(-I_HI * EV_ERG / (K_B * Tc_g[0]))
    xe[0] = min(1.0, 0.5 * (-saha + math.sqrt(saha * saha + 4.0 * saha)))
    Tb[0] = Tc_g[0]
    ri_0 = float(rho_inj_fn(z_g[0], xe[0], Tb[0])) if rho_inj_fn is not None else 0.0
    rd[0] = ri_0
    dla = la_g[1] - la_g[0]
    comp_pref = 0.1 * C_LIGHT * SIGMA_T
    tcomp_pref = 8.0 * SIGMA_T * A_RAD / (3.0 * M_E * C_LIGHT)
    for i in range(N - 1):
        x, T, r = xe[i], Tb[i], rd[i]
        H, nH, Tc = H_g[i + 1], nH_g[i + 1], Tc_g[i + 1]
        ri_next = float(rho_inj_fn(z_g[i + 1], x, T)) if rho_inj_fn is not None else 0.0
        if dep_mode.startswith("ak17"):
            cH = comp_pref * nH / H
            lam_r = 7.0 + cH
            r_eq = cH * ri_next / lam_r
            r_new = r_eq + (r - r_eq) * math.exp(-min(lam_r * dla, 500.0))
        else:
            r_new = ri_next
        rd[i + 1] = r_new
        aB = alpha_B_recfast(T)
        aBc = alpha_B_recfast(Tc)
        beta_B = aBc * pref_b * (Tc**1.5) * math.exp(-min(3.3996 * EV_ERG / (K_B * Tc), 500.0))
        K_H = (LAMBDA_LYA**3) / (8.0 * math.pi * H)
        omx = max(1.0 - x, 1e-12)
        C_p = (1.0 + K_H * LAMBDA_2S1S * nH * omx) / (1.0 + K_H * (LAMBDA_2S1S + beta_B) * nH * omx)
        S_ion = (C_p / H) * beta_B * math.exp(-min(10.20 * EV_ERG / (K_B * Tc), 500.0))
        if dep_mode == "ak17_svs":
            chi_h, chi_i, chi_a = shull_van_steenberg(x)
        else:
            chi_h = (1.0 + 2.0 * x) / 3.0
            chi_i = (1.0 - x) / 3.0
            chi_a = (1.0 - x) / 3.0
        S_ex = (r_new / (H * nH)) * (chi_i / (I_HI * EV_ERG) + (1.0 - C_p) * chi_a / E_LYA_ERG) if r_new > 0.0 else 0.0
        B_rec = (C_p / H) * aB * nH
        denom_x = 1.0 + dla * (S_ion + 2.0 * B_rec * x)
        x_new = min(max((x + dla * (S_ion + S_ex + B_rec * x * x)) / denom_x, 1e-6), 1.0)
        xe[i + 1] = x_new
        nu_c = tcomp_pref * (Tc**4) * (x_new / (1.0 + F_HE + x_new)) / H
        lam_T = 2.0 + nu_c
        n_tot = nH * (1.0 + F_HE + x_new)
        T_eq = (nu_c * Tc + (2.0 / (3.0 * K_B * n_tot * H)) * chi_h * r_new) / lam_T
        Tb[i + 1] = max(1.0, T_eq + (T - T_eq) * math.exp(-min(lam_T * dla, 500.0)))
    return {"z": z_g[::n_sub], "xe": xe[::n_sub], "Tb": Tb[::n_sub], "rho_dep": rd[::n_sub]}

def cmb_effective_signal(z_arr: np.ndarray, d_xe: np.ndarray) -> tuple[float, float]:
    """Compute dark-age optical depth shift Delta tau_dark and visibility-weighted S_PCA."""
    order = np.argsort(z_arr)
    z = z_arr[order]
    dx = np.maximum(d_xe[order], 0.0)
    H = hubble(z)
    nH = n_H_bar(z)
    dtau_dz = C_LIGHT * SIGMA_T * nH * dx / ((1.0 + z) * H)
    m_dark = (z >= 20.0) & (z <= 1050.0)
    d_tau = float(np.trapezoid(dtau_dz[m_dark], z[m_dark]))
    w_pca = np.exp(-0.5 * ((np.log10(np.maximum(z, 1.0)) - math.log10(500.0)) / 0.45)**2)
    m_w = (z >= 30.0) & (z <= 1050.0)
    s_pca = float(np.trapezoid((dtau_dz * w_pca)[m_w], z[m_w]))
    return d_tau, s_pca

# ---------------------------------------------------------------------------
# F. Quadrature, Baseline Evaluation, and Self-Consistent Runners
# ---------------------------------------------------------------------------
def build_v_quadrature(n_v: int = NV_PROD, x_min: float = V_XMIN_PROD, x_max: float = V_XMAX_PROD):
    """3D Maxwell-Boltzmann speed PDF for x = v / v_rms (<v^2> = v_rms^2)."""
    x = np.linspace(x_min, x_max, n_v)
    dx = x[1] - x[0]
    pdf = math.sqrt(2.0 / math.pi) * (3.0**1.5) * x * x * np.exp(-1.5 * x * x)
    w = pdf * dx
    w[0] *= 0.5
    w[-1] *= 0.5
    w /= w.sum()
    return x, w

def mean_luminosity_fixed(M_g: float, z: float, xe: float, Tb: float, model: str,
                          cs_in_kms: float = 23.0, delta: float = 0.1,
                          use_halo: bool = False, n_v: int = NV_PROD,
                          x_min: float = V_XMIN_PROD, x_max: float = V_XMAX_PROD) -> float:
    """Maxwell-Boltzmann averaged luminosity <L(z)> for fixed-parameter baseline models."""
    x_v, w_v = build_v_quadrature(n_v, x_min=x_min, x_max=x_max)
    vr_arr = x_v * v_rms_cgs(z)
    rho_b = rho_b_bar(z)
    cs_b = cs_bg(Tb, xe, 5.0 / 3.0)
    L_edd = eddington_lum(M_g)
    cs_in = cs_in_kms * 1e5
    tot = 0.0
    for vr, w in zip(vr_arr, w_v):
        if model == "PR":
            mdot, _, _, _, _ = mdot_pr(M_g, z, rho_b, float(vr), cs_b, cs_in, use_halo=use_halo)
            eps = adaf_efficiency(mdot * C_LIGHT**2 / L_edd, delta=delta)
            L = eps * mdot * C_LIGHT**2
        elif model == "BHL":
            mdot, _ = mdot_bhl(M_g, z, rho_b, float(vr), cs_b, lam=0.01, use_halo=use_halo)
            eps = adaf_efficiency(mdot * C_LIGHT**2 / L_edd, delta=delta)
            L = eps * mdot * C_LIGHT**2
        elif model == "AK17_coll":
            _, L, _, _ = ak17_spherical(M_g, z, xe, Tb, float(vr), mode="collisional")
        elif model == "AK17_photo":
            _, L, _, _ = ak17_spherical(M_g, z, xe, Tb, float(vr), mode="photoionization")
        else:
            raise ValueError(model)
        tot += w * L
    return float(tot)

def solve_f95_for_L_table(M_g: float, z_grid: np.ndarray, L_of_z: np.ndarray,
                          bg_rec: dict, thresh_tau: float, dep_mode: str = "ak17_ck04",
                          use_pca: bool = True, n_sub: int = ODE_NSUB_PROD) -> dict:
    """Invert S_CMB(f_PBH) = thresh_tau by bisection on log10(f_PBH) using Peebles ODE."""
    order = np.argsort(z_grid)
    zg_asc = z_grid[order]
    lg_asc = np.log10(np.maximum(L_of_z[order], 1e-40))

    def eval_f(f_pbh: float) -> tuple[float, float]:
        def rho_inj(z, x, T):
            if z < zg_asc[0] or z > zg_asc[-1]:
                return 0.0
            lz = np.interp(z, zg_asc, lg_asc)
            return f_pbh * (rho_dm_bar(z) / M_g) * (10.0**lz)
        rec = solve_recombination(bg_rec["z"], rho_inj_fn=rho_inj, dep_mode=dep_mode, n_sub=n_sub)
        d_xe = rec["xe"] - bg_rec["xe"]
        return cmb_effective_signal(bg_rec["z"], d_xe)

    s1 = eval_f(1.0)[1 if use_pca else 0]
    if s1 < thresh_tau:
        return {"f95": 1.0, "uncapped": False, "signal_at_f1": s1}
    lo, hi = -11.0, 0.0
    s_lo = eval_f(10.0**lo)[1 if use_pca else 0]
    assert s_lo <= thresh_tau, f"Bisection floor lo={lo} hit (s_lo={s_lo:.4e} > thresh={thresh_tau:.4e})"
    for _ in range(20):
        mid = 0.5 * (lo + hi)
        sm = eval_f(10.0**mid)[1 if use_pca else 0]
        if sm > thresh_tau:
            hi = mid
        else:
            lo = mid
    f95 = 10.0**(0.5 * (lo + hi))
    assert f95 > 10.0**(-10.95), f"f95={f95:.3e} too close to floor"
    dt, sp = eval_f(f95)
    return {"f95": f95, "uncapped": True, "d_tau": dt, "s_pca": sp}

def load_agius_curve(name: str):
    p = DIG_DIR / f"agius2024_cmb_{name}.dat"
    if p.is_file():
        d = np.loadtxt(p)
        return d[:, 0], d[:, 1]
    return AGIUS2024_REF[name]

def run_sc_curve_global(M_ms: float, z_sc: np.ndarray, xe_sc: np.ndarray, Tb_sc: np.ndarray,
                        bg: dict, s_pca_thr: float,
                        delta: float = 0.1, sed_type: str = "adaf", alpha_spec: float = 0.9,
                        E_min_eV: float = 13.6, use_halo: bool = True, gamma_cs: float = 1.0,
                        seed_cs_kms: float = 23.0, use_cmb_cool: bool = True,
                        include_compton_drag: bool = False, cap_edd: bool = False,
                        n_r: int = NR_PROD, n_w: int = NW_PROD, n_v: int = NV_PROD,
                        x_min: float = V_XMIN_PROD, x_max: float = V_XMAX_PROD,
                        T_eval_mode: str = "at_rB", save_profiles: bool = False,
                        warm_start_z: bool = True, tol: float = SC_TOL_PROD,
                        n_sub: int = ODE_NSUB_PROD, legacy_unaligned_E: bool = False,
                        eval_final_at_cs_new: bool = True, adaptive_damp: bool = True,
                        max_iter: int = SC_MAX_ITER_PROD,
                        alpha_halo: float = 2.25, z_halo_freeze: float = 0.0,
                        halo_mass_scale: float = 1.0) -> dict:
    M_g = M_ms * M_SUN
    L_edd = eddington_lum(M_g)
    x_v, w_v = build_v_quadrature(n_v, x_min=x_min, x_max=x_max)
    n_z = len(z_sc)
    L_sc = np.zeros(n_z); L_raw_sc = np.zeros(n_z); L_cap_sc = np.zeros(n_z)
    cs_avg = np.zeros(n_z); T_avg = np.zeros(n_z); trap_frac = np.zeros(n_z)
    rB_pr_arr = np.zeros(n_z); rB_cold_arr = np.zeros(n_z); t_ratio_arr = np.zeros(n_z)
    max_ledd = 0.0
    n_unconv_tot = 0
    cs_seed_vec = np.full(n_v, seed_cs_kms)
    for iz, (zz, xx, tt) in enumerate(zip(z_sc, xe_sc, Tb_sc)):
        vr_arr = x_v * v_rms_cgs(zz)
        cs_b = cs_bg(tt, xx, 5.0 / 3.0)
        st = solve_self_consistent_batch(
            M_g, float(zz), float(xx), float(tt), vr_arr,
            delta=delta, use_halo=use_halo, sed_type=sed_type,
            alpha_spec=alpha_spec, E_min_eV=E_min_eV,
            n_r=n_r, n_w=n_w, gamma_cs=gamma_cs,
            seed_cs_kms=(cs_seed_vec if warm_start_z else seed_cs_kms),
            use_cmb_cool=use_cmb_cool, include_compton_drag=include_compton_drag,
            cap_edd=cap_edd, T_eval_mode=T_eval_mode, tol=tol, max_iter=max_iter,
            legacy_unaligned_E=legacy_unaligned_E, eval_final_at_cs_new=eval_final_at_cs_new,
            adaptive_damp=adaptive_damp, alpha_halo=alpha_halo,
            z_halo_freeze=z_halo_freeze, halo_mass_scale=halo_mass_scale,
        )
        if warm_start_z and sed_type == "adaf":
            cs_seed_vec = st["cs_in_kms"].copy()
        n_unconv_tot += st["n_unconv"]
        rB_c = np.array([solve_rB_eff(M_g, float(zz), math.sqrt(float(vr)**2 + cs_b**2), use_halo=use_halo) for vr in vr_arr])
        L_sc[iz] = float(np.sum(w_v * st["L"]))
        L_raw_sc[iz] = float(np.sum(w_v * st["L_raw"]))
        L_cap_sc[iz] = float(np.sum(w_v * st["L_eddcap"]))
        max_ledd = max(max_ledd, L_raw_sc[iz] / L_edd)
        cs_avg[iz] = float(np.sum(w_v * st["cs_in_kms"]))
        T_avg[iz] = float(np.sum(w_v * st["T_eff"]))
        trap_frac[iz] = float(np.sum(w_v * st["trapped"].astype(float)))
        rB_pr_arr[iz] = float(np.sum(w_v * st["r_b_eff"]))
        rB_cold_arr[iz] = float(np.sum(w_v * rB_c))
        t_ratio_arr[iz] = float(np.sum(w_v * st["t_th_over_t_flow"]))

    f_res = solve_f95_for_L_table(M_g, z_sc, L_sc, bg, s_pca_thr, use_pca=True, n_sub=n_sub)
    f_raw = f_res["f95"] if not cap_edd else solve_f95_for_L_table(M_g, z_sc, L_raw_sc, bg, s_pca_thr, use_pca=True, n_sub=n_sub)["f95"]
    f_cap = f_res["f95"] if cap_edd else solve_f95_for_L_table(M_g, z_sc, L_cap_sc, bg, s_pca_thr, use_pca=True, n_sub=n_sub)["f95"]

    z_asc = z_sc[::-1]
    m_300_1100 = (z_sc >= 299.0) & (z_sc <= 1101.0)
    out = {
        "f95": f_res["f95"],
        "f95_raw": f_raw,
        "f95_eddcap": f_cap,
        "max_L_over_Ledd": float(max_ledd),
        "n_unconv_tot": int(n_unconv_tot),
        "cs_in_kms_z300": float(np.interp(300.0, z_asc, cs_avg[::-1])),
        "cs_in_kms_z500": float(np.interp(500.0, z_asc, cs_avg[::-1])),
        "cs_in_kms_z600": float(np.interp(600.0, z_asc, cs_avg[::-1])),
        "cs_in_kms_z1100": float(np.interp(1100.0, z_asc, cs_avg[::-1])),
        "T_eff_z300": float(np.interp(300.0, z_asc, T_avg[::-1])),
        "T_eff_z500": float(np.interp(500.0, z_asc, T_avg[::-1])),
        "T_eff_z600": float(np.interp(600.0, z_asc, T_avg[::-1])),
        "T_eff_z1100": float(np.interp(1100.0, z_asc, T_avg[::-1])),
        "T_eff_min_z300_1100": float(np.min(T_avg[m_300_1100])) if np.any(m_300_1100) else float(np.min(T_avg)),
        "T_eff_max_z300_1100": float(np.max(T_avg[m_300_1100])) if np.any(m_300_1100) else float(np.max(T_avg)),
        "cs_min_z300_1100": float(np.min(cs_avg[m_300_1100])) if np.any(m_300_1100) else float(np.min(cs_avg)),
        "cs_max_z300_1100": float(np.max(cs_avg[m_300_1100])) if np.any(m_300_1100) else float(np.max(cs_avg)),
        "trap_frac_z300": float(np.interp(300.0, z_asc, trap_frac[::-1])),
        "trap_frac_z600": float(np.interp(600.0, z_asc, trap_frac[::-1])),
        "t_th_over_t_flow_z300": float(np.interp(300.0, z_asc, t_ratio_arr[::-1])),
        "t_th_over_t_flow_z500": float(np.interp(500.0, z_asc, t_ratio_arr[::-1])),
        "t_th_over_t_flow_z1100": float(np.interp(1100.0, z_asc, t_ratio_arr[::-1])),
    }
    if save_profiles:
        out["z"] = z_sc.tolist()
        out["L_erg_s"] = L_sc.tolist()
        out["L_raw_erg_s"] = L_raw_sc.tolist()
        out["L_eddcap_erg_s"] = L_cap_sc.tolist()
        out["cs_in_kms"] = cs_avg.tolist()
        out["T_eff_K"] = T_avg.tolist()
        out["trap_frac"] = trap_frac.tolist()
        out["rB_pr_cm"] = rB_pr_arr.tolist()
        out["rB_cold_cm"] = rB_cold_arr.tolist()
        out["t_th_over_t_flow"] = t_ratio_arr.tolist()
    return out


def compute_rom08_comparison(bg: dict) -> dict:
    """
    Reproduce & decompose Ricotti, Ostriker & Mack (2008, ApJ 680, 829;
    arXiv:0709.0524, Sec. IV.2.1 / Eq. 36 & Fig. 5) at z = 500.
    """
    z = 500.0
    Tc = float(T_cmb(z))
    nH = float(n_H_bar(z))
    xe500 = float(np.interp(z, bg["z"][::-1], bg["xe"][::-1]))
    Tb500 = float(np.interp(z, bg["z"][::-1], bg["Tb"][::-1]))
    U_cmb = A_RAD * Tc**4
    cmb_rate = 4.0 * SIGMA_T * U_cmb / (M_E * C_LIGHT)
    t_comp_yr = (1.0 / cmb_rate) / YR_S
    aB_2000 = alpha_B_HI(2000.0)
    t_rec_yr = (1.0 / (nH * aB_2000)) / YR_S
    E_q, w_q = build_energy_quadrature(n_w=160, E_min_eV=13.6)
    sH = sigma_HI_cm2(E_q); sHe2 = sigma_HeII_cm2(E_q)

    rows = {}
    for beta, tag in [(0.5, "beta0.5_ROM08_sph"), (0.9, "alpha0.9_fiducial"), (1.5, "beta1.5_ROM08_disk")]:
        L_E = (E_q**-beta) * np.exp(-E_q / 5e5)
        invE = w_q / (E_q * EV_ERG)
        dE_H = float(np.sum(L_E * invE * sH * (E_q - I_HI)) / np.sum(L_E * invE * sH))
        dE_He2 = float(np.sum(L_E * invE * sHe2 * (E_q - I_HEII)) / np.sum(L_E * invE * sHe2))
        T_rom08_eq36 = Tc * (1.0 + (0.36 / (beta + 2.0)) * ((1.0 + z) / 1000.0)**(-2))
        T_pureH = float(optimize.brentq(
            lambda T: nH * alpha_B_HI(T) * dE_H * EV_ERG - cmb_rate * K_B * (T - Tc), Tc, 5e4
        ))
        T_HHe = float(optimize.brentq(
            lambda T: (nH * alpha_B_HI(T) * dE_H + F_HE * nH * alpha_B_HeIII(T) * dE_He2) * EV_ERG - cmb_rate * K_B * (T - Tc),
            Tc, 5e4
        ))
        eq_u = solve_bubble_equilibrium(
            1000.0 * M_SUN, z, rho_b_bar(z), 1e17, 1e38, sed_type="adaf",
            alpha_spec=beta, E_min_eV=13.6, E_cut_keV=500.0
        )
        st_sc = solve_self_consistent_state(
            1000.0 * M_SUN, z, xe500, Tb500, float(v_rms_cgs(z)),
            alpha_spec=beta, E_min_eV=13.6, include_compton_drag=True, cap_edd=True
        )
        rows[tag] = {
            "beta": beta, "E_min_eV": 13.6,
            "mean_dE_HI_eV": dE_H, "mean_dE_HeII_eV": dE_He2,
            "T_ROM08_Eq36_K": T_rom08_eq36,
            "T_pureH_opt_thin_K": T_pureH,
            "T_HHe_opt_thin_K": T_HHe,
            "T_uniform_1DRT_K": eq_u["T_eff"],
            "T_SC_M1000_vrms_K": st_sc["T_eff"],
            "cs_SC_M1000_vrms_kms": st_sc["cs_in_kms"],
            "T_SC_over_Tcmb": st_sc["T_eff"] / Tc,
        }
    # Also soft-UV cutoff case (E_min = 100 eV, alpha = 0.9)
    eq_u100 = solve_bubble_equilibrium(
        1000.0 * M_SUN, z, rho_b_bar(z), 1e17, 1e38, sed_type="adaf",
        alpha_spec=0.9, E_min_eV=100.0, E_cut_keV=100.0
    )
    st_sc100 = solve_self_consistent_state(
        1000.0 * M_SUN, z, xe500, Tb500, float(v_rms_cgs(z)),
        alpha_spec=0.9, E_min_eV=100.0, include_compton_drag=True, cap_edd=True
    )
    rows["alpha0.9_Emin100eV"] = {
        "beta": 0.9, "E_min_eV": 100.0,
        "T_uniform_1DRT_K": eq_u100["T_eff"],
        "T_SC_M1000_vrms_K": st_sc100["T_eff"],
        "cs_SC_M1000_vrms_kms": st_sc100["cs_in_kms"],
        "T_SC_over_Tcmb": st_sc100["T_eff"] / Tc,
    }
    return {
        "z": z, "T_cmb_K": Tc, "Tb_bg_K": Tb500, "xe_bg": xe500,
        "n_H_bar_cm3": nH, "alpha_B_HI_2000K": aB_2000,
        "t_Comp_yr": t_comp_yr, "t_rec_yr_2000K": t_rec_yr,
        "cases": rows,
    }


def _joint_e100_worker(args: tuple) -> dict:
    M_ms, z_tab, xe_tab, Tb_tab, bg, s_pca_thr, f_fid, f_nh, f_ag_prh = args
    r_h = run_sc_curve_global(
        M_ms, z_tab, xe_tab, Tb_tab, bg, s_pca_thr,
        delta=0.1, sed_type="adaf", alpha_spec=0.9, E_min_eV=100.0,
        use_halo=True, include_compton_drag=True, cap_edd=True, n_v=NV_SENS,
    )
    r_nh = run_sc_curve_global(
        M_ms, z_tab, xe_tab, Tb_tab, bg, s_pca_thr,
        delta=0.1, sed_type="adaf", alpha_spec=0.9, E_min_eV=100.0,
        use_halo=False, include_compton_drag=True, cap_edd=True, n_v=NV_SENS,
    )
    r_e = r_h["f95_eddcap"] / f_fid
    r_n = f_nh / f_fid
    r_j = r_nh["f95_eddcap"] / f_fid
    return {
        "M_Msun": M_ms,
        "f95_fid_drag": f_fid,
        "f95_E100_halo_drag": r_h["f95_eddcap"],
        "f95_nohalo_drag": f_nh,
        "f95_E100_nohalo_drag": r_nh["f95_eddcap"],
        "ratio_E100_drag_to_fid": r_e,
        "ratio_nohalo_drag_to_fid": r_n,
        "ratio_joint_to_fid": r_j,
        "ratio_joint_to_independent_product": r_j / (r_e * r_n),
        "ratio_nohalo_at_E100": r_nh["f95_eddcap"] / r_h["f95_eddcap"],
        "ratio_joint_to_agius_PR_halo": r_nh["f95_eddcap"] / f_ag_prh,
    }


def compute_joint_e100_nohalo_drag(
    z_tab: np.ndarray,
    xe_tab: np.ndarray,
    Tb_tab: np.ndarray,
    bg: dict,
    s_pca_thr: float,
    mass_bench: list[dict],
    cached_disk_drag: dict,
    cached_disk_nohalo_drag: dict,
    workers: int = 1,
    masses: tuple[float, ...] = (30.0, 100.0, 1000.0, 10000.0),
) -> list[dict]:
    """Quantify cross-interaction between E_min=100 eV SED floor and use_halo=False (with drag)."""
    mb_map = {float(m["M_Msun"]): m for m in mass_bench}
    jobs = [
        (M_ms, z_tab, xe_tab, Tb_tab, bg, s_pca_thr,
         cached_disk_drag[M_ms]["f95_eddcap"],
         cached_disk_nohalo_drag[M_ms]["f95_eddcap"],
         mb_map[M_ms]["agius_pr_halo"])
        for M_ms in masses
    ]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            rows = list(ex.map(_joint_e100_worker, jobs))
    else:
        rows = [_joint_e100_worker(j) for j in jobs]
    return rows


def compute_bhl_halo_diagnostic(
    M_grid: list[float],
    z_tab: np.ndarray,
    xe_tab: np.ndarray,
    Tb_tab: np.ndarray,
    bg: dict,
    f_anchor: float,
    d_tau_thr: float,
    s_pca_thr: float,
    mass_bench: list[dict],
    cached_disk_drag: dict,
    cached_disk_nohalo_drag: dict,
    cached_sph: dict,
    d3_table: list[dict],
    workers: int = 1,
) -> dict:
    """
    Reproducible diagnostic decomposing the BHL (2.15x-2.33x) and BHL+halo
    (1.80x-7.18x) validation offsets vs Agius et al. (2024, arXiv:2403.18895)
    and quantifying their implications for our self-consistent mini-halo limits.
    """
    t0 = time.time()
    # 1. Verify solve_rB_eff halo boost factor against Agius+24 Fig. 3 (BHL & PR)
    halo_boost = {"BHL": {}, "PR_cs23": {}, "SC_drag": {}}
    for M_ms in (10.0, 100.0, 1000.0, 10000.0):
        M_g = M_ms * M_SUN
        key = str(int(M_ms))
        bhl_row, pr_row, sc_row = {}, {}, {}
        p_drag = cached_disk_drag[M_ms]
        z_p = np.array(p_drag["z"])
        cs_p = np.array(p_drag["cs_in_kms"])
        for z_t in (1000.0, 300.0, 100.0, 30.0, 15.0):
            xe = float(np.interp(z_t, bg["z"][::-1], bg["xe"][::-1]))
            Tb = float(np.interp(z_t, bg["z"][::-1], bg["Tb"][::-1]))
            vr = float(v_rms_cgs(z_t))
            csb = cs_bg(Tb, xe, 5.0 / 3.0)
            rb_bar = rho_b_bar(z_t)
            md0_b, _ = mdot_bhl(M_g, z_t, rb_bar, vr, csb, 0.01, False)
            mdh_b, _ = mdot_bhl(M_g, z_t, rb_bar, vr, csb, 0.01, True)
            md0_p, *_ = mdot_pr(M_g, z_t, rb_bar, vr, csb, 23.0e5, use_halo=False)
            mdh_p, *_ = mdot_pr(M_g, z_t, rb_bar, vr, csb, 23.0e5, use_halo=True)
            csk_sc = float(np.interp(z_t, z_p[::-1], cs_p[::-1]))
            md0_s, *_ = mdot_pr(M_g, z_t, rb_bar, vr, csb, max(csk_sc * 1e5, 1.05 * csb), use_halo=False, include_compton_drag=True)
            mdh_s, *_ = mdot_pr(M_g, z_t, rb_bar, vr, csb, max(csk_sc * 1e5, 1.05 * csb), use_halo=True, include_compton_drag=True)
            zk = str(int(z_t))
            bhl_row[zk] = mdh_b / md0_b
            pr_row[zk] = mdh_p / md0_p
            sc_row[zk] = mdh_s / md0_s
        halo_boost["BHL"][key] = bhl_row
        halo_boost["PR_cs23"][key] = pr_row
        halo_boost["SC_drag"][key] = sc_row

    # 2. AK17 Eq. (44) equilibrium deposition fraction f_eff_eq(z) = cH / (7 + cH)
    ak17_feff = []
    for z_t in (1000.0, 600.0, 300.0, 200.0, 100.0, 50.0, 30.0, 20.0, 15.0):
        cH = 0.1 * C_LIGHT * SIGMA_T * n_H_bar(z_t) / hubble(z_t)
        ak17_feff.append({"z": z_t, "c_H": float(cH), "f_eff_eq": float(cH / (7.0 + cH))})

    # 3. Single-parameter OTS (constant f_eff) recalibration anchored at PR(1000 Msun)
    L_anc = np.array([mean_luminosity_fixed(1000 * M_SUN, float(zz), float(xx), float(tt), "PR", 23.0, 0.1, False, NV_PROD)
                      for zz, xx, tt in zip(z_tab, xe_tab, Tb_tab)])
    def inj_anc(z, x, T):
        if z < z_tab[-1] or z > z_tab[0]:
            return 0.0
        lz = np.interp(z, z_tab[::-1], np.log10(np.maximum(L_anc[::-1], 1e-40)))
        return f_anchor * (rho_dm_bar(z) / (1000 * M_SUN)) * (10.0**lz)
    rec_ots_anc = solve_recombination(bg["z"], rho_inj_fn=inj_anc, dep_mode="ots_ck04", n_sub=ODE_NSUB_PROD)
    dt_ots_thr, sp_ots_thr = cmb_effective_signal(bg["z"], rec_ots_anc["xe"] - bg["xe"])

    cs_sweep_ots = []
    for csk, pub in ((10.0, 1.20e-6), (23.0, f_anchor), (50.0, 2.49e-2)):
        Lz = np.array([mean_luminosity_fixed(1000 * M_SUN, float(zz), float(xx), float(tt), "PR", csk, 0.1, False, NV_PROD)
                       for zz, xx, tt in zip(z_tab, xe_tab, Tb_tab)])
        fo = solve_f95_for_L_table(1000 * M_SUN, z_tab, Lz, bg, sp_ots_thr, dep_mode="ots_ck04", use_pca=True, n_sub=ODE_NSUB_PROD)["f95"]
        cs_sweep_ots.append({"cs_in_kms": csk, "f95_ots": fo, "f95_agius24": pub, "ratio_to_pub": fo / pub})

    delta_sweep_ots = []
    for dlt, pub in ((0.5, 3.52e-5), (0.1, f_anchor), (0.001, 2.70e-4)):
        Lz = np.array([mean_luminosity_fixed(1000 * M_SUN, float(zz), float(xx), float(tt), "PR", 23.0, dlt, False, NV_PROD)
                       for zz, xx, tt in zip(z_tab, xe_tab, Tb_tab)])
        fo = solve_f95_for_L_table(1000 * M_SUN, z_tab, Lz, bg, sp_ots_thr, dep_mode="ots_ck04", use_pca=True, n_sub=ODE_NSUB_PROD)["f95"]
        delta_sweep_ots.append({"delta": dlt, "f95_ots": fo, "f95_agius24": pub, "ratio_to_pub": fo / pub})

    # Helper for dtau redshift breakdown at a given (L_of_z, f_val, dep_mode)
    def dtau_breakdown(M_g: float, z_g: np.ndarray, L_g: np.ndarray, f_val: float, dep_mode: str) -> dict:
        order = np.argsort(z_g)
        zga = z_g[order]
        lga = np.log10(np.maximum(L_g[order], 1e-40))
        def r_fn(z, x, T):
            if z < zga[0] or z > zga[-1]:
                return 0.0
            return f_val * (rho_dm_bar(z) / M_g) * (10.0**np.interp(z, zga, lga))
        rec = solve_recombination(bg["z"], rho_inj_fn=r_fn, dep_mode=dep_mode, n_sub=ODE_NSUB_PROD)
        z = bg["z"][::-1]
        dx = np.maximum((rec["xe"] - bg["xe"])[::-1], 0.0)
        dtau_dz = C_LIGHT * SIGMA_T * n_H_bar(z) * dx / ((1.0 + z) * hubble(z))
        def seg(a, b):
            m = (z >= a) & (z <= b)
            return float(np.trapezoid(dtau_dz[m], z[m]))
        tot = max(seg(20.0, 1050.0), 1e-30)
        return {
            "d_tau_total": tot,
            "frac_z20_100": seg(20.0, 100.0) / tot,
            "frac_z100_300": seg(100.0, 300.0) / tot,
            "frac_z300_1050": seg(300.0, 1050.0) / tot,
            "Tb_z50_K": float(np.interp(50.0, z, rec["Tb"][::-1])),
        }

    # 4. Mass-by-mass OTS validation, live IGM back-reaction on BHL+halo, and SC mini-halo implications
    x_v64, w_v64 = build_v_quadrature(NV_SENS)
    cs_grid_kms = np.geomspace(0.05, 50.0, 32)
    lcs_grid = np.log10(cs_grid_kms)
    z_asc = z_tab[::-1]

    ots_mass_rows = []
    bhl_halo_decomp = []
    dtau_z_rows = []
    sc_implications = []

    for mb, d3 in zip(mass_bench, d3_table):
        M_ms = mb["M_Msun"]
        M_g = M_ms * M_SUN
        L_edd = eddington_lum(M_g)

        # Static OTS validation across PR, PR_halo, BHL, BHL_halo, AK17_coll (matched N_v = 128)
        L_pr = np.array([mean_luminosity_fixed(M_g, float(zz), float(xx), float(tt), "PR", 23.0, 0.1, False, NV_PROD)
                         for zz, xx, tt in zip(z_tab, xe_tab, Tb_tab)])
        L_prh = np.array([mean_luminosity_fixed(M_g, float(zz), float(xx), float(tt), "PR", 23.0, 0.1, True, NV_PROD)
                          for zz, xx, tt in zip(z_tab, xe_tab, Tb_tab)])
        L_bhl = np.array([mean_luminosity_fixed(M_g, float(zz), float(xx), float(tt), "BHL", 23.0, 0.1, False, NV_PROD)
                          for zz, xx, tt in zip(z_tab, xe_tab, Tb_tab)])
        L_bhlh = np.array([mean_luminosity_fixed(M_g, float(zz), float(xx), float(tt), "BHL", 23.0, 0.1, True, NV_PROD)
                           for zz, xx, tt in zip(z_tab, xe_tab, Tb_tab)])
        L_akc = np.array([mean_luminosity_fixed(M_g, float(zz), float(xx), float(tt), "AK17_coll", 23.0, 0.1, False, NV_PROD)
                          for zz, xx, tt in zip(z_tab, xe_tab, Tb_tab)])

        f_pr_o = solve_f95_for_L_table(M_g, z_tab, L_pr, bg, sp_ots_thr, dep_mode="ots_ck04", use_pca=True, n_sub=ODE_NSUB_PROD)["f95"]
        f_prh_o = solve_f95_for_L_table(M_g, z_tab, L_prh, bg, sp_ots_thr, dep_mode="ots_ck04", use_pca=True, n_sub=ODE_NSUB_PROD)["f95"]
        f_bhl_o = solve_f95_for_L_table(M_g, z_tab, L_bhl, bg, sp_ots_thr, dep_mode="ots_ck04", use_pca=True, n_sub=ODE_NSUB_PROD)["f95"]
        f_bhlh_o_stat = solve_f95_for_L_table(M_g, z_tab, L_bhlh, bg, sp_ots_thr, dep_mode="ots_ck04", use_pca=True, n_sub=ODE_NSUB_PROD)["f95"]
        f_bhlh_ak_tau = solve_f95_for_L_table(M_g, z_tab, L_bhlh, bg, d_tau_thr, dep_mode="ak17_ck04", use_pca=False, n_sub=ODE_NSUB_PROD)["f95"]
        f_akc_o = solve_f95_for_L_table(M_g, z_tab, L_akc, bg, sp_ots_thr, dep_mode="ots_ck04", use_pca=True, n_sub=ODE_NSUB_PROD)["f95"]

        # Live IGM thermal back-reaction table L_BHL_halo(z, cs_b)
        L_tab = np.zeros((len(z_tab), len(cs_grid_kms)))
        for iz, zz in enumerate(z_tab):
            vr_arr = x_v64 * v_rms_cgs(zz)
            rho_b = rho_b_bar(zz)
            for ic, csk in enumerate(cs_grid_kms):
                cs_cgs = float(csk) * 1e5
                tot = 0.0
                for vr, w in zip(vr_arr, w_v64):
                    md, _ = mdot_bhl(M_g, float(zz), rho_b, float(vr), cs_cgs, lam=0.01, use_halo=True)
                    eps = adaf_efficiency(md * C_LIGHT**2 / L_edd, delta=0.1)
                    tot += w * (eps * md * C_LIGHT**2)
                L_tab[iz, ic] = math.log10(max(tot, 1e-40))
        L_asc = L_tab[::-1, :]

        def interp_L_live(z: float, x: float, T: float) -> float:
            if z < z_asc[0] or z > z_asc[-1]:
                return 0.0
            cs_k = cs_bg(T, x, 5.0 / 3.0) / 1e5
            lcs = min(max(math.log10(max(cs_k, 1e-3)), lcs_grid[0]), lcs_grid[-1])
            iz = min(max(int(np.searchsorted(z_asc, z)) - 1, 0), len(z_asc) - 2)
            tz = (z - z_asc[iz]) / (z_asc[iz + 1] - z_asc[iz])
            ic = min(max(int(np.searchsorted(lcs_grid, lcs)) - 1, 0), len(lcs_grid) - 2)
            tc = (lcs - lcs_grid[ic]) / (lcs_grid[ic + 1] - lcs_grid[ic])
            lL = ((1.0 - tz) * (1.0 - tc) * L_asc[iz, ic] + tz * (1.0 - tc) * L_asc[iz + 1, ic]
                  + (1.0 - tz) * tc * L_asc[iz, ic + 1] + tz * tc * L_asc[iz + 1, ic + 1])
            return 10.0**lL

        def solve_live(dep_mode: str, use_pca: bool, thr: float) -> float:
            def ev(f_pbh: float) -> float:
                rec = solve_recombination(
                    bg["z"],
                    rho_inj_fn=lambda z, x, T: f_pbh * (rho_dm_bar(z) / M_g) * interp_L_live(z, x, T),
                    dep_mode=dep_mode, n_sub=ODE_NSUB_PROD,
                )
                return cmb_effective_signal(bg["z"], rec["xe"] - bg["xe"])[1 if use_pca else 0]
            if ev(1.0) < thr:
                return 1.0
            lo, hi = -10.5, 0.0
            for _ in range(18):
                mid = 0.5 * (lo + hi)
                if ev(10.0**mid) > thr:
                    hi = mid
                else:
                    lo = mid
            return float(10.0**(0.5 * (lo + hi)))

        f_bhlh_ak_live_pca = solve_live("ak17_ck04", True, s_pca_thr)
        f_bhlh_ak_live_tau = solve_live("ak17_ck04", False, d_tau_thr)
        f_bhlh_ots_live_pca = solve_live("ots_ck04", True, sp_ots_thr)
        f_bhlh_ots_live_tau = solve_live("ots_ck04", False, dt_ots_thr)

        ag_bh = mb["agius_bhl_halo"]
        ots_mass_rows.append({
            "M_Msun": M_ms,
            "PR_ots": f_pr_o, "PR_ots_ratio": f_pr_o / mb["agius_pr"],
            "PR_halo_ots": f_prh_o, "PR_halo_ots_ratio": f_prh_o / mb["agius_pr_halo"],
            "BHL_ots": f_bhl_o, "BHL_ots_ratio": f_bhl_o / mb["agius_bhl"],
            "AK17_coll_ots": f_akc_o,
            "AK17_coll_ots_ratio": (f_akc_o / mb["agius_conservative_sph"]) if mb["agius_conservative_sph"] else None,
        })
        bhl_halo_decomp.append({
            "M_Msun": M_ms,
            "agius_bhl_halo": ag_bh,
            "ak17_static_pca": mb["BHL_halo"], "ratio_ak17_static_pca": mb["BHL_halo"] / ag_bh,
            "ak17_static_tau": f_bhlh_ak_tau, "ratio_ak17_static_tau": f_bhlh_ak_tau / ag_bh,
            "ak17_live_pca": f_bhlh_ak_live_pca, "ratio_ak17_live_pca": f_bhlh_ak_live_pca / ag_bh,
            "ak17_live_tau": f_bhlh_ak_live_tau, "ratio_ak17_live_tau": f_bhlh_ak_live_tau / ag_bh,
            "ots_static_pca": f_bhlh_o_stat, "ratio_ots_static_pca": f_bhlh_o_stat / ag_bh,
            "ots_live_pca": f_bhlh_ots_live_pca, "ratio_ots_live_pca": f_bhlh_ots_live_pca / ag_bh,
            "ots_live_tau": f_bhlh_ots_live_tau, "ratio_ots_live_tau": f_bhlh_ots_live_tau / ag_bh,
        })

        # SC mini-halo implications: deposition/PCA sensitivity, no-halo comparison, live IGM, r_S/r_B_eff
        p_drag = cached_disk_drag[M_ms]
        p_nh = cached_disk_nohalo_drag[M_ms]
        p_sph = cached_sph[M_ms]
        z_p = np.array(p_drag["z"])
        L_drag = np.array(p_drag["L_erg_s"])
        L_nh = np.array(p_nh["L_erg_s"])

        f_sc_ak_pca = p_drag["f95_eddcap"]
        f_sc_ak_tau = solve_f95_for_L_table(M_g, z_p, L_drag, bg, d_tau_thr, dep_mode="ak17_ck04", use_pca=False, n_sub=ODE_NSUB_PROD)["f95"]
        f_sc_ots_pca = solve_f95_for_L_table(M_g, z_p, L_drag, bg, sp_ots_thr, dep_mode="ots_ck04", use_pca=True, n_sub=ODE_NSUB_PROD)["f95"]
        f_sc_ots_tau = solve_f95_for_L_table(M_g, z_p, L_drag, bg, dt_ots_thr, dep_mode="ots_ck04", use_pca=False, n_sub=ODE_NSUB_PROD)["f95"]
        f_nh_ak_pca = p_nh["f95_eddcap"]
        f_nh_ots_pca = solve_f95_for_L_table(M_g, z_p, L_nh, bg, sp_ots_thr, dep_mode="ots_ck04", use_pca=True, n_sub=ODE_NSUB_PROD)["f95"]

        # Coupled PR_heated_drag under OTS (to quantify low-z deposition bias on coupled headline curve!)
        def eval_coupled_ots(f_pbh: float) -> float:
            Lz = np.zeros(len(z_p))
            for iz, zz in enumerate(z_p):
                rr = disk_formation_ratio(M_g, float(zz), f_pbh, p_drag["rB_pr_cm"][iz], d_ref_pc=0.05)
                w_d = 1.0 / (1.0 + math.exp(-max(min(math.log10(max(rr, 1e-30)) / 0.3, 40.0), -40.0)))
                Lz[iz] = w_d * p_drag["L_eddcap_erg_s"][iz] + (1.0 - w_d) * p_sph["L_eddcap_erg_s"][iz]
            def r_fn(z, x, T):
                if z < z_p[-1] or z > z_p[0]:
                    return 0.0
                lz = np.interp(z, z_p[::-1], np.log10(np.maximum(Lz[::-1], 1e-40)))
                return f_pbh * (rho_dm_bar(z) / M_g) * (10.0**lz)
            rec = solve_recombination(bg["z"], rho_inj_fn=r_fn, dep_mode="ots_ck04", n_sub=ODE_NSUB_PROD)
            return cmb_effective_signal(bg["z"], rec["xe"] - bg["xe"])[1]
        if eval_coupled_ots(1.0) < sp_ots_thr:
            f_coup_ots = 1.0
        else:
            fg = np.linspace(-11.0, 0.0, 45)
            sg = np.array([eval_coupled_ots(10.0**lf) for lf in fg])
            cross = np.where(sg > sp_ots_thr)[0]
            if len(cross) == 0:
                f_coup_ots = 1.0
            else:
                assert cross[0] > 0, f"Coupled OTS floor hit at M={M_ms}"
                lo, hi = fg[cross[0] - 1], fg[cross[0]]
                for _ in range(16):
                    mid = 0.5 * (lo + hi)
                    if eval_coupled_ots(10.0**mid) > sp_ots_thr:
                        hi = mid
                    else:
                        lo = mid
                f_coup_ots = float(10.0**(0.5 * (lo + hi)))

        # Live global IGM back-reaction test on SC_fid_drag
        order_p = np.argsort(z_p)
        zp_a = z_p[order_p]
        lL_a = np.log10(np.maximum(L_drag[order_p], 1e-40))
        rec_sc_h = solve_recombination(
            bg["z"],
            rho_inj_fn=lambda z, x, T: 0.0 if (z < zp_a[0] or z > zp_a[-1]) else f_sc_ak_pca * (rho_dm_bar(z) / M_g) * (10.0**np.interp(z, zp_a, lL_a)),
            dep_mode="ak17_ck04", n_sub=ODE_NSUB_PROD,
        )
        xe_h_p = np.interp(z_p[::-1], rec_sc_h["z"][::-1], rec_sc_h["xe"][::-1])[::-1]
        Tb_h_p = np.interp(z_p[::-1], rec_sc_h["z"][::-1], rec_sc_h["Tb"][::-1])[::-1]
        cs_p_arr = np.array(p_drag["cs_in_kms"])
        L_unpert = np.zeros(len(z_p))
        L_heated = np.zeros(len(z_p))
        for iz, (zz, csk) in enumerate(zip(z_p, cs_p_arr)):
            xe0 = float(np.interp(zz, bg["z"][::-1], bg["xe"][::-1]))
            Tb0 = float(np.interp(zz, bg["z"][::-1], bg["Tb"][::-1]))
            rho_b = rho_b_bar(zz)
            vr_arr = x_v64 * v_rms_cgs(zz)
            for csb, arr in ((cs_bg(Tb0, xe0, 5.0 / 3.0), L_unpert), (cs_bg(Tb_h_p[iz], xe_h_p[iz], 5.0 / 3.0), L_heated)):
                tot = 0.0
                for vr, w in zip(vr_arr, w_v64):
                    md, *_ = mdot_pr(M_g, float(zz), rho_b, float(vr), csb, max(float(csk) * 1e5, 1.05 * csb),
                                     use_halo=True, include_compton_drag=True)
                    eps = adaf_efficiency(md * C_LIGHT**2 / L_edd, delta=0.1)
                    tot += w * min(eps * md * C_LIGHT**2, L_edd)
                arr[iz] = tot
        f_ig0 = solve_f95_for_L_table(M_g, z_p, L_unpert, bg, s_pca_thr, dep_mode="ak17_ck04", use_pca=True, n_sub=ODE_NSUB_PROD)["f95"]
        f_ig1 = solve_f95_for_L_table(M_g, z_p, L_heated, bg, s_pca_thr, dep_mode="ak17_ck04", use_pca=True, n_sub=ODE_NSUB_PROD)["f95"]

        # r_S / r_B_eff self-consistency check at v_rms across z = 30..1000
        rs_rb = {}
        for z_t in (1000.0, 600.0, 300.0, 100.0, 30.0):
            xe0 = float(np.interp(z_t, bg["z"][::-1], bg["xe"][::-1]))
            Tb0 = float(np.interp(z_t, bg["z"][::-1], bg["Tb"][::-1]))
            vr = float(v_rms_cgs(z_t))
            st = solve_self_consistent_state(M_g, z_t, xe0, Tb0, vr, delta=0.1, use_halo=True, include_compton_drag=True, cap_edd=True)
            csb = cs_bg(Tb0, xe0, 5.0 / 3.0)
            _, ri, _, rb, _ = mdot_pr(M_g, z_t, rho_b_bar(z_t), vr, csb, max(st["cs_in_kms"] * 1e5, 1.05 * csb),
                                      use_halo=True, include_compton_drag=True)
            eq = solve_bubble_equilibrium(M_g, z_t, ri, rb, st["L"], sed_type="adaf", alpha_spec=0.9, E_min_eV=13.6)
            rs_rb[str(int(z_t))] = float(eq["r_S_over_rB"])

        dtau_z_rows.append({
            "M_Msun": M_ms,
            "PR": dtau_breakdown(M_g, z_tab, L_pr, mb["PR_cs23"], "ak17_ck04"),
            "PR_halo": dtau_breakdown(M_g, z_tab, L_prh, mb["PR_cs23_halo"], "ak17_ck04"),
            "BHL": dtau_breakdown(M_g, z_tab, L_bhl, mb["BHL"], "ak17_ck04"),
            "BHL_halo_static": dtau_breakdown(M_g, z_tab, L_bhlh, mb["BHL_halo"], "ak17_ck04"),
            "SC_fid_drag": dtau_breakdown(M_g, z_p, L_drag, f_sc_ak_pca, "ak17_ck04"),
            "SC_nohalo_drag": dtau_breakdown(M_g, z_p, L_nh, f_nh_ak_pca, "ak17_ck04"),
        })
        sc_implications.append({
            "M_Msun": M_ms,
            "f95_SC_fid_drag_ak17_pca": f_sc_ak_pca,
            "f95_SC_fid_drag_ak17_tau": f_sc_ak_tau,
            "f95_SC_fid_drag_ots_pca": f_sc_ots_pca,
            "f95_SC_fid_drag_ots_tau": f_sc_ots_tau,
            "ratio_ak17_tau_to_ak17_pca": f_sc_ak_tau / f_sc_ak_pca,
            "ratio_ots_pca_to_ak17_pca": f_sc_ots_pca / f_sc_ak_pca,
            "ratio_ots_tau_to_ak17_pca": f_sc_ots_tau / f_sc_ak_pca,
            "f95_SC_nohalo_drag_ak17_pca": f_nh_ak_pca,
            "f95_SC_nohalo_drag_ots_pca": f_nh_ots_pca,
            "halo_tightening_drag_ak17": f_nh_ak_pca / f_sc_ak_pca,
            "halo_tightening_drag_ots": f_nh_ots_pca / f_sc_ots_pca,
            "f95_coupled_PR_drag_ak17_pca": d3["f95_coupled_PR_heated_drag"],
            "f95_coupled_PR_drag_ots_pca": f_coup_ots,
            "ratio_coupled_ots_to_ak17": f_coup_ots / d3["f95_coupled_PR_heated_drag"],
            "f95_coupled_nohalo_drag_ak17_pca": d3["f95_coupled_PR_heated_nohalo_drag"],
            "coupled_halo_tightening_ak17": d3["f95_coupled_PR_heated_nohalo_drag"] / d3["f95_coupled_PR_heated_drag"],
            "live_igm_backreaction_ratio_SC_drag": f_ig1 / f_ig0,
            "rS_over_rB_eff_vrms": rs_rb,
        })
        print(
            f"  [BHL+halo diag M={M_ms:6.0f}] BHLh(ak_stat={mb['BHL_halo']/ag_bh:.2f}x, ots_live_pca={f_bhlh_ots_live_pca/ag_bh:.2f}x, ots_live_tau={f_bhlh_ots_live_tau/ag_bh:.2f}x) | "
            f"SC_drag(ots/ak={f_sc_ots_pca/f_sc_ak_pca:.2f}x, nohalo/halo={f_nh_ak_pca/f_sc_ak_pca:.2f}x, liveIGM={f_ig1/f_ig0:.4f}, min_rS/rB={min(rs_rb.values()):.1f})",
            flush=True,
        )

    # 5. Exact AK17 Eq.(44) rho_dep/rho_inj contrast on PR(1000) vs BHL(1000),
    #    multi-group redshifting X-ray photoionization+Compton transport,
    #    DM mini-halo profile/freeze sensitivity, and fixed-point tol audit at M=3000.
    M1000_g = 1000.0 * M_SUN
    ak17_pr_vs_bhl = {}
    for mdl in ("PR", "BHL"):
        Lz_m = np.array([mean_luminosity_fixed(M1000_g, float(zz), float(xx), float(tt), mdl, 23.0, 0.1, False, NV_PROD)
                         for zz, xx, tt in zip(z_tab, xe_tab, Tb_tab)])
        zg_a = z_tab[::-1]; lg_a = np.log10(np.maximum(Lz_m[::-1], 1e-40))
        def rfn_m(z, x, T, _zg=zg_a, _lg=lg_a):
            if z < _zg[0] or z > _zg[-1]:
                return 0.0
            return 1e-4 * (rho_dm_bar(z) / M1000_g) * (10.0**np.interp(z, _zg, _lg))
        rec_m = solve_recombination(bg["z"], rho_inj_fn=rfn_m, dep_mode="ak17_ck04", n_sub=ODE_NSUB_PROD)
        ak17_pr_vs_bhl[mdl] = {
            str(int(zt)): float(np.interp(zt, rec_m["z"][::-1], rec_m["rho_dep"][::-1])) / max(rfn_m(zt, 0.0, 0.0), 1e-40)
            for zt in (1000.0, 600.0, 300.0, 200.0, 100.0, 50.0, 30.0)
        }

    # Exact semi-Lagrangian multi-group cosmological X-ray redshifting transport
    # for BHL-like rho_inj ~ (1+z)^3, ADAF spectrum E^-0.9 exp(-E/100 keV)
    def run_xray_transport(E_min_eV_x: float) -> dict:
        la0, la1 = -math.log(1601.0), -math.log(11.0)
        n_t = int(round((la1 - la0) / 0.025))
        d = (la1 - la0) / n_t
        la_g = la0 + np.arange(n_t + 1) * d
        z_g = np.exp(-la_g) - 1.0
        a_g = np.exp(la_g)
        H_g = hubble(z_g)
        nH_g = n_H_bar(z_g)
        xe_g = np.interp(z_g[::-1], bg["z"][::-1], bg["xe"][::-1])[::-1]
        lnE0 = math.log(20.0)
        n_E = int(math.ceil((math.log(1e6) - lnE0) / d)) + 1
        E_eV = np.exp(lnE0 + np.arange(n_E) * d)
        s_HI = sigma_HI_cm2(E_eV)
        s_HeI = sigma_HeI_cm2(E_eV)
        x_kn = E_eV * EV_ERG / (M_E * C_LIGHT**2)
        sigma_kn = SIGMA_T * (
            (1.0 + x_kn) / (x_kn**3) * (2.0 * x_kn * (1.0 + x_kn) / (1.0 + 2.0 * x_kn) - np.log(1.0 + 2.0 * x_kn))
            + np.log(1.0 + 2.0 * x_kn) / (2.0 * x_kn) - (1.0 + 3.0 * x_kn) / ((1.0 + 2.0 * x_kn)**2)
        )
        sigma_comp_E = sigma_kn * (x_kn / (1.0 + 2.5 * x_kn))
        m_sp = E_eV >= E_min_eV_x
        w_spec = np.zeros(n_E)
        w_spec[m_sp] = (E_eV[m_sp]**0.1) * np.exp(-E_eV[m_sp] / 1e5)
        w_spec /= np.sum(w_spec * d)
        u = np.zeros(n_E)
        rd_arr = np.zeros(n_t + 1)
        ri_arr = (1.0 + z_g)**3
        for i in range(n_t + 1):
            H = H_g[i]; nH = nH_g[i]; xe = xe_g[i]; a = a_g[i]; ri = ri_arr[i]
            tau_tot = (C_LIGHT / H) * (nH * (1.0 - xe) * s_HI + F_HE * nH * s_HeI + nH * (1.0 + 2.0 * F_HE) * sigma_comp_E)
            inj_u = (a**3) * (ri / H) * w_spec
            decay = np.exp(-np.minimum(tau_tot * d, 500.0))
            u_after = u * decay + np.where(tau_tot * d > 1e-6, inj_u * (1.0 - decay) / np.maximum(tau_tot, 1e-30), inj_u * d)
            rd_arr[i] = (H / (a**3)) * (float(np.sum(u + inj_u * d - u_after)) + float(u_after[0]))
            u_next = np.zeros(n_E)
            u_next[:-1] = u_after[1:] * math.exp(-d)
            u = u_next
        feff = rd_arr / np.maximum(ri_arr, 1e-30)
        return {str(int(zt)): float(np.interp(zt, z_g[::-1], feff[::-1])) for zt in (1000.0, 600.0, 300.0, 200.0, 100.0, 50.0, 30.0, 20.0)}

    rec_ak_z3 = solve_recombination(bg["z"], rho_inj_fn=lambda z, x, T: (1.0 + z)**3, dep_mode="ak17_ck04", n_sub=ODE_NSUB_PROD)
    feff_ak_z3 = {
        str(int(zt)): float(np.interp(zt, rec_ak_z3["z"][::-1], (rec_ak_z3["rho_dep"] / ((1.0 + rec_ak_z3["z"])**3))[::-1]))
        for zt in (1000.0, 600.0, 300.0, 200.0, 100.0, 50.0, 30.0, 20.0)
    }
    xray_transport = {
        "E_min_5keV_feff": run_xray_transport(5000.0),
        "E_min_100eV_feff": run_xray_transport(100.0),
        "AK17_z3_feff": feff_ak_z3,
    }

    # Apply exact multi-group redshifting X-ray transport to actual PR, PR+halo, BHL, and SC_fid_drag
    # luminosity histories (single-parameter calibrated at PR(1000 Msun))
    la0_x, la1_x = -math.log(1601.0), -math.log(11.0)
    nt_x = int(round((la1_x - la0_x) / 0.025))
    dx_x = (la1_x - la0_x) / nt_x
    la_gx = la0_x + np.arange(nt_x + 1) * dx_x
    z_gx = np.exp(-la_gx) - 1.0
    a_gx = np.exp(la_gx)
    H_gx = hubble(z_gx)
    nH_gx = n_H_bar(z_gx)
    xe_gx = np.interp(z_gx[::-1], bg["z"][::-1], bg["xe"][::-1])[::-1]
    lnE0_x = math.log(20.0)
    nE_x = int(math.ceil((math.log(1e6) - lnE0_x) / dx_x)) + 1
    E_x = np.exp(lnE0_x + np.arange(nE_x) * dx_x)
    sHI_x = sigma_HI_cm2(E_x); sHeI_x = sigma_HeI_cm2(E_x)
    xkn_x = E_x * EV_ERG / (M_E * C_LIGHT**2)
    skn_x = SIGMA_T * (
        (1.0 + xkn_x) / (xkn_x**3) * (2.0 * xkn_x * (1.0 + xkn_x) / (1.0 + 2.0 * xkn_x) - np.log(1.0 + 2.0 * xkn_x))
        + np.log(1.0 + 2.0 * xkn_x) / (2.0 * xkn_x) - (1.0 + 3.0 * xkn_x) / ((1.0 + 2.0 * xkn_x)**2)
    )
    scE_x = skn_x * (xkn_x / (1.0 + 2.5 * xkn_x))
    tau_mat_x = (C_LIGHT / H_gx[:, None]) * (
        (nH_gx * (1.0 - xe_gx))[:, None] * sHI_x[None, :]
        + (F_HE * nH_gx)[:, None] * sHeI_x[None, :]
        + (nH_gx * (1.0 + 2.0 * F_HE))[:, None] * scE_x[None, :]
    )
    dec_mat_x = np.exp(-np.minimum(tau_mat_x * dx_x, 500.0))
    sf_mat_x = np.where(tau_mat_x * dx_x > 1e-6, (1.0 - dec_mat_x) / np.maximum(tau_mat_x, 1e-30), dx_x)

    def _xray_rho_dep1(M_g: float, zg_in: np.ndarray, Lg_in: np.ndarray, E_min_eV_x: float) -> np.ndarray:
        ord_i = np.argsort(zg_in)
        zga = zg_in[ord_i]; lga = np.log10(np.maximum(Lg_in[ord_i], 1e-40))
        msp = E_x >= E_min_eV_x
        wsp = np.zeros(nE_x)
        wsp[msp] = (E_x[msp]**0.1) * np.exp(-E_x[msp] / 1e5)
        wsp /= np.sum(wsp * dx_x)
        u = np.zeros(nE_x)
        rd = np.zeros(nt_x + 1)
        for i in range(nt_x + 1):
            zz = z_gx[i]; H = H_gx[i]; a = a_gx[i]
            ri = (rho_dm_bar(zz) / M_g) * (10.0**np.interp(zz, zga, lga)) if (zga[0] <= zz <= zga[-1]) else 0.0
            inju = (a**3) * (ri / H) * wsp
            ua = u * dec_mat_x[i] + inju * sf_mat_x[i]
            rd[i] = (H / (a**3)) * (float(np.sum(u + inju * dx_x - ua)) + float(ua[0]))
            un = np.zeros(nE_x)
            un[:-1] = ua[1:] * math.exp(-dx_x)
            u = un
        return rd

    def _solve_f95_xray(M_g: float, zg_in: np.ndarray, Lg_in: np.ndarray, thr_x: float, E_min_eV_x: float) -> float:
        rd1 = _xray_rho_dep1(M_g, zg_in, Lg_in, E_min_eV_x)
        za = z_gx[::-1]; lrd = np.log10(np.maximum(rd1[::-1], 1e-60))
        def ev(fp):
            rec = solve_recombination(
                bg["z"],
                rho_inj_fn=lambda z, x, T: 0.0 if (z < za[0] or z > za[-1]) else fp * (10.0**np.interp(z, za, lrd)),
                dep_mode="ots_ck04", n_sub=ODE_NSUB_PROD,
            )
            return cmb_effective_signal(bg["z"], rec["xe"] - bg["xe"])[1]
        if ev(1.0) < thr_x:
            return 1.0
        lo, hi = -11.0, 0.0
        for _ in range(20):
            mid = 0.5 * (lo + hi)
            if ev(10.0**mid) > thr_x:
                hi = mid
            else:
                lo = mid
        return float(10.0**(0.5 * (lo + hi)))

    xray_bounds = {}
    for E_min_x, xtag in ((5000.0, "ADAF_5_1000keV"), (100.0, "ADAF_0p1_1000keV"), (13.6, "ADAF_13p6eV_1MeV")):
        rd1_anc = _xray_rho_dep1(M1000_g, z_tab, L_anc, E_min_x)
        za_a = z_gx[::-1]; lrd_a = np.log10(np.maximum(rd1_anc[::-1], 1e-60))
        rec_ax = solve_recombination(
            bg["z"],
            rho_inj_fn=lambda z, x, T, _za=za_a, _lrd=lrd_a: 0.0 if (z < _za[0] or z > _za[-1]) else f_anchor * (10.0**np.interp(z, _za, _lrd)),
            dep_mode="ots_ck04", n_sub=ODE_NSUB_PROD,
        )
        sp_x = cmb_effective_signal(bg["z"], rec_ax["xe"] - bg["xe"])[1]
        xrows = []
        for mb in mass_bench:
            M_ms = mb["M_Msun"]; M_g = M_ms * M_SUN
            p_d = cached_disk_drag[M_ms]
            L_bhl_x = np.array([mean_luminosity_fixed(M_g, float(zz), float(xx), float(tt), "BHL", 23.0, 0.1, False, NV_SENS)
                                for zz, xx, tt in zip(z_tab, xe_tab, Tb_tab)])
            L_prh_x = np.array([mean_luminosity_fixed(M_g, float(zz), float(xx), float(tt), "PR", 23.0, 0.1, True, NV_SENS)
                                for zz, xx, tt in zip(z_tab, xe_tab, Tb_tab)])
            f_prh_x = _solve_f95_xray(M_g, z_tab, L_prh_x, sp_x, E_min_x)
            f_bhl_x = _solve_f95_xray(M_g, z_tab, L_bhl_x, sp_x, E_min_x)
            f_sc_x = _solve_f95_xray(M_g, np.array(p_d["z"]), np.array(p_d["L_erg_s"]), sp_x, E_min_x)
            xrows.append({
                "M_Msun": M_ms,
                "PR_halo_ratio_to_agius": f_prh_x / mb["agius_pr_halo"],
                "BHL_ratio_to_agius": f_bhl_x / mb["agius_bhl"],
                "f95_SC_fid_drag_xray": f_sc_x,
                "SC_drag_ratio_xray_to_ak17": f_sc_x / p_d["f95_eddcap"],
            })
        xray_bounds[xtag] = {"s_pca_thresh": float(sp_x), "rows": xrows}
    xray_transport["calibrated_bounds_by_spectrum"] = xray_bounds

    # DM mini-halo profile sensitivity across all 7 masses (fixed converged cs_in(z) profile)
    # + exact self-consistent re-iteration verification at M = 10^3 Msun!
    halo_prof_rows = []
    for mb in mass_bench:
        M_ms = mb["M_Msun"]
        M_g = M_ms * M_SUN
        L_edd = eddington_lum(M_g)
        p_drag = cached_disk_drag[M_ms]
        z_p = np.array(p_drag["z"])
        cs_p_arr = np.array(p_drag["cs_in_kms"])
        f_vals = {}
        for tag, ah, zf, ms in (
            ("alpha_2.25", 2.25, 0.0, 1.0),
            ("alpha_2.00", 2.00, 0.0, 1.0),
            ("alpha_1.50", 1.50, 0.0, 1.0),
            ("z_freeze_100", 2.25, 100.0, 1.0),
            ("half_Mh", 2.25, 0.0, 0.5),
        ):
            Lz_h = np.zeros(len(z_p))
            for iz, (zz, csk) in enumerate(zip(z_p, cs_p_arr)):
                xe0 = float(np.interp(zz, bg["z"][::-1], bg["xe"][::-1]))
                Tb0 = float(np.interp(zz, bg["z"][::-1], bg["Tb"][::-1]))
                csb = cs_bg(Tb0, xe0, 5.0 / 3.0)
                rho_b = rho_b_bar(zz)
                vr_arr = x_v64 * v_rms_cgs(zz)
                tot = 0.0
                for vr, w in zip(vr_arr, w_v64):
                    md, *_ = mdot_pr(M_g, float(zz), rho_b, float(vr), csb, max(float(csk) * 1e5, 1.05 * csb),
                                     use_halo=True, include_compton_drag=True,
                                     alpha_halo=ah, z_halo_freeze=zf, halo_mass_scale=ms)
                    eps = adaf_efficiency(md * C_LIGHT**2 / L_edd, delta=0.1)
                    tot += w * min(eps * md * C_LIGHT**2, L_edd)
                Lz_h[iz] = tot
            f_vals[tag] = solve_f95_for_L_table(M_g, z_p, Lz_h, bg, s_pca_thr, dep_mode="ak17_ck04", use_pca=True, n_sub=ODE_NSUB_PROD)["f95"]
        f_base = f_vals["alpha_2.25"]
        # Also z_freeze=100 contrast on BHL+halo (static AK17 PCA)
        Lz_bhl_zf = np.zeros(len(z_tab))
        for iz, (zz, xx, tt) in enumerate(zip(z_tab, xe_tab, Tb_tab)):
            csb = cs_bg(tt, xx, 5.0 / 3.0); rho_b = rho_b_bar(zz); vr_arr = x_v64 * v_rms_cgs(zz)
            tot = 0.0
            for vr, w in zip(vr_arr, w_v64):
                veff = math.sqrt(float(vr)**2 + csb**2)
                rb = solve_rB_eff(M_g, float(zz), veff, use_halo=True, alpha_halo=2.25, z_halo_freeze=100.0)
                md = 4.0 * math.pi * 0.01 * rho_b * veff * rb * rb
                eps = adaf_efficiency(md * C_LIGHT**2 / L_edd, delta=0.1)
                tot += w * (eps * md * C_LIGHT**2)
            Lz_bhl_zf[iz] = tot
        f_bhl_zf = solve_f95_for_L_table(M_g, z_tab, Lz_bhl_zf, bg, s_pca_thr, dep_mode="ak17_ck04", use_pca=True, n_sub=ODE_NSUB_PROD)["f95"]
        halo_prof_rows.append({
            "M_Msun": M_ms,
            "ratio_alpha_2.00": f_vals["alpha_2.00"] / f_base,
            "ratio_alpha_1.50": f_vals["alpha_1.50"] / f_base,
            "ratio_z_freeze_100": f_vals["z_freeze_100"] / f_base,
            "ratio_half_Mh": f_vals["half_Mh"] / f_base,
            "bhl_halo_z_freeze_100_ratio": f_bhl_zf / mb["BHL_halo"],
        })

    # Exact coupled self-consistent re-iteration verification at M = 1000 Msun (N_v = 64)
    sc_halo_exact_1000 = {}
    f_sc1000_ref = cached_disk_drag[1000.0]["f95_eddcap"]
    for tag, ah, zf, ms in (
        ("alpha_2.00", 2.00, 0.0, 1.0),
        ("alpha_1.50", 1.50, 0.0, 1.0),
        ("z_freeze_100", 2.25, 100.0, 1.0),
        ("half_Mh", 2.25, 0.0, 0.5),
    ):
        r_ex = run_sc_curve_global(
            1000.0, z_tab, xe_tab, Tb_tab, bg, s_pca_thr,
            delta=0.1, sed_type="adaf", alpha_spec=0.9, E_min_eV=13.6,
            use_halo=True, include_compton_drag=True, cap_edd=True, n_v=NV_SENS,
            alpha_halo=ah, z_halo_freeze=zf, halo_mass_scale=ms,
        )
        sc_halo_exact_1000[tag] = {
            "f95_exact_SC": r_ex["f95_eddcap"],
            "ratio_to_fid_drag": r_ex["f95_eddcap"] / f_sc1000_ref,
            "cs300_kms": r_ex["cs_in_kms_z300"],
        }

    # Fixed-point iteration tolerance audit at worst-case M = 3000 Msun (tol=1e-4, max_iter=60 vs production)
    r3000_tight = run_sc_curve_global(
        3000.0, z_tab, xe_tab, Tb_tab, bg, s_pca_thr,
        delta=0.1, sed_type="adaf", alpha_spec=0.9, E_min_eV=13.6,
        use_halo=True, include_compton_drag=True, cap_edd=True, n_v=NV_PROD,
        tol=1e-4, max_iter=60,
    )
    f3000_prod = cached_disk_drag[3000.0]["f95_eddcap"]
    tol_check_3000 = {
        "f95_prod_tol1e3_max20": f3000_prod,
        "f95_tight_tol1e4_max60": r3000_tight["f95_eddcap"],
        "rel_diff_pct": abs(r3000_tight["f95_eddcap"] - f3000_prod) / f3000_prod * 100.0,
        "n_unconv_tight": r3000_tight["n_unconv_tot"],
    }
    print(f"  [Halo profile M=1000 exact SC] a2.0={sc_halo_exact_1000['alpha_2.00']['ratio_to_fid_drag']:.2f}x, a1.5={sc_halo_exact_1000['alpha_1.50']['ratio_to_fid_drag']:.2f}x, zf100={sc_halo_exact_1000['z_freeze_100']['ratio_to_fid_drag']:.3f}x, 0.5Mh={sc_halo_exact_1000['half_Mh']['ratio_to_fid_drag']:.2f}x | M=3000 tol audit={tol_check_3000['rel_diff_pct']:.4f}%", flush=True)

    # Joint E_min=100 eV + use_halo=False + drag cross-interaction check (N_v = 64)
    joint_e100_nh = compute_joint_e100_nohalo_drag(
        z_tab, xe_tab, Tb_tab, bg, s_pca_thr, mass_bench,
        cached_disk_drag, cached_disk_nohalo_drag, workers=workers,
    )
    print(f"  [Joint E100+nohalo+drag] M=30..1e4 joint/fid = {[round(r['ratio_joint_to_fid'], 2) for r in joint_e100_nh]}, joint/prod = {[round(r['ratio_joint_to_independent_product'], 2) for r in joint_e100_nh]}", flush=True)

    print(f"  BHL+halo & mini-halo diagnostic finished in {time.time()-t0:.1f}s", flush=True)
    return {
        "halo_boost_check_vrms": halo_boost,
        "ak17_feff_vs_z": ak17_feff,
        "ak17_pr_vs_bhl_feff": ak17_pr_vs_bhl,
        "xray_redshifting_transport": xray_transport,
        "ots_calibration": {
            "d_tau_dark_thresh_ots": dt_ots_thr,
            "s_pca_thresh_ots": sp_ots_thr,
            "cs_sweep_ots": cs_sweep_ots,
            "delta_sweep_ots": delta_sweep_ots,
            "mass_curves_ots": ots_mass_rows,
        },
        "bhl_halo_decomposition": bhl_halo_decomp,
        "dtau_redshift_breakdown": dtau_z_rows,
        "sc_minihalo_implications": sc_implications,
        "halo_profile_sensitivity": halo_prof_rows,
        "sc_halo_profile_exact_M1000": sc_halo_exact_1000,
        "fixed_point_tol_check_M3000": tol_check_3000,
        "joint_E100_nohalo_drag": joint_e100_nh,
    }


def _solve_one_mass(args: tuple) -> dict:
    M_ms, z_sc, xe_sc, Tb_sc, bg, s_pca_thr = args
    t_m = time.time()
    def rc(**kw):
        return run_sc_curve_global(M_ms, z_sc, xe_sc, Tb_sc, bg, s_pca_thr, **kw)

    # Headline curves (fid_raw, fid_drag, sph_brem) run at full N_z=48, N_v=128
    # (exact match to calibration grid); secondary sensitivity brackets run at
    # N_z=48, N_v=64 (<0.6% vs N_v=128, verified in convergence_tables.json).
    sc_fid_raw = rc(delta=0.1, sed_type="adaf", alpha_spec=0.9, E_min_eV=13.6,
                    use_halo=True, gamma_cs=1.0, seed_cs_kms=23.0, use_cmb_cool=True,
                    include_compton_drag=False, cap_edd=False, n_v=NV_PROD, warm_start_z=True, save_profiles=True)
    sc_fid_drag = rc(delta=0.1, sed_type="adaf", alpha_spec=0.9, E_min_eV=13.6,
                     use_halo=True, gamma_cs=1.0, seed_cs_kms=23.0, use_cmb_cool=True,
                     include_compton_drag=True, cap_edd=True, n_v=NV_PROD, warm_start_z=True, save_profiles=True)
    sc_nohalo_drag = rc(delta=0.1, sed_type="adaf", alpha_spec=0.9, E_min_eV=13.6,
                        use_halo=False, gamma_cs=1.0, seed_cs_kms=23.0, use_cmb_cool=True,
                        include_compton_drag=True, cap_edd=True, n_v=NV_PROD, warm_start_z=True, save_profiles=True)
    sc_cold_seed = rc(delta=0.1, sed_type="adaf", alpha_spec=0.9, E_min_eV=13.6,
                      use_halo=True, gamma_cs=1.0, seed_cs_kms=3.0, use_cmb_cool=True,
                      cap_edd=False, n_v=NV_SENS, warm_start_z=False)
    sc_d05 = rc(delta=0.5, sed_type="adaf", alpha_spec=0.9, E_min_eV=13.6, use_halo=True, gamma_cs=1.0, cap_edd=True, n_v=NV_SENS, warm_start_z=True)
    sc_d001 = rc(delta=0.001, sed_type="adaf", alpha_spec=0.9, E_min_eV=13.6, use_halo=True, gamma_cs=1.0, cap_edd=True, n_v=NV_SENS, warm_start_z=True)
    sc_soft = rc(delta=0.1, sed_type="adaf", alpha_spec=1.2, E_min_eV=13.6, use_halo=True, gamma_cs=1.0, cap_edd=True, n_v=NV_SENS, warm_start_z=True)
    sc_e100_a09 = rc(delta=0.1, sed_type="adaf", alpha_spec=0.9, E_min_eV=100.0, use_halo=True, gamma_cs=1.0, cap_edd=True, n_v=NV_SENS, warm_start_z=True)
    sc_hard = rc(delta=0.1, sed_type="adaf", alpha_spec=0.6, E_min_eV=100.0, use_halo=True, gamma_cs=1.0, cap_edd=True, n_v=NV_SENS, warm_start_z=True)
    sc_g53 = rc(delta=0.1, sed_type="adaf", alpha_spec=0.9, E_min_eV=13.6, use_halo=True, gamma_cs=5.0 / 3.0, cap_edd=True, n_v=NV_SENS, warm_start_z=True)
    sc_nocmb = rc(delta=0.1, sed_type="adaf", alpha_spec=0.9, E_min_eV=13.6, use_halo=True, gamma_cs=1.0, use_cmb_cool=False, cap_edd=True, n_v=NV_SENS, warm_start_z=True)
    sc_sph = rc(sed_type="brem", use_halo=True, gamma_cs=1.0, cap_edd=True, n_v=NV_PROD, warm_start_z=False, save_profiles=True)
    sc_vol = rc(delta=0.1, sed_type="adaf", alpha_spec=0.9, E_min_eV=13.6, use_halo=True, gamma_cs=1.0, T_eval_mode="vol_avg", cap_edd=True, n_v=NV_SENS, warm_start_z=True)

    f_fid = sc_fid_raw["f95_eddcap"]
    z_arr = np.array(sc_fid_raw["z"])
    i300 = int(np.argmin(np.abs(z_arr - 300.0)))
    i600 = int(np.argmin(np.abs(z_arr - 600.0)))
    row = {
        "M_Msun": M_ms,
        "f95_SC_fid_hot": sc_fid_raw["f95_eddcap"],
        "f95_SC_fid_hot_raw": sc_fid_raw["f95_raw"],
        "f95_SC_fid_drag_eddcap": sc_fid_drag["f95_eddcap"],
        "f95_SC_fid_drag_raw": sc_fid_drag["f95_raw"],
        "f95_SC_nohalo_drag_eddcap": sc_nohalo_drag["f95_eddcap"],
        "f95_SC_nohalo_drag_raw": sc_nohalo_drag["f95_raw"],
        "halo_tightening_factor_drag": sc_nohalo_drag["f95_eddcap"] / sc_fid_drag["f95_eddcap"],
        "cs_kms_z300_nohalo_drag": sc_nohalo_drag["cs_in_kms_z300"],
        "T_eff_z500_nohalo_drag": sc_nohalo_drag["T_eff_z500"],
        "max_L_over_Ledd_fid": sc_fid_raw["max_L_over_Ledd"],
        "max_L_over_Ledd_drag": sc_fid_drag["max_L_over_Ledd"],
        "f95_SC_fid_coldseed": sc_cold_seed["f95_eddcap"],
        "f95_SC_fid_coldseed_raw": sc_cold_seed["f95_raw"],
        "f95_SC_delta05": sc_d05["f95_eddcap"],
        "f95_SC_delta05_raw": sc_d05["f95_raw"],
        "f95_SC_delta001": sc_d001["f95_eddcap"],
        "f95_SC_delta001_raw": sc_d001["f95_raw"],
        "f95_SC_soft_a12": sc_soft["f95_eddcap"],
        "f95_SC_a09_E100": sc_e100_a09["f95_eddcap"],
        "f95_SC_hard_a06_100eV": sc_hard["f95_eddcap"],
        "f95_SC_gamma53": sc_g53["f95_eddcap"],
        "f95_SC_noCMBcool": sc_nocmb["f95_eddcap"],
        "f95_SC_volavg": sc_vol["f95_eddcap"],
        "f95_SC_PR_sph_brem": sc_sph["f95_eddcap"],
        "cs_kms_z300": sc_fid_raw["cs_in_kms_z300"],
        "cs_kms_z500": sc_fid_raw["cs_in_kms_z500"],
        "cs_kms_z600": sc_fid_raw["cs_in_kms_z600"],
        "cs_kms_z1100": sc_fid_raw["cs_in_kms_z1100"],
        "T_eff_z300": sc_fid_raw["T_eff_z300"],
        "T_eff_z500": sc_fid_raw["T_eff_z500"],
        "T_eff_z600": sc_fid_raw["T_eff_z600"],
        "T_eff_z1100": sc_fid_raw["T_eff_z1100"],
        "T_eff_min_z300_1100": sc_fid_raw["T_eff_min_z300_1100"],
        "T_eff_max_z300_1100": sc_fid_raw["T_eff_max_z300_1100"],
        "cs_min_z300_1100": sc_fid_raw["cs_min_z300_1100"],
        "cs_max_z300_1100": sc_fid_raw["cs_max_z300_1100"],
        "cs_kms_z300_drag": sc_fid_drag["cs_in_kms_z300"],
        "T_eff_z300_drag": sc_fid_drag["T_eff_z300"],
        "T_eff_z500_drag": sc_fid_drag["T_eff_z500"],
        "cs_kms_z300_a09_E100": sc_e100_a09["cs_in_kms_z300"],
        "T_eff_z300_a09_E100": sc_e100_a09["T_eff_z300"],
        "cs_kms_z500_a09_E100": sc_e100_a09["cs_in_kms_z500"],
        "T_eff_z500_a09_E100": sc_e100_a09["T_eff_z500"],
        "cs_kms_z600_a09_E100": sc_e100_a09["cs_in_kms_z600"],
        "T_eff_z600_a09_E100": sc_e100_a09["T_eff_z600"],
        "trap_frac_z300": sc_fid_raw["trap_frac_z300"],
        "trap_frac_z600": sc_fid_raw["trap_frac_z600"],
        "trap_frac_z300_drag": sc_fid_drag["trap_frac_z300"],
        "trap_frac_z300_a09_E100": sc_e100_a09["trap_frac_z300"],
        "t_th_over_t_flow_z300": sc_fid_raw["t_th_over_t_flow_z300"],
        "t_th_over_t_flow_z500": sc_fid_raw["t_th_over_t_flow_z500"],
        "t_th_over_t_flow_z1100": sc_fid_raw["t_th_over_t_flow_z1100"],
        "disk_rcirc_risco_cold_z300": disk_formation_ratio(M_ms * M_SUN, 300.0, f_fid, sc_fid_raw["rB_cold_cm"][i300], 0.05),
        "disk_rcirc_risco_PR_z300": disk_formation_ratio(M_ms * M_SUN, 300.0, f_fid, sc_fid_raw["rB_pr_cm"][i300], 0.05),
        "disk_rcirc_risco_cold_z600": disk_formation_ratio(M_ms * M_SUN, 600.0, f_fid, sc_fid_raw["rB_cold_cm"][i600], 0.05),
        "disk_rcirc_risco_PR_z600": disk_formation_ratio(M_ms * M_SUN, 600.0, f_fid, sc_fid_raw["rB_pr_cm"][i600], 0.05),
        "disk_rcirc_risco_PR_z300_d0914": disk_formation_ratio(M_ms * M_SUN, 300.0, f_fid, sc_fid_raw["rB_pr_cm"][i300], 0.09144),
        "cs_kms_z300_sph": sc_sph["cs_in_kms_z300"],
        "trap_frac_z300_sph": sc_sph["trap_frac_z300"],
        "trap_frac_z600_sph": sc_sph["trap_frac_z600"],
        "max_L_over_Ledd_sph": sc_sph["max_L_over_Ledd"],
        "n_unconv_fid_raw": sc_fid_raw["n_unconv_tot"],
        "n_unconv_fid_drag": sc_fid_drag["n_unconv_tot"],
    }
    edd_entry = {
        "max_L_over_Ledd_nodrag": sc_fid_raw["max_L_over_Ledd"],
        "f95_raw_profile_nodrag": sc_fid_raw["f95_raw"],
        "f95_eddcap_profile_nodrag": sc_fid_raw["f95_eddcap"],
        "max_L_over_Ledd_drag": sc_fid_drag["max_L_over_Ledd"],
        "f95_raw_profile_drag": sc_fid_drag["f95_raw"],
        "f95_eddcap_profile_drag": sc_fid_drag["f95_eddcap"],
        "drag_relax_factor_eddcap": sc_fid_drag["f95_eddcap"] / sc_fid_raw["f95_eddcap"],
    }
    print(
        f"  [done M={M_ms:6.0f} in {time.time()-t_m:.1f}s] "
        f"fid_cap={row['f95_SC_fid_hot']:.3e} (raw={row['f95_SC_fid_hot_raw']:.3e}, L/Ledd={row['max_L_over_Ledd_fid']:.3f}) | "
        f"drag_cap={row['f95_SC_fid_drag_eddcap']:.3e} | nohalo_drag={row['f95_SC_nohalo_drag_eddcap']:.3e} ({row['halo_tightening_factor_drag']:.2f}x) | "
        f"E100={row['f95_SC_a09_E100']:.3e} | sph={row['f95_SC_PR_sph_brem']:.3e} | T500={row['T_eff_z500']:.0f}K",
        flush=True,
    )
    return {
        "M_ms": M_ms, "row": row, "edd": edd_entry,
        "disk": sc_fid_raw, "disk_drag": sc_fid_drag,
        "disk_nohalo_drag": sc_nohalo_drag, "sph": sc_sph,
    }


def _conv_nr_single_worker(args: tuple) -> dict:
    nr, nw, M_ms, z_sc, xe_sc, Tb_sc, bg, s_pca_thr = args
    r = run_sc_curve_global(M_ms, z_sc, xe_sc, Tb_sc, bg, s_pca_thr, n_r=nr, n_w=nw, n_v=NV_PROD, cap_edd=True, include_compton_drag=True)
    return {"N_r": nr, "N_w": nw, "M_Msun": M_ms, "f95_drag": r["f95"], "cs300": r["cs_in_kms_z300"]}


def _conv_nv_worker(args: tuple) -> dict:
    nv, z_sc, xe_sc, Tb_sc, bg, s_pca_thr = args
    r1000 = run_sc_curve_global(1000.0, z_sc, xe_sc, Tb_sc, bg, s_pca_thr, n_r=NR_PROD, n_w=NW_PROD, n_v=nv, cap_edd=True, include_compton_drag=True)
    sph_vals = {}
    for M_s in (300.0, 1000.0, 3000.0, 10000.0):
        rs = run_sc_curve_global(M_s, z_sc, xe_sc, Tb_sc, bg, s_pca_thr, sed_type="brem", n_v=nv, cap_edd=True, warm_start_z=False)
        sph_vals[f"M{int(M_s)}"] = rs["f95"]
    return {
        "N_v": nv,
        "f95_1000_drag": r1000["f95"],
        "cs300_1000": r1000["cs_in_kms_z300"],
        "f95_sph_brem": sph_vals,
    }


def _conv_nz_worker(args: tuple) -> dict:
    nz, zmin, zmax, bg, s_pca_thr = args
    zt = np.geomspace(zmax, zmin, nz)
    xt = np.interp(zt[::-1], bg["z"][::-1], bg["xe"][::-1])[::-1]
    tt = np.interp(zt[::-1], bg["z"][::-1], bg["Tb"][::-1])[::-1]
    Lz = np.array([mean_luminosity_fixed(1000 * M_SUN, float(zz), float(xx), float(tt_), "PR", 23.0, 0.1, False, NV_PROD)
                   for zz, xx, tt_ in zip(zt, xt, tt)])
    rf_pr = solve_f95_for_L_table(1000 * M_SUN, zt, Lz, bg, s_pca_thr, use_pca=True)
    r_drag = run_sc_curve_global(1000.0, zt, xt, tt, bg, s_pca_thr, n_r=NR_PROD, n_w=NW_PROD, n_v=NV_PROD, cap_edd=True, include_compton_drag=True)
    r_sph = run_sc_curve_global(1000.0, zt, xt, tt, bg, s_pca_thr, sed_type="brem", n_v=NV_PROD, cap_edd=True, warm_start_z=False)
    return {
        "N_z": nz, "z_range": [zmin, zmax],
        "f95_1000_PR23": rf_pr["f95"],
        "f95_1000_SC_drag": r_drag["f95"],
        "f95_1000_SC_sph": r_sph["f95"],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--diagnostic-only", action="store_true",
                        help="Re-run only Step 7 (bhl_halo_diagnostic.json) from existing Steps 1-6 outputs in results/.")
    args = parser.parse_args()
    workers = max(1, args.workers)
    t0 = time.time()
    print(f"=== PC-007598 Coupled Park-Ricotti Feedback Solver (workers={workers}, numba={HAS_NUMBA}) ===", flush=True)
    print(f"Production grid: z in [{Z_MIN_PROD:g}, {Z_MAX_PROD:g}], N_z={NZ_PROD}, N_v={NV_PROD} (x in [{V_XMIN_PROD:g}, {V_XMAX_PROD:g}]), N_r={NR_PROD}, N_w={NW_PROD} (GL-aligned), n_sub={ODE_NSUB_PROD}, tol={SC_TOL_PROD}", flush=True)

    # 1. Unperturbed recombination baseline
    z_ode = np.geomspace(1601.0, 11.0, 180) - 1.0  # descending 1600 -> 10
    bg = solve_recombination(z_ode, n_sub=ODE_NSUB_PROD)
    z_tab = np.geomspace(Z_MAX_PROD, Z_MIN_PROD, NZ_PROD)
    xe_tab = np.interp(z_tab[::-1], bg["z"][::-1], bg["xe"][::-1])[::-1]
    Tb_tab = np.interp(z_tab[::-1], bg["z"][::-1], bg["Tb"][::-1])[::-1]
    M_grid = [10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0]

    if args.diagnostic_only:
        print("\n[--diagnostic-only] Loading Steps 1-6 outputs from results/ and running Step 7:", flush=True)
        cal_in = json.loads((OUT / "calibration_and_blind_val.json").read_text())
        sc_in = json.loads((OUT / "self_consistent_results.json").read_text())
        d3_in = json.loads((OUT / "coupled_disk_transition.json").read_text())
        profs_drag_in = json.loads((OUT / "self_consistent_profiles_drag.json").read_text())
        f_anchor = cal_in["anchor_M1000_PR23_f95"]
        d_tau_thr = cal_in["d_tau_dark_thresh"]
        s_pca_thr = cal_in["s_pca_thresh"]
        mass_bench = cal_in["mass_curves"]
        cached_disk_drag = {}
        for sr in sc_in:
            M_ms = sr["M_Msun"]
            p = dict(profs_drag_in[f"M{int(M_ms)}"])
            p["L_eddcap_erg_s"] = p["L_erg_s"]
            p["f95_eddcap"] = sr["f95_SC_fid_drag_eddcap"]
            cached_disk_drag[M_ms] = p
        p_nh_path = OUT / "self_consistent_profiles_nohalo_drag.json"
        if p_nh_path.is_file():
            profs_nh_in = json.loads(p_nh_path.read_text())
            cached_disk_nohalo_drag = {}
            for sr in sc_in:
                M_ms = sr["M_Msun"]
                p = dict(profs_nh_in[f"M{int(M_ms)}"])
                p["L_eddcap_erg_s"] = p["L_erg_s"]
                p["f95_eddcap"] = sr["f95_SC_nohalo_drag_eddcap"]
                cached_disk_nohalo_drag[M_ms] = p
        else:
            print("  Computing self_consistent_profiles_nohalo_drag.json (N_v=128)...", flush=True)
            cached_disk_nohalo_drag = {}
            for M_ms in M_grid:
                r_nh = run_sc_curve_global(
                    M_ms, z_tab, xe_tab, Tb_tab, bg, s_pca_thr,
                    delta=0.1, sed_type="adaf", alpha_spec=0.9, E_min_eV=13.6,
                    use_halo=False, gamma_cs=1.0, seed_cs_kms=23.0, use_cmb_cool=True,
                    include_compton_drag=True, cap_edd=True, n_v=NV_PROD, warm_start_z=True, save_profiles=True,
                )
                cached_disk_nohalo_drag[M_ms] = r_nh
            profiles_save_nh = {
                f"M{int(M_ms)}": {k: cached_disk_nohalo_drag[M_ms][k] for k in ["z", "L_erg_s", "cs_in_kms", "T_eff_K", "trap_frac", "rB_pr_cm", "rB_cold_cm", "t_th_over_t_flow"]}
                for M_ms in M_grid
            }
            p_nh_path.write_text(json.dumps(profiles_save_nh, indent=2))
        cached_sph = {}
        for M_ms in M_grid:
            M_g = M_ms * M_SUN
            L_sph = np.array([mean_luminosity_fixed(M_g, float(zz), float(xx), float(tt), "AK17_coll", 23.0, 0.1, False, NV_PROD)
                              for zz, xx, tt in zip(z_tab, xe_tab, Tb_tab)])
            cached_sph[M_ms] = {"L_eddcap_erg_s": np.minimum(L_sph, eddington_lum(M_g)).tolist()}
        bhl_diag = compute_bhl_halo_diagnostic(
            M_grid, z_tab, xe_tab, Tb_tab, bg, f_anchor, d_tau_thr, s_pca_thr,
            mass_bench, cached_disk_drag, cached_disk_nohalo_drag, cached_sph, d3_in,
            workers=workers,
        )
        (OUT / "bhl_halo_diagnostic.json").write_text(json.dumps(bhl_diag, indent=2))
        print(f"\nDONE (--diagnostic-only) in {time.time() - t0:.1f} s!", flush=True)
        return

    idx_check = {z_t: int(np.argmin(np.abs(bg["z"] - z_t))) for z_t in [1100, 600, 300, 100, 30]}
    bg_check = {str(k): {"xe": float(bg["xe"][i]), "Tb": float(bg["Tb"][i]), "Tcmb": float(T_cmb(bg["z"][i]))} for k, i in idx_check.items()}
    print("\n[1] Standard Peebles Recombination Check (n_sub=%d):" % ODE_NSUB_PROD)
    for k, v in bg_check.items():
        print(f"  z={k:>4s}: X_e={v['xe']:.4e}, T_b={v['Tb']:.1f} K, T_cmb={v['Tcmb']:.1f} K")

    # 2. Limiting-case tests + Ricotti, Ostriker & Mack (2008, arXiv:0709.0524) Sec. IV.2.1 comparison
    print("\n[2] Limiting-Case Tests & ROM08 (arXiv:0709.0524, Sec. IV.2.1) Comparison:", flush=True)
    lim = {}
    _, L_ion, eps_ion, T_ion = ak17_spherical(100 * M_SUN, 100.0, 1.0, 270.0, 0.0, mode="photoionization")
    _, L_neu, eps_neu, T_neu = ak17_spherical(100 * M_SUN, 100.0, 2e-4, 20.0, 0.0, mode="collisional")
    lim["AK17_T_S_ionized_K"] = T_ion
    lim["AK17_T_S_neutral_K"] = T_neu
    print(f"  AK17 T_S (ionized, v=0): {T_ion:.3e} K [paper ~7e10 K]; (neutral, v=0): {T_neu:.3e} K [paper ~2.5e9 K]")

    eq0 = solve_bubble_equilibrium(100 * M_SUN, 300.0, 1e-21, 1e16, 0.0)
    eq_cmb = solve_bubble_equilibrium(100 * M_SUN, 1000.0, rho_b_bar(1000.0), 1e15, 1e31, use_cmb_cool=True)
    eq_neb = solve_bubble_equilibrium(1000 * M_SUN, 10.0, 1.35 * M_P, 1e18, 1e37, sed_type="adaf", alpha_spec=2.0, E_min_eV=13.6, E_cut_keV=0.2, use_cmb_cool=False)
    lim["bubble_L0_trapped"] = eq0["trapped"]
    lim["bubble_z1000_T_over_Tcmb"] = eq_cmb["T_eff"] / T_cmb(1000.0)
    lim["bubble_nebula_noCMB_T_K"] = eq_neb["T_eff"]
    lim["bubble_nebula_cs_kms"] = eq_neb["cs_in_eff"] / 1e5
    print(f"  Bubble L=0 trapped? {eq0['trapped']}; z=1000 weak-L T/Tcmb={lim['bubble_z1000_T_over_Tcmb']:.3f}; classic nebula (no CMB) T={eq_neb['T_eff']:.0f} K (cs={eq_neb['cs_in_eff']/1e5:.1f} km/s)")

    rom08 = compute_rom08_comparison(bg)
    lim["rom08_z500_comparison"] = rom08
    for tag, d in rom08["cases"].items():
        if "T_ROM08_Eq36_K" in d:
            print(f"  ROM08 z=500 [{tag}]: Eq36={d['T_ROM08_Eq36_K']:.0f} K | Pure-H={d['T_pureH_opt_thin_K']:.0f} K | H+He={d['T_HHe_opt_thin_K']:.0f} K | 1D-RT(uni)={d['T_uniform_1DRT_K']:.0f} K | SC(M=1e3)={d['T_SC_M1000_vrms_K']:.0f} K (cs={d['cs_SC_M1000_vrms_kms']:.2f})")
        else:
            print(f"  ROM08 z=500 [{tag}]: 1D-RT(uni)={d['T_uniform_1DRT_K']:.0f} K | SC(M=1e3)={d['T_SC_M1000_vrms_K']:.0f} K (cs={d['cs_SC_M1000_vrms_kms']:.2f})")

    z_mcheck = np.array([10.0, 100.0, 300.0, 650.0, 1000.0])
    mdot_fig1 = {}
    for cs_k in [10.0, 23.0, 30.0]:
        vals = []
        for zz in z_mcheck:
            i = int(np.argmin(np.abs(bg["z"] - zz)))
            md, *_ = mdot_pr(1000 * M_SUN, zz, rho_b_bar(zz), v_rms_cgs(zz), cs_bg(bg["Tb"][i], bg["xe"][i]), cs_k * 1e5, use_halo=False)
            vals.append(md * YR_S / M_SUN)
        mdot_fig1[f"PR_cs{int(cs_k)}"] = vals
    lim["mdot_fig1_check_Msun_yr"] = mdot_fig1

    # 3. Calibrate SINGLE scalar CMB threshold on matched converged grid z in [15, 1200], N_z=48, N_v=128
    z_tab = np.geomspace(Z_MAX_PROD, Z_MIN_PROD, NZ_PROD)
    xe_tab = np.interp(z_tab[::-1], bg["z"][::-1], bg["xe"][::-1])[::-1]
    Tb_tab = np.interp(z_tab[::-1], bg["z"][::-1], bg["Tb"][::-1])[::-1]

    print("\n[3] Single-Parameter Calibration & Blind Validation vs Agius+2024 (matched z=[15,1200], Nz=48, Nv=128):", flush=True)
    ag_pr_x, ag_pr_y = load_agius_curve("pr")
    f_anchor = 10.0**float(np.interp(3.0, ag_pr_x, ag_pr_y))
    L_anc = np.array([mean_luminosity_fixed(1000 * M_SUN, float(zz), float(xx), float(tt), "PR", 23.0, 0.1, False, NV_PROD)
                      for zz, xx, tt in zip(z_tab, xe_tab, Tb_tab)])
    def inj_anc(z, x, T):
        if z < z_tab[-1] or z > z_tab[0]:
            return 0.0
        lz = np.interp(z, z_tab[::-1], np.log10(np.maximum(L_anc[::-1], 1e-40)))
        return f_anchor * (rho_dm_bar(z) / (1000 * M_SUN)) * (10.0**lz)
    rec_anc = solve_recombination(bg["z"], rho_inj_fn=inj_anc, dep_mode="ak17_ck04", n_sub=ODE_NSUB_PROD)
    d_tau_thr, s_pca_thr = cmb_effective_signal(bg["z"], rec_anc["xe"] - bg["xe"])
    print(f"  Anchor PR(1000 Msun, cs=23, delta=0.1): f_95={f_anchor:.4e} => d_tau_dark={d_tau_thr:.5e}, s_pca={s_pca_thr:.5e}", flush=True)

    cs_sweep_val = []
    ag_cs_labels = {10.0: 1.20e-6, 23.0: f_anchor, 50.0: 2.49e-2}
    for cs_k in [10.0, 20.0, 23.0, 30.0, 40.0, 50.0]:
        Lz = np.array([mean_luminosity_fixed(1000 * M_SUN, float(zz), float(xx), float(tt), "PR", cs_k, 0.1, False, NV_PROD)
                       for zz, xx, tt in zip(z_tab, xe_tab, Tb_tab)])
        r = solve_f95_for_L_table(1000 * M_SUN, z_tab, Lz, bg, s_pca_thr, use_pca=True, n_sub=ODE_NSUB_PROD)
        pub = ag_cs_labels.get(cs_k)
        cs_sweep_val.append({"cs_in_kms": cs_k, "f95_model": r["f95"], "f95_agius24": pub,
                             "ratio_to_pub": r["f95"] / pub if pub else None})
        if abs(cs_k - 23.0) < 1e-9:
            assert abs(r["f95"] / pub - 1.0) < 0.002, f"Anchor mismatch: {r['f95']/pub}"
        print(f"  Blind cs_in={cs_k:4.1f} km/s: f95={r['f95']:.3e}" + (f" (Agius+24: {pub:.2e}, ratio={r['f95']/pub:.4f})" if pub else ""))

    delta_sweep_val = []
    ag_d_labels = {0.5: 3.52e-5, 0.1: f_anchor, 0.001: 2.70e-4}
    for dlt in [0.5, 0.1, 0.001]:
        Lz = np.array([mean_luminosity_fixed(1000 * M_SUN, float(zz), float(xx), float(tt), "PR", 23.0, dlt, False, NV_PROD)
                       for zz, xx, tt in zip(z_tab, xe_tab, Tb_tab)])
        r = solve_f95_for_L_table(1000 * M_SUN, z_tab, Lz, bg, s_pca_thr, use_pca=True, n_sub=ODE_NSUB_PROD)
        pub = ag_d_labels[dlt]
        delta_sweep_val.append({"delta": dlt, "f95_model": r["f95"], "f95_agius24": pub, "ratio_to_pub": r["f95"] / pub})
        print(f"  Blind delta={dlt:<5g}: f95={r['f95']:.3e} (Agius+24: {pub:.2e}, ratio={r['f95']/pub:.3f})")

    M_grid = [10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0]
    curves_ag = {nm: load_agius_curve(nm) for nm in ["pr", "pr_halo", "bhl", "bhl_halo", "conservative_sph"]}
    mass_bench = []
    for M_ms in M_grid:
        M_g = M_ms * M_SUN
        row = {"M_Msun": M_ms}
        for label, mdl, uh in [
            ("PR_cs23", "PR", False),
            ("PR_cs23_halo", "PR", True),
            ("BHL", "BHL", False),
            ("BHL_halo", "BHL", True),
            ("AK17_coll", "AK17_coll", False),
            ("AK17_photo", "AK17_photo", False),
        ]:
            Lz = np.array([mean_luminosity_fixed(M_g, float(zz), float(xx), float(tt), mdl, 23.0, 0.1, uh, NV_PROD)
                           for zz, xx, tt in zip(z_tab, xe_tab, Tb_tab)])
            r = solve_f95_for_L_table(M_g, z_tab, Lz, bg, s_pca_thr, use_pca=True, n_sub=ODE_NSUB_PROD)
            row[label] = r["f95"]
        lm = math.log10(M_ms)
        for nm, (ax, ay) in curves_ag.items():
            row[f"agius_{nm}"] = float(10.0**np.interp(lm, ax, ay)) if ax[0] <= lm <= ax[-1] else None
        mass_bench.append(row)
        print(f"  M={M_ms:7.0f}: PR={row['PR_cs23']:.2e}(ag={row['agius_pr']:.2e}) | PRh={row['PR_cs23_halo']:.2e}(ag={row['agius_pr_halo']:.2e}) | BHL={row['BHL']:.2e}(ag={row['agius_bhl']:.2e}) | BHLh={row['BHL_halo']:.2e}(ag={row['agius_bhl_halo']:.2e}) | AKc={row['AK17_coll']:.2e}", flush=True)

    # 4. NOVEL CORE: Self-consistent coupled 1D photoionization-thermal + PR + halo + drag + Edd cap
    # Uses the EXACT SAME redshift grid z_sc == z_tab (z in [15, 1200], N_z = 48) and N_v = 128!
    print("\n[4] Novel Self-Consistent Coupled Solver (matched z=[15,1200], Nz=48, Nv=128):", flush=True)
    z_sc, xe_sc, Tb_sc = z_tab, xe_tab, Tb_tab
    work = [(M_ms, z_sc, xe_sc, Tb_sc, bg, s_pca_thr) for M_ms in M_grid]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            mass_outputs = list(ex.map(_solve_one_mass, work))
    else:
        mass_outputs = [_solve_one_mass(w) for w in work]

    sc_results = [mo["row"] for mo in mass_outputs]
    edd_check = {str(int(mo["M_ms"])): mo["edd"] for mo in mass_outputs}
    cached_disk = {mo["M_ms"]: mo["disk"] for mo in mass_outputs}
    cached_disk_drag = {mo["M_ms"]: mo["disk_drag"] for mo in mass_outputs}
    cached_disk_nohalo_drag = {mo["M_ms"]: mo["disk_nohalo_drag"] for mo in mass_outputs}
    cached_sph = {mo["M_ms"]: mo["sph"] for mo in mass_outputs}
    profiles_save = {
        f"M{int(mo['M_ms'])}": {k: mo["disk"][k] for k in ["z", "L_erg_s", "L_eddcap_erg_s", "cs_in_kms", "T_eff_K", "trap_frac", "rB_pr_cm", "rB_cold_cm", "t_th_over_t_flow"]}
        for mo in mass_outputs
    }
    profiles_save_drag = {
        f"M{int(mo['M_ms'])}": {k: mo["disk_drag"][k] for k in ["z", "L_erg_s", "cs_in_kms", "T_eff_K", "trap_frac", "rB_pr_cm", "rB_cold_cm", "t_th_over_t_flow"]}
        for mo in mass_outputs
    }
    profiles_save_nohalo_drag = {
        f"M{int(mo['M_ms'])}": {k: mo["disk_nohalo_drag"][k] for k in ["z", "L_erg_s", "cs_in_kms", "T_eff_K", "trap_frac", "rB_pr_cm", "rB_cold_cm", "t_th_over_t_flow"]}
        for mo in mass_outputs
    }

    # 5. Coupled self-consistent f_PBH-dependent disk-vs-spherical transition (matched z=[15,1200], Nz=48)
    print("\n[5] Coupled Self-Consistent f_PBH-Dependent Disk-vs-Spherical Transition:", flush=True)
    d3_table = []
    for M_ms in M_grid:
        M_g = M_ms * M_SUN
        p_disk = cached_disk[M_ms]
        p_drag = cached_disk_drag[M_ms]
        p_nh = cached_disk_nohalo_drag[M_ms]
        p_sph = cached_sph[M_ms]
        res_m = {
            "M_Msun": M_ms,
            "f95_SC_disk_only": p_disk["f95_eddcap"],
            "f95_SC_disk_drag_only": p_drag["f95_eddcap"],
            "f95_SC_nohalo_drag_only": p_nh["f95_eddcap"],
            "f95_SC_sph_only": p_sph["f95_eddcap"],
        }
        variants = [
            ("cold_outer", p_disk["L_eddcap_erg_s"], p_disk["rB_cold_cm"], 0.05),
            ("PR_heated", p_disk["L_eddcap_erg_s"], p_disk["rB_pr_cm"], 0.05),
            ("cold_outer_drag", p_drag["L_eddcap_erg_s"], p_drag["rB_cold_cm"], 0.05),
            ("PR_heated_drag", p_drag["L_eddcap_erg_s"], p_drag["rB_pr_cm"], 0.05),
            ("PR_heated_nohalo_drag", p_nh["L_eddcap_erg_s"], p_nh["rB_pr_cm"], 0.05),
            ("cold_outer_d0567", p_disk["L_eddcap_erg_s"], p_disk["rB_cold_cm"], 0.05673),
            ("PR_heated_d0567", p_disk["L_eddcap_erg_s"], p_disk["rB_pr_cm"], 0.05673),
            ("cold_outer_d0914", p_disk["L_eddcap_erg_s"], p_disk["rB_cold_cm"], 0.09144),
            ("PR_heated_d0914", p_disk["L_eddcap_erg_s"], p_disk["rB_pr_cm"], 0.09144),
            ("PR_heated_drag_d0914", p_drag["L_eddcap_erg_s"], p_drag["rB_pr_cm"], 0.09144),
            ("PR_heated_nohalo_drag_d0914", p_nh["L_eddcap_erg_s"], p_nh["rB_pr_cm"], 0.09144),
        ]
        for label, L_disk_arr, r_cap_arr, d_pc in variants:
            def eval_d3(f_pbh: float) -> float:
                Lz = np.zeros(len(z_sc))
                for iz, zz in enumerate(z_sc):
                    rr = disk_formation_ratio(M_g, float(zz), f_pbh, r_cap_arr[iz], d_ref_pc=d_pc)
                    w_disk = 1.0 / (1.0 + math.exp(-max(min(math.log10(max(rr, 1e-30)) / 0.3, 40.0), -40.0)))
                    Lz[iz] = w_disk * L_disk_arr[iz] + (1.0 - w_disk) * p_sph["L_eddcap_erg_s"][iz]
                def rho_inj(z, x, T):
                    if z < z_sc[-1] or z > z_sc[0]:
                        return 0.0
                    lz = np.interp(z, z_sc[::-1], np.log10(np.maximum(Lz[::-1], 1e-40)))
                    return f_pbh * (rho_dm_bar(z) / M_g) * (10.0**lz)
                rec = solve_recombination(bg["z"], rho_inj_fn=rho_inj, dep_mode="ak17_ck04", n_sub=ODE_NSUB_PROD)
                return cmb_effective_signal(bg["z"], rec["xe"] - bg["xe"])[1]
            if eval_d3(1.0) < s_pca_thr:
                f_sol = 1.0
                non_mono = False
            else:
                fg = np.linspace(-11.0, 0.0, 45)
                sg = np.array([eval_d3(10.0**lf) for lf in fg])
                cross = np.where(sg > s_pca_thr)[0]
                if len(cross) == 0:
                    f_sol = 1.0
                    non_mono = False
                else:
                    assert cross[0] > 0, f"D3 floor hit at M={M_ms}, {label}"
                    lo, hi = fg[cross[0] - 1], fg[cross[0]]
                    for _ in range(16):
                        mid = 0.5 * (lo + hi)
                        if eval_d3(10.0**mid) > s_pca_thr:
                            hi = mid
                        else:
                            lo = mid
                    f_sol = float(10.0**(0.5 * (lo + hi)))
                    non_mono = bool(np.any(np.diff((sg > s_pca_thr).astype(int)) < 0))
            res_m[f"f95_coupled_{label}"] = f_sol
            res_m[f"non_monotonic_{label}"] = non_mono
        d3_table.append(res_m)
        print(f"  M={M_ms:6.0f}: disk_cap={res_m['f95_SC_disk_only']:.2e} | drag_cap={res_m['f95_SC_disk_drag_only']:.2e} | sph={res_m['f95_SC_sph_only']:.2e} | c(PR)={res_m['f95_coupled_PR_heated']:.2e} | c(PR,drag)={res_m['f95_coupled_PR_heated_drag']:.2e} | c(PR,drag,d0914)={res_m['f95_coupled_PR_heated_drag_d0914']:.2e}", flush=True)

    # 6. Comprehensive Convergence Tables (ONE STEP FINER than production on EVERY grid axis!)
    print("\n[6] Comprehensive Convergence Tables (all axes up to one step finer than production):", flush=True)
    conv = {
        "production_grid": {
            "z_range": [Z_MIN_PROD, Z_MAX_PROD], "N_z": NZ_PROD, "N_v": NV_PROD,
            "v_x_range": [V_XMIN_PROD, V_XMAX_PROD], "N_r": NR_PROD, "N_w": NW_PROD,
            "energy_quad": "threshold_aligned_GL_lnE", "n_sub": ODE_NSUB_PROD, "sc_tol": SC_TOL_PROD,
        },
        "bubble_grid_Nr_Nw": [], "velocity_grid_Nv": [], "redshift_grid_Nz": [],
    }
    nr_jobs = [(nr, nw, M_ms, z_sc, xe_sc, Tb_sc, bg, s_pca_thr) for nr, nw in [(20, 40), (40, 80), (80, 160)] for M_ms in (100.0, 1000.0)]
    nv_jobs = [(nv, z_sc, xe_sc, Tb_sc, bg, s_pca_thr) for nv in [12, 24, 48, 64, 128, 256]]
    nz_jobs = [
        (14, 20.0, 1100.0, bg, s_pca_thr),
        (24, 15.0, 1200.0, bg, s_pca_thr),
        (36, 15.0, 1200.0, bg, s_pca_thr),
        (48, 15.0, 1200.0, bg, s_pca_thr),
        (72, 15.0, 1200.0, bg, s_pca_thr),
    ]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            nr_raw = list(ex.map(_conv_nr_single_worker, nr_jobs))
            conv["velocity_grid_Nv"] = list(ex.map(_conv_nv_worker, nv_jobs))
            conv["redshift_grid_Nz"] = list(ex.map(_conv_nz_worker, nz_jobs))
    else:
        nr_raw = [_conv_nr_single_worker(j) for j in nr_jobs]
        conv["velocity_grid_Nv"] = [_conv_nv_worker(j) for j in nv_jobs]
        conv["redshift_grid_Nz"] = [_conv_nz_worker(j) for j in nz_jobs]
    for nr, nw in [(20, 40), (40, 80), (80, 160)]:
        r100 = next(x for x in nr_raw if x["N_r"] == nr and x["M_Msun"] == 100.0)
        r1000 = next(x for x in nr_raw if x["N_r"] == nr and x["M_Msun"] == 1000.0)
        conv["bubble_grid_Nr_Nw"].append({
            "N_r": nr, "N_w": nw,
            "f95_100_drag": r100["f95_drag"], "cs300_100": r100["cs300"],
            "f95_1000_drag": r1000["f95_drag"], "cs300_1000": r1000["cs300"],
        })

    for c in conv["bubble_grid_Nr_Nw"]:
        print(f"  (Nr={c['N_r']:2d}, Nw={c['N_w']:3d}): M100_drag={c['f95_100_drag']:.4e} (cs300={c['cs300_100']:.3f}), M1000_drag={c['f95_1000_drag']:.4e} (cs300={c['cs300_1000']:.3f})")
    for c in conv["velocity_grid_Nv"]:
        sv = c["f95_sph_brem"]
        print(f"  (Nv={c['N_v']:3d}): M1000_drag={c['f95_1000_drag']:.4e} (cs300={c['cs300_1000']:.3f}) | sph=[300:{sv['M300']:.3e}, 1e3:{sv['M1000']:.3e}, 3e3:{sv['M3000']:.3e}, 1e4:{sv['M10000']:.3e}]")
    for c in conv["redshift_grid_Nz"]:
        print(f"  (Nz={c['N_z']:2d}, z={c['z_range']}): PR23={c['f95_1000_PR23']:.4e} | SC_drag={c['f95_1000_SC_drag']:.4e} | SC_sph={c['f95_1000_SC_sph']:.4e}")

    # Legacy-vs-aligned energy-grid diagnostic at M=1000 (drag, eddcap) to bridge reviewer check
    z_24 = np.geomspace(1200.0, 15.0, 24)
    x_24 = np.interp(z_24[::-1], bg["z"][::-1], bg["xe"][::-1])[::-1]
    T_24 = np.interp(z_24[::-1], bg["z"][::-1], bg["Tb"][::-1])[::-1]
    bg4 = solve_recombination(z_ode, n_sub=4)
    x_24_4 = np.interp(z_24[::-1], bg4["z"][::-1], bg4["xe"][::-1])[::-1]
    T_24_4 = np.interp(z_24[::-1], bg4["z"][::-1], bg4["Tb"][::-1])[::-1]
    L_anc_old = np.array([mean_luminosity_fixed(1000 * M_SUN, float(zz), float(xx), float(tt), "PR", 23.0, 0.1, False, 32, 0.02, 3.6)
                          for zz, xx, tt in zip(z_24, x_24_4, T_24_4)])
    def inj_anc_old(z, x, T):
        if z < z_24[-1] or z > z_24[0]: return 0.0
        return f_anchor * (rho_dm_bar(z) / (1000 * M_SUN)) * (10.0**np.interp(z, z_24[::-1], np.log10(np.maximum(L_anc_old[::-1], 1e-40))))
    s_pca_old = cmb_effective_signal(bg4["z"], solve_recombination(bg4["z"], rho_inj_fn=inj_anc_old, n_sub=4)["xe"] - bg4["xe"])[1]
    r_rev24 = run_sc_curve_global(
        1000.0, z_24, x_24_4, T_24_4, bg4, s_pca_old,
        include_compton_drag=True, cap_edd=True, n_v=24, x_min=0.02, x_max=3.6,
        warm_start_z=False, tol=0.015, n_sub=4, legacy_unaligned_E=True,
        eval_final_at_cs_new=False, adaptive_damp=False, max_iter=16,
    )
    r_leg48 = run_sc_curve_global(
        1000.0, z_sc, xe_sc, Tb_sc, bg, s_pca_thr,
        include_compton_drag=True, cap_edd=True, n_v=NV_PROD,
        warm_start_z=True, tol=SC_TOL_PROD, n_sub=ODE_NSUB_PROD, legacy_unaligned_E=True,
    )
    r_nowarm = run_sc_curve_global(
        1000.0, z_sc, xe_sc, Tb_sc, bg, s_pca_thr,
        include_compton_drag=True, cap_edd=True, n_v=NV_PROD,
        warm_start_z=False, tol=SC_TOL_PROD, n_sub=ODE_NSUB_PROD, legacy_unaligned_E=False,
    )
    conv["legacy_and_warmstart_diagnostics_M1000_drag"] = {
        "reviewer_grid_legacyE_z15_1200_Nz24_Nv24_tol015": r_rev24["f95"],
        "converged_grid_legacyE_z15_1200_Nz48_Nv128": r_leg48["f95"],
        "converged_grid_alignedE_warmTrue": cached_disk_drag[1000.0]["f95_eddcap"],
        "converged_grid_alignedE_warmFalse": r_nowarm["f95"],
        "warm_vs_nowarm_ratio": cached_disk_drag[1000.0]["f95_eddcap"] / r_nowarm["f95"],
    }
    print(f"  Diagnostics M=1000 drag: rev24(legacyE)={r_rev24['f95']:.4e} | 48x128(legacyE)={r_leg48['f95']:.4e} | 48x128(alignedE,warm)={cached_disk_drag[1000.0]['f95_eddcap']:.4e} | 48x128(alignedE,nowarm)={r_nowarm['f95']:.4e}", flush=True)

    dep_sens = {}
    for dm in ("ak17_ck04", "ak17_svs", "ots_ck04"):
        Lz = np.array([mean_luminosity_fixed(1000 * M_SUN, float(zz), float(xx), float(tt), "PR", 23.0, 0.1, False, NV_PROD)
                       for zz, xx, tt in zip(z_tab, xe_tab, Tb_tab)])
        dep_sens[dm] = solve_f95_for_L_table(1000 * M_SUN, z_tab, Lz, bg, s_pca_thr, dep_mode=dm, use_pca=True, n_sub=ODE_NSUB_PROD)["f95"]
    conv["deposition_sensitivity_M1000_PR23"] = dep_sens
    print("  Deposition sensitivity at M=1000 PR23:", dep_sens)

    conv["ode_nsub_M1000"] = []
    for nsub in [4, 8, 16]:
        bg_s = solve_recombination(z_ode, n_sub=nsub)
        xt_s = np.interp(z_tab[::-1], bg_s["z"][::-1], bg_s["xe"][::-1])[::-1]
        tt_s = np.interp(z_tab[::-1], bg_s["z"][::-1], bg_s["Tb"][::-1])[::-1]
        Lz_pr = np.array([mean_luminosity_fixed(1000 * M_SUN, float(zz), float(xx), float(tt), "PR", 23.0, 0.1, False, NV_PROD)
                          for zz, xx, tt in zip(z_tab, xt_s, tt_s)])
        def inj_s(z, x, T):
            if z < z_tab[-1] or z > z_tab[0]: return 0.0
            return f_anchor * (rho_dm_bar(z) / (1000 * M_SUN)) * (10.0**np.interp(z, z_tab[::-1], np.log10(np.maximum(Lz_pr[::-1], 1e-40))))
        sp_s = cmb_effective_signal(bg_s["z"], solve_recombination(bg_s["z"], rho_inj_fn=inj_s, n_sub=nsub)["xe"] - bg_s["xe"])[1]
        rf_fixed_thr = solve_f95_for_L_table(1000 * M_SUN, z_tab, Lz_pr, bg_s, s_pca_thr, use_pca=True, n_sub=nsub)["f95"]
        Lz_prh = np.array([mean_luminosity_fixed(1000 * M_SUN, float(zz), float(xx), float(tt), "PR", 23.0, 0.1, True, NV_PROD)
                           for zz, xx, tt in zip(z_tab, xt_s, tt_s)])
        Lz_ak = np.array([mean_luminosity_fixed(1000 * M_SUN, float(zz), float(xx), float(tt), "AK17_coll", 23.0, 0.1, False, NV_PROD)
                          for zz, xx, tt in zip(z_tab, xt_s, tt_s)])
        rf_prh_recal = solve_f95_for_L_table(1000 * M_SUN, z_tab, Lz_prh, bg_s, sp_s, use_pca=True, n_sub=nsub)["f95"]
        rf_ak_recal = solve_f95_for_L_table(1000 * M_SUN, z_tab, Lz_ak, bg_s, sp_s, use_pca=True, n_sub=nsub)["f95"]
        conv["ode_nsub_M1000"].append({
            "n_sub": nsub, "xe_z300": float(bg_s["xe"][idx_check[300]]),
            "s_pca_recal": sp_s,
            "f95_PR23_fixed_thr": rf_fixed_thr,
            "f95_PRhalo_recal": rf_prh_recal,
            "f95_AK17coll_recal": rf_ak_recal,
        })
        print(f"  (n_sub={nsub:2d}): xe(300)={bg_s['xe'][idx_check[300]]:.4e} | s_pca={sp_s:.5e} | PRh(recal)={rf_prh_recal:.4e} | AK17c(recal)={rf_ak_recal:.4e}")

    # 7. BHL & BHL+halo validation diagnostic + mini-halo & low-z deposition implications
    print("\n[7] BHL+halo Validation Diagnostic & Mini-Halo Sensitivity Implications:", flush=True)
    bhl_diag = compute_bhl_halo_diagnostic(
        M_grid, z_tab, xe_tab, Tb_tab, bg, f_anchor, d_tau_thr, s_pca_thr,
        mass_bench, cached_disk_drag, cached_disk_nohalo_drag, cached_sph, d3_table,
        workers=workers,
    )

    # Save all outputs
    (OUT / "recombination_check.json").write_text(json.dumps(bg_check, indent=2))
    (OUT / "limiting_cases.json").write_text(json.dumps(lim, indent=2))
    (OUT / "calibration_and_blind_val.json").write_text(json.dumps({
        "grid": {"z_range": [Z_MIN_PROD, Z_MAX_PROD], "N_z": NZ_PROD, "N_v": NV_PROD, "n_sub": ODE_NSUB_PROD},
        "anchor_M1000_PR23_f95": f_anchor, "d_tau_dark_thresh": d_tau_thr, "s_pca_thresh": s_pca_thr,
        "cs_sweep": cs_sweep_val, "delta_sweep": delta_sweep_val, "mass_curves": mass_bench
    }, indent=2))
    (OUT / "self_consistent_results.json").write_text(json.dumps(sc_results, indent=2))
    (OUT / "self_consistent_profiles.json").write_text(json.dumps(profiles_save, indent=2))
    (OUT / "self_consistent_profiles_drag.json").write_text(json.dumps(profiles_save_drag, indent=2))
    (OUT / "self_consistent_profiles_nohalo_drag.json").write_text(json.dumps(profiles_save_nohalo_drag, indent=2))
    (OUT / "coupled_disk_transition.json").write_text(json.dumps(d3_table, indent=2))
    (OUT / "eddington_check.json").write_text(json.dumps(edd_check, indent=2))
    (OUT / "convergence_tables.json").write_text(json.dumps(conv, indent=2))
    (OUT / "bhl_halo_diagnostic.json").write_text(json.dumps(bhl_diag, indent=2))

    # Compact summary CSV
    hdr = "M_Msun,agius_PR_cs23,agius_PR_halo,agius_cons_sph,AK17_coll,AK17_photo,SC_fid_eddcap,SC_fid_raw,SC_fid_drag_eddcap,SC_fid_coldseed_eddcap,SC_delta05,SC_delta001,SC_soft_a12,SC_a09_E100,SC_hard_a06_100eV,SC_gamma53,SC_noCMBcool,SC_PR_sph_brem,coupled_cold_outer,coupled_PR_heated,coupled_PR_heated_drag,coupled_PR_heated_drag_d0914,cs_kms_z300,T_eff_z300,T_eff_z500,trap_frac_z300,max_L_over_Ledd_fid,SC_nohalo_drag_eddcap,coupled_PR_nohalo_drag"
    lines = [hdr]
    for mb, sr, d3 in zip(mass_bench, sc_results, d3_table):
        ag_c = mb["agius_conservative_sph"] if mb["agius_conservative_sph"] is not None else 1.0
        lines.append(
            f"{mb['M_Msun']:.1f},{mb['agius_pr']:.4e},{mb['agius_pr_halo']:.4e},{ag_c:.4e},"
            f"{mb['AK17_coll']:.4e},{mb['AK17_photo']:.4e},"
            f"{sr['f95_SC_fid_hot']:.4e},{sr['f95_SC_fid_hot_raw']:.4e},{sr['f95_SC_fid_drag_eddcap']:.4e},"
            f"{sr['f95_SC_fid_coldseed']:.4e},{sr['f95_SC_delta05']:.4e},{sr['f95_SC_delta001']:.4e},"
            f"{sr['f95_SC_soft_a12']:.4e},{sr['f95_SC_a09_E100']:.4e},{sr['f95_SC_hard_a06_100eV']:.4e},"
            f"{sr['f95_SC_gamma53']:.4e},{sr['f95_SC_noCMBcool']:.4e},{sr['f95_SC_PR_sph_brem']:.4e},"
            f"{d3['f95_coupled_cold_outer']:.4e},{d3['f95_coupled_PR_heated']:.4e},"
            f"{d3['f95_coupled_PR_heated_drag']:.4e},{d3['f95_coupled_PR_heated_drag_d0914']:.4e},"
            f"{sr['cs_kms_z300']:.2f},{sr['T_eff_z300']:.1f},{sr['T_eff_z500']:.1f},"
            f"{sr['trap_frac_z300']:.3f},{sr['max_L_over_Ledd_fid']:.3f},"
            f"{sr['f95_SC_nohalo_drag_eddcap']:.4e},{d3['f95_coupled_PR_heated_nohalo_drag']:.4e}"
        )
    (OUT / "summary_bounds.csv").write_text("\n".join(lines) + "\n")

    print(f"\nDONE in {time.time() - t0:.1f} s! Saved outputs to {OUT}/", flush=True)


if __name__ == "__main__":
    main()

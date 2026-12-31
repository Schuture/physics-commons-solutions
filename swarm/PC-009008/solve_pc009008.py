"""Parametric population-distinguishability study for PC-009008 (revised).

Compares rival PBH formation mechanisms in an overlapping stellar-mass window
m in [1, 100] M_sun (explicitly noting that concrete lattice-calibrated Q-ball
PBH models such as Kasuya et al. 2025/2026, arXiv:2511.17075, predict asteroid
masses 1e-15 to 5e-12 M_sun, so the LVK/3G comparison here is a parametric
template study):
  - Model A (horizon-reentry collapse): negligible birth spin (a_0 = 1e-3) and
    re-centered log-normal / critical-collapse number template dn_A/dln m
    centered at m_c = 15 M_sun (sigma = 0.6, geometric mean 14.98 M_sun; DM
    mass abundance f_A(m) ~ m dn_A/dln m peaks at 21.50 M_sun).
  - Model B (subhorizon scalar-lump / Q-ball template): birth spin mixture
    (1 - f_cool) Beta(3.5, 2.0) [mean 0.636, Flores & Kusenko 2021,
    arXiv:2106.03237] + cooled fraction f_cool at a_0 = 1e-3, with birth
    number distribution dn_B/dln m ~ f_B(m)/m converted from the Kasuya et al.
    (arXiv:2511.17075, Eqs. 60-61) DM mass abundance f_B(m) ~ (m/m_c)^(+5/6)
    [m <= m_c], (m/m_c)^(-5/2) [m > m_c], giving dn_B/dln m ~ (m/m_c)^(-1/6)
    [m <= m_c], (m/m_c)^(-7/2) [m > m_c] (break mass m_c = 15 M_sun, geometric
    mean 4.00 M_sun on [1, 100] M_sun).
  - Post-formation evolution applied symmetrically to BOTH models:
      1. Thin-disk accretion governed by our own simplified phenomenological
         rate law:
           mdot(M, z) = min[10, 0.016 * lambda * (M/M_sun) * ((1+z)/20)^(-1)]
         for z >= z_cut (baseline lambda = 1; d ln M/dt = mdot / tau_Salp with
         tau_Salp = 4.5e8 yr) -- NOT De Luca et al.'s full cosmological
         Bondi-Hoyle-Lyttleton rate model -- coupled to the exact Bardeen (1970)
         thin-disk spin-up ODE for mdot >= 1 (as applied to PBHs in De Luca et
         al. 2020, arXiv:2003.02778), integrated directly on all 402 mass cell
         edges from arbitrary birth spin chi_0.
      2. Second-generation (1g+1g -> 2g) dynamical core mergers (motivated by
         Barcelo-Sastre & Garcia-Bellido 2026, arXiv:2609.01331) computed from
         each model's own spinning 1g+1g parents using HBR16 final spin
         (Hofmann, Barausse & Rezzolla 2016, arXiv:1605.01938) AND BMR12
         radiated-energy remnant mass growth M_rem = (1 - E_rad/M)(m_1 + m_2)
         (Barausse, Morozova & Rezzolla 2012, arXiv:1206.3803, Eq. 18).
      3. Controls & sensitivities: matched-birth-mass pure spin-only control,
         accretion rate-law sensitivity (prefactor lambda in [0, 1], redshift
         slope alpha_z, and Eddington cap mdot_max), early core-collapse
         ordering (2g -> accretion vs accretion -> 2g), asymmetric 2g core
         fractions (f_core,A != f_core,B), mass-abundance peak alignment and
         lower-cutoff M_lo sensitivity, random unequal-mass pairing cross-check,
         retrograde thin-disk alignment, detection-volume weighting, recoil-kick
         retention, nuisance-marginalized/GLRT selection, and template-free
         mass-spin diagnostics.
  - Observable 3 (redshift evolution): clustered PBH binary merger rate
    R(z) ~ t(z)^(-45/14) for t > t_sup (Stasenko 2025, arXiv:2506.11290
    Eq. 26) vs canonical isolated Poisson R(z) ~ t(z)^(-34/37) across 3G
    redshift horizons z_max and transition redshifts z_sup.

Usage (1 CPU core, <1 GB RAM, ~275 s):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 solve_pc009008.py
"""
import os
import json
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.special import erf
from scipy.stats import beta as beta_dist, binom
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))

# Planck18-like flat LCDM parameters
H0_S = 67.4 * 1e3 / 3.0856775814913673e22  # s^-1
OM_M = 0.315
OM_L = 1.0 - OM_M
SEC_PER_YR = 365.25 * 86400.0
TAU_SALP_YR = 4.5e8  # Salpeter timescale [yr], arXiv:2003.12589 / 2003.02778
Z_90 = 1.2815515655446004  # norm.ppf(0.90)
LN_10 = np.log(10.0)


# ----------------------------------------------------------------------
# 1. Cosmology t(z), H(z), dVc/dz
# ----------------------------------------------------------------------
def E_z(z):
    return np.sqrt(OM_M * (1.0 + z) ** 3 + OM_L)


def t_of_z_yr(z):
    """Cosmic age t(z) [yr] in flat LCDM."""
    z = np.atleast_1d(np.asarray(z, dtype=float))
    pref = 2.0 / (3.0 * H0_S * np.sqrt(OM_L) * SEC_PER_YR)
    return pref * np.arcsinh(np.sqrt(OM_L / OM_M) * (1.0 + z) ** (-1.5))


def dVc_dz_shape(z):
    """Comoving volume element dVc/dz up to overall constant."""
    z = np.asarray(z, dtype=float)
    z_grid = np.linspace(0.0, max(float(np.max(z)), 1.0), 4000)
    Ez = E_z(z_grid)
    dc = np.cumsum(np.r_[0.0, 0.5 * (1.0 / Ez[:-1] + 1.0 / Ez[1:]) * np.diff(z_grid)])
    dc_z = np.interp(z, z_grid, dc)
    return (dc_z ** 2) / E_z(z)


# ----------------------------------------------------------------------
# 2. Bardeen (1970) Kerr ISCO & Thorne (1974) thin-disk spin-up ODE
# ----------------------------------------------------------------------
def r_isco_kerr(chi):
    """Prograde Kerr ISCO radius in units of GM/c^2 (0 <= chi <= 1)."""
    chi = np.clip(chi, 0.0, 1.0 - 1e-12)
    z1 = 1.0 + (1.0 - chi**2) ** (1.0 / 3.0) * ((1.0 + chi) ** (1.0 / 3.0) + (1.0 - chi) ** (1.0 / 3.0))
    z2 = np.sqrt(3.0 * chi**2 + z1**2)
    return 3.0 + z2 - np.sqrt(np.maximum((3.0 - z1) * (3.0 + z1 + 2.0 * z2), 0.0))


def r_isco_signed(a):
    """Signed Kerr ISCO radius: prograde for a >= 0, retrograde for a < 0."""
    aa = np.abs(np.clip(a, -0.9999, 0.9999))
    z1 = 1.0 + (1.0 - aa**2) ** (1.0 / 3.0) * ((1.0 + aa) ** (1.0 / 3.0) + (1.0 - aa) ** (1.0 / 3.0))
    z2 = np.sqrt(3.0 * aa**2 + z1**2)
    rt = np.sqrt(np.maximum((3.0 - z1) * (3.0 + z1 + 2.0 * z2), 0.0))
    return np.where(a >= 0.0, 3.0 + z2 - rt, 3.0 + z2 + rt)


def E_isco_kerr(chi):
    r = r_isco_kerr(chi)
    return np.sqrt(1.0 - 2.0 / (3.0 * r))


def L_isco_kerr(chi):
    r = r_isco_kerr(chi)
    return (2.0 / (3.0 * np.sqrt(3.0))) * (1.0 + 2.0 * np.sqrt(np.maximum(3.0 * r - 2.0, 0.0)))


def F_bardeen(chi):
    """F(chi) = L_ISCO / (M E_ISCO) [Bardeen 1970; used in De Luca et al. 2020, arXiv:2003.02778]."""
    return L_isco_kerr(chi) / E_isco_kerr(chi)


def spin_vs_mass_ratio_ode(m_ratio_grid, chi0=1e-3, chi_max=0.998):
    """Integrate d chi / d ln M = F(chi) - 2 chi from M/M_0 = 1, capped at chi_max."""
    lnM_eval = np.log(m_ratio_grid)

    def rhs(lnM, y):
        c = float(np.clip(y[0], 0.0, chi_max))
        if c >= chi_max and (F_bardeen(c) - 2.0 * c) > 0.0:
            return [0.0]
        return [float(F_bardeen(c) - 2.0 * c)]

    sol = solve_ivp(rhs, (0.0, float(lnM_eval[-1])), [chi0], t_eval=lnM_eval,
                    method="RK45", rtol=1e-10, atol=1e-12)
    return np.clip(sol.y[0], 0.0, chi_max)


def bardeen_analytic_M_ratio(chi):
    """Exact Bardeen (1970) mass ratio M/M_0 = sqrt(6 / r_ISCO(chi)) from chi_0 = 0."""
    return np.sqrt(6.0 / r_isco_kerr(chi))


# High-resolution inverse r_ISCO lookup tables for exact Bardeen spin evolution
_CHI_LOOKUP = np.linspace(0.0, 0.9999, 10000)
_RISCO_LOOKUP = r_isco_kerr(_CHI_LOOKUP)
_A_SIGNED_LOOKUP = np.linspace(-0.9999, 0.9999, 20000)
_RSIGNED_LOOKUP = r_isco_signed(_A_SIGNED_LOOKUP)


def spin_up_bardeen_exact(chi0, lambda_disk, chi_max=0.998):
    """Exact Bardeen (1970) thin-disk spin-up from arbitrary prograde initial spin chi0.

    Since d chi / d ln M = F(chi) - 2 chi is autonomous during the thin-disk phase
    (mdot >= 1), r_ISCO(chi_f) = r_ISCO(chi_0) * exp(-2 * lambda_disk), capped at chi_max.
    """
    r0 = r_isco_kerr(np.asarray(chi0, dtype=float))
    rf = r0 * np.exp(-2.0 * np.asarray(lambda_disk, dtype=float))
    cf = np.interp(rf, _RISCO_LOOKUP[::-1], _CHI_LOOKUP[::-1])
    return np.clip(cf, 0.0, chi_max)


def spin_evolve_bardeen_signed_exact(a0_signed, lambda_disk, chi_max=0.998):
    """Exact Bardeen (1970) thin-disk spin evolution for signed spin a0 in [-1, 1].

    Handles retrograde spin-down (a0 < 0 -> 0) seamlessly followed by prograde spin-up
    via r_ISCO_signed(a_f) = r_ISCO_signed(a_0) * exp(-2 * lambda_disk).
    """
    r0 = r_isco_signed(np.asarray(a0_signed, dtype=float))
    rf = r0 * np.exp(-2.0 * np.asarray(lambda_disk, dtype=float))
    af = np.interp(rf, _RSIGNED_LOOKUP[::-1], _A_SIGNED_LOOKUP[::-1])
    return np.clip(af, -chi_max, chi_max)


def accretion_mdot(M_Msun, z, lambda_scale=1.0, z_cut=10.0, alpha_z=1.0, mdot_cap=10.0, gamma_m=1.0):
    """Simplified phenomenological Eddington-normalized accretion rate law mdot(M, z).

    NOTE: This is our own simplified parametric rate law,
      mdot = min[mdot_cap, 0.016 * lambda_scale * (M / M_sun) * ((1 + z) / 20)^(-alpha_z)]
    for z >= z_cut (baseline: lambda_scale=1.0, alpha_z=1.0, mdot_cap=10.0, gamma_m=1.0),
    and 0 for z < z_cut. When gamma_m != 1.0, tests sub-linear feedback-regulated mass
    scaling 15*(M/15)^gamma_m anchored at M = 15 M_sun. It is NOT De Luca et al.'s
    (arXiv:2003.02778 / 2003.12589) full cosmological Bondi-Hoyle-Lyttleton rate model
    (which incorporates dark-matter halo dressing, cosmic sound speed, baryon-DM relative
    velocity, and radiative/Compton feedback). Only the Bardeen (1970) thin-disk spin-up
    ODE for mdot >= 1 and tau_Salp = 4.5e8 yr follow the spin-evolution framework of
    arXiv:2003.02778. At z_cut=7, lambda_scale=1, mdot_cap=10, M_init=31.6 M_sun exhibits
    illustrative runaway growth (M_final = 8041 M_sun, Lambda_acc = 5.538) ignoring CMB limits.
    """
    if z < z_cut:
        return 0.0
    m_term = (M_Msun / 1.0) if gamma_m == 1.0 else (15.0 * ((M_Msun / 15.0) ** gamma_m))
    md = lambda_scale * 0.016 * m_term * ((1.0 + z) / 20.0) ** (-alpha_z)
    return float(np.clip(md, 0.0, mdot_cap))


def evolve_pbh_accretion(M_init, z_cut=10.0, lambda_scale=1.0, chi0=1e-3,
                         chi_max=0.998, z_start=300.0, alpha_z=1.0, mdot_cap=10.0, gamma_m=1.0):
    """Evolve (ln M, chi, Lambda_disk) from z_start down to z_cut.

    Returns (M_final, chi_final, Lambda_acc, Lambda_disk) where Lambda_acc = ln(M_f/M_i)
    and Lambda_disk = integral_{mdot >= 1} d ln M drives thin-disk spin-up.
    """
    if z_cut >= z_start or lambda_scale <= 0.0:
        return float(M_init), float(chi0), 0.0, 0.0
    t_start = float(t_of_z_yr(z_start)[0])
    t_end = float(t_of_z_yr(z_cut)[0])
    z_tab = np.geomspace(max(z_cut, 0.05), z_start, 600)[::-1]
    t_tab = t_of_z_yr(z_tab)

    def rhs(t, y):
        lnM, chi, ldisk = y
        M = np.exp(lnM)
        z = float(np.interp(t, t_tab, z_tab))
        md = accretion_mdot(M, z, lambda_scale=lambda_scale, z_cut=z_cut,
                            alpha_z=alpha_z, mdot_cap=mdot_cap, gamma_m=gamma_m)
        dlnM_dt = md / TAU_SALP_YR
        if md >= 1.0:
            dld_dt = dlnM_dt
            dchi_dt = (float(F_bardeen(max(chi, 0.0))) - 2.0 * chi) * dlnM_dt if chi < chi_max else 0.0
        else:
            dld_dt = 0.0
            dchi_dt = 0.0
        return [dlnM_dt, dchi_dt, dld_dt]

    sol = solve_ivp(rhs, (t_start, t_end), [np.log(M_init), chi0, 0.0],
                    method="RK45", rtol=1e-8, atol=1e-10)
    Mf = float(np.exp(sol.y[0, -1]))
    cf = float(np.clip(sol.y[1, -1], 0.0, chi_max))
    return Mf, cf, float(sol.y[0, -1] - np.log(M_init)), float(sol.y[2, -1])


def solve_accretion_on_grid(m_grid, z_cut, lambda_scale, z_start=300.0,
                            alpha_z=1.0, mdot_cap=10.0, gamma_m=1.0):
    """Integrate (ln M_f, Lambda_disk) directly on every node of m_grid (zero interp error)."""
    if z_cut >= z_start or lambda_scale <= 0.0:
        return m_grid.copy(), np.zeros_like(m_grid)
    t_start = float(t_of_z_yr(z_start)[0])
    t_end = float(t_of_z_yr(z_cut)[0])
    z_tab = np.geomspace(max(z_cut, 0.05), z_start, 600)[::-1]
    t_tab = t_of_z_yr(z_tab)
    mf_arr = np.empty_like(m_grid)
    ld_arr = np.empty_like(m_grid)
    for i, mi in enumerate(m_grid):
        def rhs(t, y):
            lnM, ldisk = y
            z = float(np.interp(t, t_tab, z_tab))
            md = accretion_mdot(np.exp(lnM), z, lambda_scale=lambda_scale, z_cut=z_cut,
                                alpha_z=alpha_z, mdot_cap=mdot_cap, gamma_m=gamma_m)
            dlnM_dt = md / TAU_SALP_YR
            return [dlnM_dt, dlnM_dt if md >= 1.0 else 0.0]

        sol = solve_ivp(rhs, (t_start, t_end), [np.log(mi), 0.0],
                        method="RK45", rtol=1e-8, atol=1e-10)
        mf_arr[i] = float(np.exp(sol.y[0, -1]))
        ld_arr[i] = float(sol.y[1, -1])
    return mf_arr, ld_arr


# ----------------------------------------------------------------------
# 3. HBR16 (arXiv:1605.01938) final spin & BMR12 (arXiv:1206.3803) final mass
# ----------------------------------------------------------------------
HBR_K10 = 3.79245
HBR_K00 = 16.0 * (0.68646 - np.sqrt(3.0) / 2.0) - HBR_K10 / 4.0  # -3.82116
HBR_K01 = -1.2019
HBR_K02 = -1.20764
HBR_K11 = 1.18385
HBR_K12 = 4.90494
HBR_XI = 0.41616

# Barausse, Morozova & Rezzolla (2012, arXiv:1206.3803, Eq. 18) radiated energy fit
BMR_P0 = 0.04827
BMR_P1 = 0.01707


def hbr16_final_spin_mag(q, a1_vec, a2_vec):
    """Final Kerr spin magnitude from HBR16 (arXiv:1605.01938 Eq. 7) for generic spins."""
    nu = q / (1.0 + q) ** 2
    a1z, a2z = a1_vec[..., 2], a2_vec[..., 2]
    a_tot = (a1z + a2z * q**2) / (1.0 + q) ** 2
    a_eff = a_tot + HBR_XI * nu * (a1z + a2z)
    ae = np.clip(a_eff, -0.9999, 0.9999)
    r = r_isco_signed(ae)
    E_i = np.sqrt(1.0 - 2.0 / (3.0 * r))
    L_i = (2.0 / (3.0 * np.sqrt(3.0))) * (1.0 + 2.0 * np.sqrt(np.maximum(3.0 * r - 2.0, 0.0)))
    a_z = (a_tot + nu * (L_i - 2.0 * a_tot * (E_i - 1.0))
           + HBR_K00 * nu**2 + HBR_K01 * nu**2 * ae + HBR_K02 * nu**2 * ae**2
           + HBR_K10 * nu**3 + HBR_K11 * nu**3 * ae + HBR_K12 * nu**3 * ae**2)
    qb = np.asarray(q, dtype=float)[..., None]
    a_perp = np.linalg.norm((a1_vec[..., :2] + a2_vec[..., :2] * qb**2) / (1.0 + qb) ** 2, axis=-1)
    return np.clip(np.sqrt(a_z**2 + a_perp**2), 0.0, 0.998)


def bmr12_erad_frac(q, a1z, a2z):
    """Radiated GW energy fraction E_rad / (m1 + m2) from BMR12 (arXiv:1206.3803 Eq. 18)."""
    nu = q / (1.0 + q) ** 2
    a_tilde = (a1z + (q**2) * a2z) / (1.0 + q) ** 2
    r = r_isco_signed(a_tilde)
    E_i = np.sqrt(1.0 - 2.0 / (3.0 * r))
    erad = (nu * (1.0 - 4.0 * nu) * (1.0 - E_i)
            + 16.0 * (nu**2) * (BMR_P0 + 4.0 * BMR_P1 * a_tilde * (a_tilde + 1.0)))
    return np.clip(erad, 0.0, 0.25)


def lz11_recoil_kick_kms(q, a1_vec, a2_vec, rng):
    """GW recoil kick speed [km/s] via Lousto & Zlochower (2011, arXiv:1108.2009) NR fit."""
    q = np.asarray(q, dtype=float)
    eta = q / (1.0 + q) ** 2
    v_m = 1.2e4 * (eta**2) * ((1.0 - q) / (1.0 + q)) * (1.0 - 0.93 * eta)
    Delta = (a2_vec - q[:, None] * a1_vec) / (1.0 + q)[:, None]
    St = (a2_vec + (q[:, None] ** 2) * a1_vec) / ((1.0 + q)[:, None] ** 2)
    v_perp = 6.9e3 * (eta**2) * Delta[:, 2]
    d_perp = np.linalg.norm(Delta[:, :2], axis=1)
    V11, VA, VB, VC = 3677.76, 2481.21, 1792.45, 1506.52
    st_z = St[:, 2]
    v_par_amp = 16.0 * (eta**2) * d_perp * (V11 + 2.0 * VA * st_z + 4.0 * VB * (st_z**2) + 8.0 * VC * (st_z**3))
    v_par = v_par_amp * np.cos(rng.uniform(0.0, 2.0 * np.pi, len(q)))
    xi = np.deg2rad(145.0)
    return np.sqrt((v_m + v_perp * np.cos(xi)) ** 2 + (v_perp * np.sin(xi)) ** 2 + v_par**2), v_par_amp


# ----------------------------------------------------------------------
# 4. Grids, Mass Templates & Exact Closed-Form chi_eff Convolution
# ----------------------------------------------------------------------
M_LO, M_HI = 1.0, 100.0
LNM_GRID = np.linspace(np.log(M_LO), np.log(M_HI), 401)
M_GRID = np.exp(LNM_GRID)
DLNM = LNM_GRID[1] - LNM_GRID[0]
W_LNM = np.full_like(LNM_GRID, DLNM); W_LNM[0] *= 0.5; W_LNM[-1] *= 0.5

CHI_GRID = np.linspace(-1.0, 1.0, 241)
DCHI = CHI_GRID[1] - CHI_GRID[0]
W_CHI = np.full_like(CHI_GRID, DCHI); W_CHI[0] *= 0.5; W_CHI[-1] *= 0.5
W_2D = W_LNM[:, None] * W_CHI[None, :]


def mass_pdf_A(lnm, m_c=15.0, sigma=0.6, gamma_cc=0.36, m_lo=M_LO):
    """Model A birth number PDF dn_A/dln m on [m_lo, M_HI].

    Algebraically equivalent to a log-normal number distribution centered at m_c:
    (m/m0)^(1/gamma) exp[-ln^2(m/m0)/(2 sigma^2)] = const * exp[-ln^2(m/m_c)/(2 sigma^2)]
    when m0 = m_c * exp(-sigma^2 / gamma). Its DM mass abundance f_A(m) ~ m dn_A/dln m
    peaks at m_c * exp(sigma^2) = 21.50 M_sun for m_c = 15 M_sun, sigma = 0.6.
    """
    m0 = m_c * np.exp(-(sigma**2) / gamma_cc)
    m = np.exp(lnm)
    p = (m / m0) ** (1.0 / gamma_cc) * np.exp(-0.5 * ((lnm - np.log(m0)) / sigma) ** 2)
    p = np.where(m >= m_lo, p, 0.0)
    w = np.full_like(lnm, lnm[1] - lnm[0]); w[0] *= 0.5; w[-1] *= 0.5
    return p / np.sum(p * w)


def mass_pdf_B_number(lnm, m_c=15.0, m_lo=M_LO):
    """Model B birth number PDF dn_B/dln m ~ f_B(m)/m from Kasuya et al. (arXiv:2511.17075).

    Kasuya et al. Eqs. (60)-(61) give the DM mass abundance f_B(m) ~ (m/m_c)^(+5/6)
    for m <= m_c and (m/m_c)^(-5/2) for m > m_c. Converting mass abundance to event
    number density per ln m divides by m:
      dn_B/dln m ~ (m/m_c)^(-1/6) for m <= m_c, (m/m_c)^(-7/2) for m > m_c.
    """
    m = np.exp(lnm)
    r = m / m_c
    p = np.where(r <= 1.0, r ** (-1.0 / 6.0), r ** (-7.0 / 2.0))
    p = np.where(m >= m_lo, p, 0.0)
    w = np.full_like(lnm, lnm[1] - lnm[0]); w[0] *= 0.5; w[-1] *= 0.5
    return p / np.sum(p * w)


def mass_pdf_B_abundance_legacy(lnm, m_c=15.0, m_lo=M_LO):
    """Legacy (pre-revision) f_B(m) template without 1/m, retained only for ablation check."""
    m = np.exp(lnm)
    r = m / m_c
    p = np.where(r <= 1.0, r ** (5.0 / 6.0), r ** (-5.0 / 2.0))
    p = np.where(m >= m_lo, p, 0.0)
    w = np.full_like(lnm, lnm[1] - lnm[0]); w[0] *= 0.5; w[-1] *= 0.5
    return p / np.sum(p * w)


def _gauss_int_0_1(a, b, z, s):
    """Exact closed-form integrals I0 = int_a^b N(z-u; s) du and I1 = int_a^b u N(z-u; s) du."""
    inv_sq2s = 1.0 / (np.sqrt(2.0) * s)
    I0 = 0.5 * (erf((b - z) * inv_sq2s) - erf((a - z) * inv_sq2s))
    inv_sq2pi = 1.0 / np.sqrt(2.0 * np.pi)
    g_b = -s * inv_sq2pi * np.exp(-0.5 * ((b - z) / s) ** 2)
    g_a = -s * inv_sq2pi * np.exp(-0.5 * ((a - z) / s) ** 2)
    return I0, z * I0 + (g_b - g_a)


def trap_chi_eff_pdf_convolved(a1, a2, chi_grid, sigma_chi):
    """Exact closed-form Gaussian-convolved PDF of chi_eff = 0.5*(a1*c1 + a2*c2) + N(0, sigma_chi^2).

    Evaluates the analytic antiderivative of the trapezoidal distribution convolved with
    a Gaussian kernel (machine-exact, zero quadrature or MC noise).
    """
    h1, h2 = 0.5 * max(float(a1), float(a2)), 0.5 * min(float(a1), float(a2))
    z, s = chi_grid, float(sigma_chi)
    if h1 <= 1e-12:
        return np.exp(-0.5 * (z / s) ** 2) / (np.sqrt(2.0 * np.pi) * s)
    if h2 <= 1e-12:
        I0, _ = _gauss_int_0_1(-h1, h1, z, s)
        return np.maximum(I0 / (2.0 * h1), 0.0)
    a_max, a_min = 2.0 * h1, 2.0 * h2
    I0_L, I1_L = _gauss_int_0_1(-h1 - h2, -h1 + h2, z, s)
    p_L = ((h1 + h2) * I0_L + I1_L) / (a_max * a_min)
    p_M = _gauss_int_0_1(-h1 + h2, h1 - h2, z, s)[0] / a_max if h1 > h2 + 1e-14 else 0.0
    I0_R, I1_R = _gauss_int_0_1(h1 - h2, h1 + h2, z, s)
    p_R = ((h1 + h2) * I0_R - I1_R) / (a_max * a_min)
    return np.maximum(p_L + p_M + p_R, 0.0)


def deposit_linear_1d(vals, grid):
    """Return (idx_lo, idx_hi, w_lo, w_hi) for linear deposit onto sorted 1D grid."""
    v = np.clip(vals, grid[0], grid[-1])
    hi = np.clip(np.searchsorted(grid, v, side="right"), 1, len(grid) - 1)
    lo = hi - 1
    frac = (v - grid[lo]) / (grid[hi] - grid[lo])
    return lo, hi, 1.0 - frac, frac


# ----------------------------------------------------------------------
# 5. Deterministic Population Evolution & Exact 2D Likelihood Engine
# ----------------------------------------------------------------------
class PopulationEngine:
    """Deterministic grid engine for symmetric accretion, 2g mergers w/ BMR12 mass growth,
    and exact noise-convolved 2D/1D likelihoods on (LNM_GRID, CHI_GRID).
    """

    def __init__(self, n_a=51, n_iso=2000, n_beta_q=400, lnm_grid=LNM_GRID, chi_grid=CHI_GRID):
        self.lnm_grid = lnm_grid
        self.m_grid = np.exp(lnm_grid)
        self.dlnm = float(lnm_grid[1] - lnm_grid[0])
        self.w_lnm = np.full_like(lnm_grid, self.dlnm); self.w_lnm[0] *= 0.5; self.w_lnm[-1] *= 0.5
        # Finite-volume cell edges whose widths match W_LNM identically
        self.lnm_edges = np.empty(len(lnm_grid) + 1)
        self.lnm_edges[0] = lnm_grid[0]
        self.lnm_edges[1:-1] = 0.5 * (lnm_grid[:-1] + lnm_grid[1:])
        self.lnm_edges[-1] = lnm_grid[-1]
        self.chi_grid = chi_grid
        self.dchi = float(chi_grid[1] - chi_grid[0])
        self.w_chi = np.full_like(chi_grid, self.dchi); self.w_chi[0] *= 0.5; self.w_chi[-1] *= 0.5
        self.w_2d = self.w_lnm[:, None] * self.w_chi[None, :]

        # Spin magnitude grid: index 0 is exact birth spin 1e-3, last node is Thorne clamp 0.998
        self.n_a = n_a
        self.a_grid = np.linspace(0.0, 1.0, n_a)
        self.a_grid[0] = 1e-3
        self.a_grid[-1] = 0.998

        # Precompute deterministic Beta(3.5, 2.0) spin distribution on a_grid
        beta_q = beta_dist.ppf((np.arange(n_beta_q) + 0.5) / n_beta_q, 3.5, 2.0)
        kl, kh, wl, wh = deposit_linear_1d(beta_q, self.a_grid)
        self.p_beta = np.zeros(n_a)
        np.add.at(self.p_beta, kl, wl / n_beta_q)
        np.add.at(self.p_beta, kh, wh / n_beta_q)

        # Precompute scale-invariant 2g equal-mass merger transition tensor K2G[k1, k2, dj, k_rem]
        # Range of ln(2*(1 - E_rad/M)) is [0.588, 0.663] for E_rad/M in [0.031, 0.099]
        self.dj_min = int(np.floor(np.log(2.0 * 0.75) / self.dlnm)) - 1
        self.dj_max = int(np.ceil(np.log(2.0) / self.dlnm)) + 1
        self.ndj = self.dj_max - self.dj_min + 1
        self.K2G = np.zeros((n_a, n_a, self.ndj, n_a))

        rng = np.random.default_rng(2026)
        u1 = rng.normal(size=(n_iso, 3)); u1 /= np.linalg.norm(u1, axis=1, keepdims=True)
        u2 = rng.normal(size=(n_iso, 3)); u2 /= np.linalg.norm(u2, axis=1, keepdims=True)
        q_ones = np.ones(n_iso)
        for i in range(n_a):
            v1 = self.a_grid[i] * u1
            for j in range(i, n_a):
                v2 = self.a_grid[j] * u2
                a_rem = hbr16_final_spin_mag(q_ones, v1, v2)
                erad = bmr12_erad_frac(q_ones, v1[:, 2], v2[:, 2])
                dlnm_rem = np.log(2.0 * (1.0 - erad))
                dj_f = dlnm_rem / self.dlnm
                dj_lo = np.floor(dj_f).astype(int)
                fj = dj_f - dj_lo
                k_lo, k_hi, wk_lo, wk_hi = deposit_linear_1d(a_rem, self.a_grid)
                mat = np.zeros((self.ndj, n_a))
                j0 = np.clip(dj_lo - self.dj_min, 0, self.ndj - 1)
                j1 = np.clip(dj_lo + 1 - self.dj_min, 0, self.ndj - 1)
                np.add.at(mat, (j0, k_lo), (1.0 - fj) * wk_lo / n_iso)
                np.add.at(mat, (j0, k_hi), (1.0 - fj) * wk_hi / n_iso)
                np.add.at(mat, (j1, k_lo), fj * wk_lo / n_iso)
                np.add.at(mat, (j1, k_hi), fj * wk_hi / n_iso)
                self.K2G[i, j] = mat
                self.K2G[j, i] = mat

        self.T_conv = {}
        self.Km_cache = {}
        self.acc_grid = {}

    def prepare_detector(self, dname, sigma_lnm, sigma_chi):
        if dname not in self.T_conv:
            T = np.empty((self.n_a, self.n_a, len(self.chi_grid)))
            for i in range(self.n_a):
                for j in range(i, self.n_a):
                    p = trap_chi_eff_pdf_convolved(self.a_grid[i], self.a_grid[j], self.chi_grid, sigma_chi)
                    p = np.maximum(p, 1e-300)
                    p /= float(np.sum(p * self.w_chi))
                    T[i, j] = p
                    T[j, i] = p
            self.T_conv[dname] = T
        if sigma_lnm not in self.Km_cache:
            diff = self.lnm_grid[:, None] - self.lnm_grid[None, :]
            self.Km_cache[sigma_lnm] = np.exp(-0.5 * (diff / sigma_lnm) ** 2) / (np.sqrt(2.0 * np.pi) * sigma_lnm)

    def prepare_accretion(self, aname, z_cut, lambda_scale, alpha_z=1.0, mdot_cap=10.0, gamma_m=1.0):
        if aname not in self.acc_grid:
            # Solve directly on all cell edges so finite-volume advection has zero aliasing
            m_edges = np.exp(self.lnm_edges)
            mf_e, ld_e = solve_accretion_on_grid(
                m_edges, z_cut=z_cut, lambda_scale=lambda_scale,
                alpha_z=alpha_z, mdot_cap=mdot_cap, gamma_m=gamma_m,
            )
            self.acc_grid[aname] = (np.log(mf_e), ld_e)

    def build_birth_grid(self, model, f_cool=0.0, same_mass_as_A=False,
                         legacy_mass_B=False, m_c_A=15.0, m_lo=M_LO):
        """Return birth single-BH weight grid P0[j, k] summing to 1."""
        if model == "A" or same_mass_as_A:
            p_m = mass_pdf_A(self.lnm_grid, m_c=m_c_A, m_lo=m_lo)
        elif legacy_mass_B:
            p_m = mass_pdf_B_abundance_legacy(self.lnm_grid, m_c=15.0, m_lo=m_lo)
        else:
            p_m = mass_pdf_B_number(self.lnm_grid, m_c=15.0, m_lo=m_lo)
        wm = p_m * self.w_lnm
        wm /= float(wm.sum())
        P0 = np.zeros((len(self.lnm_grid), self.n_a))
        if model == "A" or f_cool >= 1.0:
            P0[:, 0] = wm
        else:
            P0[:, 0] = f_cool * wm
            P0 += (1.0 - f_cool) * wm[:, None] * self.p_beta[None, :]
        return P0

    def apply_accretion(self, P_in, aname, f_retro=0.0):
        """Conservative finite-volume advection of P_in[j, k] under exact accretion map.

        Maps each input mass cell [e_j, e_{j+1}] continuously onto [ln M_f(e_j), ln M_f(e_{j+1})]
        with exact overlap fractions and local thin-disk spin-up Lambda_disk, eliminating
        picket-fence aliasing where d(ln M_f)/d(ln M_i) > 1. Fraction above M_HI = 100 M_sun
        is dropped into f_exited (exact probability conservation, NOT clamped). When f_retro > 0,
        a fraction f_retro of accreting BHs start in retrograde disks (spin down then flip prograde).
        """
        if aname == "none":
            return P_in.copy(), 0.0
        lnm_fe, ld_e = self.acc_grid[aname]
        edges = self.lnm_edges
        l0, l1 = float(edges[0]), float(edges[-1])
        nm = len(self.lnm_grid)
        P_out = np.zeros_like(P_in)
        f_ex = 0.0
        for j in range(nm):
            row = P_in[j]
            sr = float(row.sum())
            if sr <= 0.0:
                continue
            y_lo = float(lnm_fe[j])
            y_hi = float(lnm_fe[j + 1])
            cell_len = y_hi - y_lo
            if y_lo >= l1 or y_hi <= l0:
                f_ex += sr
                continue
            if cell_len <= 1e-14:
                k_idx = min(int(np.searchsorted(edges, y_lo, side="right")) - 1, nm - 1)
                ld_loc = 0.5 * (float(ld_e[j]) + float(ld_e[j + 1]))
                if ld_loc > 0.0:
                    ad = np.zeros(self.n_a)
                    af_pro = spin_up_bardeen_exact(self.a_grid, ld_loc)
                    kl, kh, wl, wh = deposit_linear_1d(af_pro, self.a_grid)
                    np.add.at(ad, kl, (1.0 - f_retro) * row * wl)
                    np.add.at(ad, kh, (1.0 - f_retro) * row * wh)
                    if f_retro > 0.0:
                        af_ret = np.abs(spin_evolve_bardeen_signed_exact(-self.a_grid, ld_loc))
                        klr, khr, wlr, whr = deposit_linear_1d(af_ret, self.a_grid)
                        np.add.at(ad, klr, f_retro * row * wlr)
                        np.add.at(ad, khr, f_retro * row * whr)
                else:
                    ad = row
                P_out[k_idx] += ad
                continue
            if y_hi > l1:
                f_ex += sr * ((y_hi - max(y_lo, l1)) / cell_len)
            if y_lo < l0:
                f_ex += sr * ((min(y_hi, l0) - y_lo) / cell_len)
            a_lo = max(y_lo, l0)
            a_hi = min(y_hi, l1)
            k_start = max(int(np.searchsorted(edges, a_lo, side="right")) - 1, 0)
            k_end = min(int(np.searchsorted(edges, a_hi, side="left")), nm)
            ld_lo, ld_hi = float(ld_e[j]), float(ld_e[j + 1])
            for k in range(k_start, k_end):
                ov_lo = max(a_lo, float(edges[k]))
                ov_hi = min(a_hi, float(edges[k + 1]))
                if ov_hi <= ov_lo:
                    continue
                frac = (ov_hi - ov_lo) / cell_len
                t_mid = (0.5 * (ov_lo + ov_hi) - y_lo) / cell_len
                ld_loc = (1.0 - t_mid) * ld_lo + t_mid * ld_hi
                if ld_loc > 0.0:
                    ad = np.zeros(self.n_a)
                    af_pro = spin_up_bardeen_exact(self.a_grid, ld_loc)
                    kl, kh, wl, wh = deposit_linear_1d(af_pro, self.a_grid)
                    np.add.at(ad, kl, (1.0 - f_retro) * row * wl)
                    np.add.at(ad, kh, (1.0 - f_retro) * row * wh)
                    if f_retro > 0.0:
                        af_ret = np.abs(spin_evolve_bardeen_signed_exact(-self.a_grid, ld_loc))
                        klr, khr, wlr, whr = deposit_linear_1d(af_ret, self.a_grid)
                        np.add.at(ad, klr, f_retro * row * wlr)
                        np.add.at(ad, khr, f_retro * row * whr)
                    P_out[k] += frac * ad
                else:
                    P_out[k] += frac * row
        return P_out, float(f_ex)

    def apply_2g_mergers(self, P_1g):
        """Form 2g remnants with HBR16 final spin and BMR12 remnant mass growth from P_1g.

        Returns (P_2g_in_window, f_exited_2g), where f_exited_2g includes both parents
        already > 100 M_sun (whose remnants are > 190 M_sun) and remnants growing past 100 M_sun.
        """
        nm = len(self.lnm_grid)
        wt = P_1g.sum(axis=1)
        PA = np.divide(P_1g, wt[:, None], out=np.zeros_like(P_1g), where=wt[:, None] > 1e-15)
        M = (PA @ self.K2G.reshape(self.n_a, -1)).reshape(nm, self.n_a, self.ndj * self.n_a)
        dist = np.einsum("jk,jkm->jm", PA, M).reshape(nm, self.ndj, self.n_a)
        dist *= wt[:, None, None]
        P_2g = np.zeros_like(P_1g)
        f_ex = 1.0 - float(wt.sum())
        for idx_dj in range(self.ndj):
            shift = self.dj_min + idx_dj
            if shift < 0:
                continue
            n_keep = nm - shift
            if n_keep > 1:
                P_2g[shift:nm - 1] += dist[:n_keep - 1, idx_dj, :]
                # Boundary cell nm-1 covers [ln(100)-d/2, ln(100)]; half of shifted full cell exits >100 M_sun
                P_2g[nm - 1] += 0.5 * dist[n_keep - 1, idx_dj, :]
                f_ex += 0.5 * float(dist[n_keep - 1, idx_dj, :].sum())
                f_ex += float(dist[n_keep:, idx_dj, :].sum())
            elif n_keep == 1:
                P_2g[nm - 1] += 0.5 * dist[0, idx_dj, :]
                f_ex += 0.5 * float(dist[0, idx_dj, :].sum())
                f_ex += float(dist[1:, idx_dj, :].sum())
            else:
                f_ex += float(dist[:, idx_dj, :].sum())
        return P_2g, float(f_ex)

    def evolve_population(self, P0, aname, f_core, ordering="acc_then_2g"):
        """Evolve birth grid P0 under accretion + 2g mergers with remnant mass growth.

        Returns (P_bh_in_window, stats_dict) conserving total probability to machine precision.
        """
        if ordering == "acc_then_2g":
            P1, ex1 = self.apply_accretion(P0, aname)
            if f_core > 0.0:
                P2, ex2 = self.apply_2g_mergers(P1)
            else:
                P2, ex2 = np.zeros_like(P1), 0.0
        elif ordering == "2g_then_acc":
            P1, ex1 = self.apply_accretion(P0, aname)
            if f_core > 0.0:
                P2_birth, ex2_birth = self.apply_2g_mergers(P0)
                P2, ex2_acc = self.apply_accretion(P2_birth, aname)
                ex2 = ex2_birth + ex2_acc
            else:
                P2, ex2 = np.zeros_like(P1), 0.0
        else:
            raise ValueError(f"Unknown ordering: {ordering}")

        P_bh = (1.0 - f_core) * P1 + f_core * P2
        f_ex_tot = (1.0 - f_core) * ex1 + f_core * ex2
        in_win_tot = float(P_bh.sum())
        if abs(in_win_tot + f_ex_tot - 1.0) > 1e-10:
            raise RuntimeError(f"Probability conservation violated: {in_win_tot} + {f_ex_tot}")
        f_2g_win = float(f_core * P2.sum() / in_win_tot) if (f_core > 0.0 and in_win_tot > 0.0) else 0.0
        stats = {
            "f_exited_total": float(f_ex_tot),
            "f_exited_1g": float(ex1),
            "f_exited_2g": float(ex2),
            "f_2g_in_window": f_2g_win,
        }
        return P_bh, stats

    def build_obs_2d(self, P_bh, dname, sigma_lnm):
        """Construct exact noise-convolved 2D observable PDF p(lnm_obs, chi_obs)."""
        P_norm = P_bh / float(P_bh.sum())
        pm = P_norm.sum(axis=1)
        PA = np.divide(P_norm, pm[:, None], out=np.zeros_like(P_norm), where=pm[:, None] > 1e-15)
        T = self.T_conv[dname]
        M = (PA @ T.reshape(self.n_a, -1)).reshape(len(self.lnm_grid), self.n_a, len(self.chi_grid))
        p_2d_c = pm[:, None] * np.einsum("jk,jkc->jc", PA, M)
        p_obs = self.Km_cache[sigma_lnm] @ p_2d_c
        p_obs = np.maximum(p_obs, 1e-300)
        p_obs /= float(np.sum(p_obs * self.w_2d))
        return p_obs


# ----------------------------------------------------------------------
# 6. KL Divergence, Analytic CLT N_det^90 & Finite-N MC Verification
# ----------------------------------------------------------------------
def kl_and_n90_1d(x_grid, p, q):
    dx = x_grid[1] - x_grid[0]
    w = np.full_like(x_grid, dx); w[0] *= 0.5; w[-1] *= 0.5
    p = np.maximum(p, 1e-300); q = np.maximum(q, 1e-300)
    p = p / float(np.sum(p * w)); q = q / float(np.sum(q * w))
    llr = np.log(p / q)
    kl = float(np.sum(w * p * llr))
    if kl <= 1e-12:
        return 0.0, 0.0, float("inf")
    var = float(np.sum(w * p * (llr - kl) ** 2))
    sqN = (Z_90 * np.sqrt(var) + np.sqrt((Z_90**2) * var + 4.0 * kl * LN_10)) / (2.0 * kl)
    return kl, var, float(sqN**2)


def mc_bayes_factor_stats(pA, pB, n_det_list, w_2d=W_2D, n_rep=800, seed=42):
    """Exact 2D KL, Var(llr), analytic CLT N90, and finite-N Monte Carlo verification."""
    pm = pA * w_2d
    pm /= float(pm.sum())
    llr = np.log(np.maximum(pA, 1e-300) / np.maximum(pB, 1e-300))
    mu_1 = float(np.sum(pm * llr))
    var_1 = float(np.sum(pm * (llr - mu_1) ** 2))
    if mu_1 <= 1e-12:
        mu_1, var_1, n90_clt = 0.0, 0.0, float("inf")
    else:
        sqN = (Z_90 * np.sqrt(var_1) + np.sqrt((Z_90**2) * var_1 + 4.0 * mu_1 * LN_10)) / (2.0 * mu_1)
        n90_clt = float(sqN**2)

    mc_out = {}
    if n_det_list:
        rng = np.random.default_rng(seed)
        flat_pm = pm.ravel()
        flat_llr = llr.ravel()
        for nd in n_det_list:
            idx = rng.choice(len(flat_pm), size=(n_rep, nd), replace=True, p=flat_pm)
            lnbf = flat_llr[idx].sum(axis=1)
            mc_out[str(nd)] = {
                "mean_lnBF": float(lnbf.mean()),
                "std_lnBF": float(lnbf.std(ddof=1)),
                "se_mean": float(lnbf.std(ddof=1) / np.sqrt(n_rep)),
                "P_BF_gt_10": float(np.mean(lnbf > LN_10)),
            }
    return {"KL_nats": mu_1, "var_llr": var_1, "N90_analytic_CLT": n90_clt, "mc": mc_out}


# ----------------------------------------------------------------------
# 7. Redshift-evolution discriminator (Stasenko 2025 vs Poisson)
# ----------------------------------------------------------------------
def redshift_shape_pdf(z_grid, mode="poisson", z_sup=2.0):
    """Normalized observable merger redshift PDF dN/dz / N on [0, z_max]."""
    tz = t_of_z_yr(z_grid)
    tsup = float(t_of_z_yr(z_sup)[0])
    if mode == "poisson":
        R = (tz / tz[0]) ** (-34.0 / 37.0)
    else:
        R = np.where(tz <= tsup,
                     (tsup / tz[0]) ** (-45.0 / 14.0) * (tz / tsup) ** (-34.0 / 37.0),
                     (tz / tz[0]) ** (-45.0 / 14.0))
    dN = R * dVc_dz_shape(z_grid) / (1.0 + z_grid)
    dz = z_grid[1] - z_grid[0]
    w = np.full_like(z_grid, dz); w[0] *= 0.5; w[-1] *= 0.5
    return dN / np.sum(dN * w)


# ----------------------------------------------------------------------
# 8. Random-pairing MC cross-check (for sensitivity disclosure)
# ----------------------------------------------------------------------
def run_pairing_sensitivity_mc(f_core=0.5, f_cool=0.5, seed=314):
    """Compare equal-mass 1g+1g & observable pairing vs random unequal-mass pairing (no accr)."""
    out = {}
    for parent_mode, obs_mode in [("equal_mass", "equal_mass"),
                                  ("random", "equal_mass"),
                                  ("random", "random_m1")]:
        rng = np.random.default_rng(seed)
        N = 150000

        def sample_m(model, same_mass=False):
            pm = mass_pdf_A(LNM_GRID) if (model == "A" or same_mass) else mass_pdf_B_number(LNM_GRID)
            cdf = np.cumsum(pm * W_LNM); cdf /= cdf[-1]
            return np.exp(np.interp(rng.random(N), np.r_[0.0, cdf], np.r_[LNM_GRID[0], LNM_GRID]))

        def build_one(model, same_mass=False):
            m0 = sample_m(model, same_mass=same_mass)
            if model == "A":
                a0 = np.full(N, 1e-3)
            else:
                a0 = np.where(rng.random(N) < f_cool, 1e-3, beta_dist.rvs(3.5, 2.0, size=N, random_state=rng))
            n2 = int(round(f_core * N)); n1 = N - n2
            i1 = rng.integers(0, N, size=n2)
            if parent_mode == "equal_mass":
                m1 = m0[i1]; m2 = m1.copy(); a1 = a0[i1]
                a2 = (np.full(n2, 1e-3) if model == "A"
                      else np.where(rng.random(n2) < f_cool, 1e-3, beta_dist.rvs(3.5, 2.0, size=n2, random_state=rng)))
            else:
                i2 = rng.integers(0, N, size=n2)
                m1, m2, a1, a2 = m0[i1], m0[i2], a0[i1], a0[i2]
            swap = m2 > m1
            mhi = np.where(swap, m2, m1); mlo = np.where(swap, m1, m2)
            ahi = np.where(swap, a2, a1); alo = np.where(swap, a1, a2)
            q = mlo / mhi
            u1 = rng.normal(size=(n2, 3)); u1 /= np.linalg.norm(u1, axis=1, keepdims=True)
            u2 = rng.normal(size=(n2, 3)); u2 /= np.linalg.norm(u2, axis=1, keepdims=True)
            v1 = ahi[:, None] * u1; v2 = alo[:, None] * u2
            a2g = hbr16_final_spin_mag(q, v1, v2)
            m2g = (1.0 - bmr12_erad_frac(q, v1[:, 2], v2[:, 2])) * (mhi + mlo)
            ma = np.concatenate([m0[:n1], m2g]); aa = np.concatenate([a0[:n1], a2g])
            ok = (ma >= M_LO) & (ma <= M_HI)
            ma, aa = ma[ok], aa[ok]

            Ne = 200000
            if obs_mode == "equal_mass":
                ord_ = np.argsort(ma); ms, as_ = ma[ord_], aa[ord_]
                k1 = rng.integers(0, len(ms), size=Ne)
                k2 = np.clip(k1 + rng.integers(-150, 151, size=Ne), 0, len(ms) - 1)
                mo = 0.5 * (ms[k1] + ms[k2])
                ce = 0.5 * (as_[k1] * rng.uniform(-1, 1, Ne) + as_[k2] * rng.uniform(-1, 1, Ne))
            else:
                k1 = rng.integers(0, len(ma), size=Ne); k2 = rng.integers(0, len(ma), size=Ne)
                mo = np.maximum(ma[k1], ma[k2])
                ce = (ma[k1] * aa[k1] * rng.uniform(-1, 1, Ne) + ma[k2] * aa[k2] * rng.uniform(-1, 1, Ne)) / (ma[k1] + ma[k2])

            H, _, _ = np.histogram2d(
                np.log(mo), ce,
                bins=[np.linspace(LNM_GRID[0] - DLNM / 2, LNM_GRID[-1] + DLNM / 2, len(LNM_GRID) + 1),
                      np.linspace(CHI_GRID[0] - DCHI / 2, CHI_GRID[-1] + DCHI / 2, len(CHI_GRID) + 1)],
            )
            p2 = H / (H.sum() * DLNM * DCHI)
            res_d = {}
            for dn, sl, sc in [("LVK_O4", 0.15, 0.12), ("ET_CE", 0.02, 0.02)]:
                Km = np.exp(-0.5 * ((LNM_GRID[:, None] - LNM_GRID[None, :]) / sl) ** 2) / (np.sqrt(2 * np.pi) * sl)
                Kc = np.exp(-0.5 * ((CHI_GRID[:, None] - CHI_GRID[None, :]) / sc) ** 2) / (np.sqrt(2 * np.pi) * sc)
                po = np.maximum((Km @ (p2 * DLNM)) @ (Kc.T * DCHI), 1e-300)
                po /= float(np.sum(po * W_2D))
                res_d[dn] = po
            return res_d

        pA = build_one("A", same_mass=False)
        pB = build_one("B", same_mass=False)
        pB_sm = build_one("B", same_mass=True)
        key = f"parent_{parent_mode}__obs_{obs_mode}"
        out[key] = {}
        for dn in ["LVK_O4", "ET_CE"]:
            _, _, ns = kl_and_n90_1d(CHI_GRID, W_LNM @ pA[dn], W_LNM @ pB[dn])
            _, _, nm = kl_and_n90_1d(LNM_GRID, pA[dn] @ W_CHI, pB[dn] @ W_CHI)
            nj = mc_bayes_factor_stats(pA[dn], pB[dn], [], n_rep=0)["N90_analytic_CLT"]
            _, _, ns_sm = kl_and_n90_1d(CHI_GRID, W_LNM @ pA[dn], W_LNM @ pB_sm[dn])
            out[key][dn] = {
                "spin_only_N90": ns,
                "mass_only_N90": nm,
                "joint_N90": nj,
                "spin_only_matched_mass_N90": ns_sm,
            }
    return out


# ----------------------------------------------------------------------
# Main execution
# ----------------------------------------------------------------------
def main():
    t0 = time.time()
    print("[1/6] Running physics & numerical benchmarks...")
    # 1a. Bardeen (1970) from chi0=0 and arbitrary chi0 > 0
    mr_grid = np.linspace(1.0, 2.40, 100)
    chi_ode = spin_vs_mass_ratio_ode(mr_grid, chi0=0.0, chi_max=0.99999)
    bardeen_max_err = float(np.max(np.abs(bardeen_analytic_M_ratio(chi_ode) - mr_grid)))

    nonzero_chi0_max_err = 0.0
    for mi in [15.0, 22.0, 30.0]:
        for c0 in [1e-3, 0.3, 0.65, 0.9]:
            _, cf_ode, _, ldisk = evolve_pbh_accretion(mi, z_cut=10.0, lambda_scale=1.0, chi0=c0)
            cf_ana = float(spin_up_bardeen_exact(c0, ldisk))
            nonzero_chi0_max_err = max(nonzero_chi0_max_err, abs(cf_ode - cf_ana))

    # 1a-ii. Exact closed-form sub-Eddington solution M(z)=M_i/(1 - lam*I(z)*M_i) and exact lambda-scaling symmetry
    acc_analytic_bench = {}
    for zc in [10.0, 7.0]:
        def _integrand_z(z_val):
            H_yr = H0_S * E_z(z_val) * SEC_PER_YR
            return (0.016 / TAU_SALP_YR) * (((1.0 + z_val) / 20.0) ** (-1.0)) / ((1.0 + z_val) * H_yr)
        I_zc, _ = quad(_integrand_z, zc, 300.0, epsabs=1e-13, epsrel=1e-12)
        mf_ode10, _, _, _ = evolve_pbh_accretion(10.0, z_cut=zc, lambda_scale=1.0)
        mf_ana10 = 10.0 / (1.0 - I_zc * 10.0)
        max_sym_m, max_sym_c = 0.0, 0.0
        for lam_t in [0.3, 0.5, 0.75]:
            for mi_t in [15.0, 30.0, 60.0]:
                mf1, cf1, _, _ = evolve_pbh_accretion(mi_t, z_cut=zc, lambda_scale=lam_t)
                mf2, cf2, _, _ = evolve_pbh_accretion(lam_t * mi_t, z_cut=zc, lambda_scale=1.0)
                max_sym_m = max(max_sym_m, abs(mf1 - mf2 / lam_t) / mf1)
                max_sym_c = max(max_sym_c, abs(cf1 - cf2))
        acc_analytic_bench[f"zcut_{int(zc)}"] = {
            "I_zcut_Msun_inv": float(I_zc),
            "M_pole_lam1_Msun": float(1.0 / I_zc),
            "M_onset_exact_lam1_Msun": float(1.0 / (0.016 * 20.0 / (1.0 + zc) + I_zc)),
            "M_i10_ode_vs_analytic_rel_err": float(abs(mf_ode10 - mf_ana10) / mf_ana10),
            "lambda_scaling_sym_max_rel_M_err": float(max_sym_m),
            "lambda_scaling_sym_max_chi_err": float(max_sym_c),
        }

    # 1b. HBR16 & BMR12 benchmarks
    a_eq = float(hbr16_final_spin_mag(1.0, np.zeros(3), np.zeros(3)))
    erad_0 = float(bmr12_erad_frac(1.0, 0.0, 0.0))
    erad_pos = float(bmr12_erad_frac(1.0, 1.0, 1.0))
    erad_neg = float(bmr12_erad_frac(1.0, -1.0, -1.0))

    # 1c. Exact closed-form trapezoidal convolution benchmark vs ultra-fine quadrature
    u_fine = np.linspace(-1.0, 1.0, 20001)
    du_f = u_fine[1] - u_fine[0]
    trap_max_err = 0.0
    for a1t, a2t in [(0.686, 1e-3), (0.686, 0.686), (0.998, 0.4)]:
        p_ex = trap_chi_eff_pdf_convolved(a1t, a2t, CHI_GRID, 0.02)
        h1, h2 = 0.5 * max(a1t, a2t), 0.5 * min(a1t, a2t)
        au = np.abs(u_fine)
        p_u = np.where(au <= h1 - h2, 1.0 / (2 * h1),
                       np.where(au <= h1 + h2, (h1 + h2 - au) / (4 * h1 * h2), 0.0))
        p_u /= np.sum(p_u) * du_f
        Kf = np.exp(-0.5 * ((CHI_GRID[:, None] - u_fine[None, :]) / 0.02) ** 2) / (np.sqrt(2 * np.pi) * 0.02)
        trap_max_err = max(trap_max_err, float(np.max(np.abs(p_ex - Kf @ (p_u * du_f)))))

    # 1d. Intrinsic mass template statistics
    pA0 = mass_pdf_A(LNM_GRID)
    pB0 = mass_pdf_B_number(LNM_GRID)
    pB0_leg = mass_pdf_B_abundance_legacy(LNM_GRID)
    mass_stats = {
        "m_mode_A_num_Msun": float(M_GRID[np.argmax(pA0)]),
        "m_peak_A_abundance_Msun": float(15.0 * np.exp(0.6**2)),
        "m_gmean_A_Msun": float(np.exp(np.sum(pA0 * LNM_GRID * W_LNM))),
        "m_break_B_Msun": 15.0,
        "m_mode_B_num_Msun": float(M_GRID[np.argmax(pB0)]),
        "m_gmean_B_num_Msun": float(np.exp(np.sum(pB0 * LNM_GRID * W_LNM))),
        "m_gmean_B_legacy_abundance_Msun": float(np.exp(np.sum(pB0_leg * LNM_GRID * W_LNM))),
        "frac_A_gt_15p8": float(np.sum(pA0[M_GRID >= 15.8] * W_LNM[M_GRID >= 15.8])),
        "frac_A_gt_25p1": float(np.sum(pA0[M_GRID >= 25.1] * W_LNM[M_GRID >= 25.1])),
        "frac_B_num_gt_15p8": float(np.sum(pB0[M_GRID >= 15.8] * W_LNM[M_GRID >= 15.8])),
        "frac_B_num_gt_25p1": float(np.sum(pB0[M_GRID >= 25.1] * W_LNM[M_GRID >= 25.1])),
        "n_m_grid": int(len(LNM_GRID)),
        "dlnm": float(DLNM),
    }

    # 1e. Accretion transition curves (both chi0 = 1e-3 and chi0 = 0.636; baseline lambda=1 & lower-rate checks)
    m_acc_tab = np.geomspace(1.0, 100.0, 21)
    acc_curves = {}
    for ck, zc, lam_c in [
        ("zcut_30", 30.0, 1.0),
        ("zcut_15", 15.0, 1.0),
        ("zcut_10", 10.0, 1.0),
        ("zcut_7", 7.0, 1.0),
        ("zcut_10_lam0p5", 10.0, 0.5),
        ("zcut_7_lam0p3", 7.0, 0.3),
    ]:
        mf_l, cf0_l, cfhi_l, lam_l, ldisk_l = [], [], [], [], []
        for mi in m_acc_tab:
            mf, cf0, lam, ld = evolve_pbh_accretion(mi, z_cut=zc, lambda_scale=lam_c, chi0=1e-3)
            cfhi = float(spin_up_bardeen_exact(0.636, ld))
            mf_l.append(mf); cf0_l.append(cf0); cfhi_l.append(cfhi)
            lam_l.append(lam); ldisk_l.append(ld)
        acc_curves[ck] = {
            "M_init": m_acc_tab.tolist(),
            "M_final": mf_l,
            "chi_final_from_0": cf0_l,
            "chi_final_from_0636": cfhi_l,
            "Lambda_acc": lam_l,
            "Lambda_disk": ldisk_l,
        }
    print(f"  Bardeen err (chi0=0): {bardeen_max_err:.2e} | nonzero-chi0 err: {nonzero_chi0_max_err:.2e}")
    print(f"  HBR16(q=1,0,0) = {a_eq:.5f} | BMR12 E_rad/M(0,+1,-1) = {erad_0:.5f}, {erad_pos:.5f}, {erad_neg:.5f}")
    print(f"  Exact trap-conv err: {trap_max_err:.2e} | gmean A={mass_stats['m_gmean_A_Msun']:.2f}, B_num={mass_stats['m_gmean_B_num_Msun']:.2f} M_sun")

    # ------------------------------------------------------------------
    print("[2/6] Building exact 401-node deterministic population engine...")
    engine = PopulationEngine(n_a=51, n_iso=2000, n_beta_q=400)
    detectors = {
        "LVK_O4": {"sigma_lnm": 0.15, "sigma_chi": 0.12},
        "ET_CE":  {"sigma_lnm": 0.02, "sigma_chi": 0.02},
    }
    for dname, dcfg in detectors.items():
        engine.prepare_detector(dname, dcfg["sigma_lnm"], dcfg["sigma_chi"])

    acc_regimes = {
        "none":     (30.0, 0.0),
        "moderate": (10.0, 1.0),
        "strong":   (7.0,  1.0),
    }
    for aname, (zc, lam) in acc_regimes.items():
        engine.prepare_accretion(aname, zc, lam)

    # Check exact accretion ODE vs 25-node interpolation accuracy
    mn25 = np.geomspace(1.0, 100.0, 25)
    mf25, ld25 = solve_accretion_on_grid(mn25, z_cut=7.0, lambda_scale=1.0)
    lnmf_ex_e, ld_ex_e = engine.acc_grid["strong"]
    lnmf_ex = np.interp(LNM_GRID, engine.lnm_edges, lnmf_ex_e)
    ld_ex = np.interp(LNM_GRID, engine.lnm_edges, ld_ex_e)
    in_w7 = lnmf_ex <= np.log(100.0)
    acc_ode_interp_err_25 = {
        "max_dlnMf_in_window_zcut7": float(np.max(np.abs(np.interp(LNM_GRID[in_w7], np.log(mn25), np.log(mf25)) - lnmf_ex[in_w7]))),
        "max_dLambda_disk_in_window_zcut7": float(np.max(np.abs(np.interp(LNM_GRID[in_w7], np.log(mn25), ld25) - ld_ex[in_w7]))),
    }

    # Exact null calibration test (p_B = p_A and matched-mass f_cool=1 across all regimes & f_core)
    P0_A = engine.build_birth_grid("A")
    P_null, _ = engine.evolve_population(P0_A, "none", 0.0)
    pA_null = engine.build_obs_2d(P_null, "LVK_O4", 0.15)
    null_test = mc_bayes_factor_stats(pA_null, pA_null, [100, 500], n_rep=800, seed=1)

    matched_null_max_kl = 0.0
    P0_B_sm1 = engine.build_birth_grid("B", f_cool=1.0, same_mass_as_A=True)
    for aname in acc_regimes:
        for fc in [0.0, 0.25, 0.5]:
            PA_t, _ = engine.evolve_population(P0_A, aname, fc)
            PB_t, _ = engine.evolve_population(P0_B_sm1, aname, fc)
            pA_t = engine.build_obs_2d(PA_t, "ET_CE", 0.02)
            pB_t = engine.build_obs_2d(PB_t, "ET_CE", 0.02)
            matched_null_max_kl = max(matched_null_max_kl, mc_bayes_factor_stats(pA_t, pB_t, [])["KL_nats"])

    # MC convergence check (N_det=100, ET/CE, moderate accretion, f_core=0.10, f_cool=0)
    PA_c, _ = engine.evolve_population(P0_A, "moderate", 0.10)
    PB_c, _ = engine.evolve_population(engine.build_birth_grid("B", f_cool=0.0), "moderate", 0.10)
    pA_conv = engine.build_obs_2d(PA_c, "ET_CE", 0.02)
    pB_conv = engine.build_obs_2d(PB_c, "ET_CE", 0.02)
    mc_conv = {}
    for nrep in [50, 200, 800, 3200]:
        mc_conv[str(nrep)] = mc_bayes_factor_stats(pA_conv, pB_conv, [100], n_rep=nrep, seed=42)["mc"]["100"]

    # Small-N exact finite-N MC vs CLT verification (20,000 catalogs)
    def _exact_mc_n90_1d(x, p, q, n_max=60, n_rep=20000, seed=7):
        dx = x[1] - x[0]
        w = np.full_like(x, dx); w[0] *= 0.5; w[-1] *= 0.5
        p = np.maximum(p, 1e-300); q = np.maximum(q, 1e-300)
        pm = p * w; pm /= float(pm.sum())
        p /= float(np.sum(p * w)); q /= float(np.sum(q * w))
        llr = np.log(p / q)
        rng_m = np.random.default_rng(seed)
        idx = rng_m.choice(len(x), size=(n_rep, n_max), replace=True, p=pm)
        probs = np.mean(np.cumsum(llr[idx], axis=1) > LN_10, axis=0)
        n_mc = int(np.argmax(probs >= 0.90) + 1) if np.any(probs >= 0.90) else None
        return n_mc, probs

    finite_n_mc_check = {}
    P0_B0 = engine.build_birth_grid("B", f_cool=0.0)
    for dname, dcfg in detectors.items():
        sl = dcfg["sigma_lnm"]
        finite_n_mc_check[dname] = {}
        for aname in acc_regimes:
            PA_f, _ = engine.evolve_population(P0_A, aname, 0.0)
            PB_f, _ = engine.evolve_population(P0_B0, aname, 0.0)
            pA_f = engine.build_obs_2d(PA_f, dname, sl)
            pB_f = engine.build_obs_2d(PB_f, dname, sl)
            _, _, nclt_m = kl_and_n90_1d(LNM_GRID, pA_f @ W_CHI, pB_f @ W_CHI)
            nmc_m, pr_m = _exact_mc_n90_1d(LNM_GRID, pA_f @ W_CHI, pB_f @ W_CHI, n_max=15)
            _, _, nclt_s = kl_and_n90_1d(CHI_GRID, W_LNM @ pA_f, W_LNM @ pB_f)
            nmc_s, pr_s = _exact_mc_n90_1d(CHI_GRID, W_LNM @ pA_f, W_LNM @ pB_f, n_max=60)
            finite_n_mc_check[dname][aname] = {
                "mass_only_CLT": nclt_m,
                "mass_only_MC_N90": nmc_m,
                "mass_only_P_at_ceil_CLT": float(pr_m[int(np.ceil(nclt_m)) - 1]),
                "spin_00_CLT": nclt_s,
                "spin_00_MC_N90": nmc_s,
            }

    print(f"  Null test KL={null_test['KL_nats']:.2e} | matched-mass f_cool=1 max KL={matched_null_max_kl:.2e}")
    print(f"  25-node interp err (eliminated by 401-node ODE): dlnMf={acc_ode_interp_err_25['max_dlnMf_in_window_zcut7']:.3e}")

    # ------------------------------------------------------------------
    print("[3/6] Computing full revised & matched-mass distinguishability grids...")
    f_cores = [0.0, 0.05, 0.10, 0.25, 0.50]
    f_cools = [0.0, 0.25, 0.50, 0.75, 0.90, 1.00]

    # Pre-evolve all single-BH grids once (shared across detectors!)
    evolved_A = {}
    evolved_B = {}
    evolved_B_sm = {}
    exited_stats = {"Model_A": {}, "Model_B": {}}

    for aname in acc_regimes:
        evolved_A[aname] = {}
        evolved_B[aname] = {}
        evolved_B_sm[aname] = {}
        exited_stats["Model_A"][aname] = {}
        exited_stats["Model_B"][aname] = {}
        for fc in f_cores:
            PA, stA = engine.evolve_population(P0_A, aname, fc, ordering="acc_then_2g")
            evolved_A[aname][fc] = PA
            exited_stats["Model_A"][aname][f"{fc:.2f}"] = stA
            evolved_B[aname][fc] = {}
            evolved_B_sm[aname][fc] = {}
            for fcl in f_cools:
                P0_B = engine.build_birth_grid("B", f_cool=fcl)
                PB, stB = engine.evolve_population(P0_B, aname, fc, ordering="acc_then_2g")
                evolved_B[aname][fc][fcl] = PB
                if fcl == 0.0:
                    exited_stats["Model_B"][aname][f"{fc:.2f}"] = stB
                P0_Bsm = engine.build_birth_grid("B", f_cool=fcl, same_mass_as_A=True)
                PBsm, _ = engine.evolve_population(P0_Bsm, aname, fc, ordering="acc_then_2g")
                evolved_B_sm[aname][fc][fcl] = PBsm

    dist_results = {}
    spin_matched_results = {}
    joint_matched_results = {}

    for dname, dcfg in detectors.items():
        slnm = dcfg["sigma_lnm"]
        dist_results[dname] = {"mass_only": {}, "spin_only": {}, "joint": {}}
        spin_matched_results[dname] = {}
        joint_matched_results[dname] = {}

        for aname in acc_regimes:
            dist_results[dname]["mass_only"][aname] = {}
            dist_results[dname]["spin_only"][aname] = {}
            dist_results[dname]["joint"][aname] = {}
            spin_matched_results[dname][aname] = {}
            joint_matched_results[dname][aname] = {}

            for fc in f_cores:
                pA_j = engine.build_obs_2d(evolved_A[aname][fc], dname, slnm)
                pA_m = pA_j @ W_CHI
                pA_c = W_LNM @ pA_j

                # Mass-only (computed at f_cool=0; check sensitivity to f_cool via BMR12 spin-dep E_rad is <0.3%)
                pB_j0 = engine.build_obs_2d(evolved_B[aname][fc][0.0], dname, slnm)
                kl_m, _, n90_m = kl_and_n90_1d(LNM_GRID, pA_m, pB_j0 @ W_CHI)
                dist_results[dname]["mass_only"][aname][f"{fc:.2f}"] = {
                    "KL_nats": kl_m,
                    "N90_CLT": n90_m,
                    "f_exited_A": exited_stats["Model_A"][aname][f"{fc:.2f}"]["f_exited_total"],
                    "f_exited_B": exited_stats["Model_B"][aname][f"{fc:.2f}"]["f_exited_total"],
                }

                row_s, row_j, row_sm, row_jm = {}, {}, {}, {}
                for fcl in f_cools:
                    pB_j = pB_j0 if fcl == 0.0 else engine.build_obs_2d(evolved_B[aname][fc][fcl], dname, slnm)
                    kl_s, _, n90_s = kl_and_n90_1d(CHI_GRID, pA_c, W_LNM @ pB_j)
                    row_s[f"{fcl:.2f}"] = {"KL_nats": kl_s, "N90_CLT": n90_s}

                    st_j = mc_bayes_factor_stats(pA_j, pB_j, [5, 10, 50], n_rep=400, seed=101)
                    row_j[f"{fcl:.2f}"] = {
                        "KL_nats": st_j["KL_nats"],
                        "N90_CLT": st_j["N90_analytic_CLT"],
                        "P_BF10_N5": st_j["mc"]["5"]["P_BF_gt_10"],
                        "P_BF10_N10": st_j["mc"]["10"]["P_BF_gt_10"],
                        "P_BF10_N50": st_j["mc"]["50"]["P_BF_gt_10"],
                    }

                    pB_sm = engine.build_obs_2d(evolved_B_sm[aname][fc][fcl], dname, slnm)
                    kl_sm, _, n90_sm = kl_and_n90_1d(CHI_GRID, pA_c, W_LNM @ pB_sm)
                    row_sm[f"{fcl:.2f}"] = {"KL_nats": kl_sm, "N90_CLT": n90_sm}
                    st_jm = mc_bayes_factor_stats(pA_j, pB_sm, [], n_rep=0)
                    row_jm[f"{fcl:.2f}"] = {"KL_nats": st_jm["KL_nats"], "N90_CLT": st_jm["N90_analytic_CLT"]}

                dist_results[dname]["spin_only"][aname][f"{fc:.2f}"] = row_s
                dist_results[dname]["joint"][aname][f"{fc:.2f}"] = row_j
                spin_matched_results[dname][aname][f"{fc:.2f}"] = row_sm
                joint_matched_results[dname][aname][f"{fc:.2f}"] = row_jm

        print(f"  {dname} mass-only (fc=0.00 / 0.50):",
              {k: f"{dist_results[dname]['mass_only'][k]['0.00']['N90_CLT']:.2f}/{dist_results[dname]['mass_only'][k]['0.50']['N90_CLT']:.2f}" for k in acc_regimes})
        print(f"  {dname} spin-only FULL (0,0):", {k: round(dist_results[dname]["spin_only"][k]["0.00"]["0.00"]["N90_CLT"], 1) for k in acc_regimes})
        print(f"  {dname} spin-only FULL (0.5,0.5):", {k: round(dist_results[dname]["spin_only"][k]["0.50"]["0.50"]["N90_CLT"], 1) for k in acc_regimes})
        print(f"  {dname} spin-only MATCHED-MASS (0,0.9):", {k: round(spin_matched_results[dname][k]["0.00"]["0.90"]["N90_CLT"], 1) for k in acc_regimes})
        print(f"  {dname} spin-only MATCHED-MASS (0.5,0.5):", {k: round(spin_matched_results[dname][k]["0.50"]["0.50"]["N90_CLT"], 1) for k in acc_regimes})

    # Binary generation-class breakdown (1g+1g, 1g+2g, 2g+2g) under equal-mass pairing
    binary_class_fractions = {}
    for mlbl, P0_m in [("Model_A", P0_A), ("Model_B", engine.build_birth_grid("B", f_cool=0.0))]:
        P1_m, _ = engine.apply_accretion(P0_m, "none")
        P2_m, _ = engine.apply_2g_mergers(P1_m)
        binary_class_fractions[mlbl] = {}
        for fc in [0.25, 0.50]:
            w1 = (1.0 - fc) * P1_m.sum(axis=1)
            w2 = fc * P2_m.sum(axis=1)
            wt = w1 + w2
            tot = float(wt.sum())
            p1_loc = np.divide(w1, wt, out=np.zeros_like(wt), where=wt > 1e-15)
            p2_loc = np.divide(w2, wt, out=np.zeros_like(wt), where=wt > 1e-15)
            binary_class_fractions[mlbl][f"{fc:.2f}"] = {
                "f_1g1g": float(np.sum((wt / tot) * p1_loc**2)),
                "f_1g2g": float(np.sum((wt / tot) * 2.0 * p1_loc * p2_loc)),
                "f_2g2g": float(np.sum((wt / tot) * p2_loc**2)),
            }

    # ------------------------------------------------------------------
    print("[4/6] Running ablation, ordering, asymmetric-2g, mass-cutoff & pairing sensitivities...")
    # 4a. Step-by-step reviewer ablation checks
    ablation = {}
    # Fix 1 alone: legacy f_B(M) without 1/M, accretion on BOTH A & B, fc=0
    PA_str0, _ = engine.evolve_population(P0_A, "strong", 0.0)
    PB_leg_str00, _ = engine.evolve_population(engine.build_birth_grid("B", f_cool=0.0, legacy_mass_B=True), "strong", 0.0)
    PB_leg_str09, _ = engine.evolve_population(engine.build_birth_grid("B", f_cool=0.9, legacy_mass_B=True), "strong", 0.0)
    ablation["fix1_only_strong_accretion_legacy_massB"] = {}
    for dname, dcfg in detectors.items():
        sl = dcfg["sigma_lnm"]
        pA = engine.build_obs_2d(PA_str0, dname, sl)
        pB00 = engine.build_obs_2d(PB_leg_str00, dname, sl)
        pB09 = engine.build_obs_2d(PB_leg_str09, dname, sl)
        ablation["fix1_only_strong_accretion_legacy_massB"][dname] = {
            "mass_only_N90": kl_and_n90_1d(LNM_GRID, pA @ W_CHI, pB00 @ W_CHI)[2],
            "spin_only_fc0_fcl0_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA, W_LNM @ pB00)[2],
            "spin_only_fc0_fcl0p9_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA, W_LNM @ pB09)[2],
        }
    # Fix 2 alone (no accretion, legacy mass_B, symmetric 2g w/ mass growth at fc=fcl=0.5)
    PA_n05, _ = engine.evolve_population(P0_A, "none", 0.5)
    PB_leg_n05, _ = engine.evolve_population(engine.build_birth_grid("B", f_cool=0.5, legacy_mass_B=True), "none", 0.5)
    ablation["fix2_only_symmetric_2g_no_acc_legacy_massB"] = {}
    for dname, dcfg in detectors.items():
        sl = dcfg["sigma_lnm"]
        pA = engine.build_obs_2d(PA_n05, dname, sl)
        pB = engine.build_obs_2d(PB_leg_n05, dname, sl)
        ablation["fix2_only_symmetric_2g_no_acc_legacy_massB"][dname] = {
            "spin_only_fc0p5_fcl0p5_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA, W_LNM @ pB)[2],
            "mass_only_fc0p5_N90": kl_and_n90_1d(LNM_GRID, pA @ W_CHI, pB @ W_CHI)[2],
            "joint_fc0p5_fcl0p5_N90": mc_bayes_factor_stats(pA, pB, [])["N90_analytic_CLT"],
        }
    # Fix 3 alone: no accretion, fc=0, corrected dn_B/dln m ~ f_B(m)/m
    ablation["fix3_only_number_dist_no_acc_fc0"] = {
        dname: {"mass_only_N90": dist_results[dname]["mass_only"]["none"]["0.00"]["N90_CLT"]}
        for dname in detectors
    }

    # 4b. Early core-collapse ordering sensitivity (2g -> accretion)
    ordering_sens = {}
    for aname in ["moderate", "strong"]:
        ordering_sens[aname] = {}
        for fc in [0.25, 0.50]:
            PA_e2, stA_e2 = engine.evolve_population(P0_A, aname, fc, ordering="2g_then_acc")
            ordering_sens[aname][f"{fc:.2f}"] = {"f_exited_A": stA_e2["f_exited_total"]}
            for dname, dcfg in detectors.items():
                sl = dcfg["sigma_lnm"]
                pA = engine.build_obs_2d(PA_e2, dname, sl)
                d_row = {}
                for fcl in [0.0, 0.5, 0.9, 1.0]:
                    PB_e2, stB_e2 = engine.evolve_population(engine.build_birth_grid("B", f_cool=fcl), aname, fc, ordering="2g_then_acc")
                    PBsm_e2, _ = engine.evolve_population(engine.build_birth_grid("B", f_cool=fcl, same_mass_as_A=True), aname, fc, ordering="2g_then_acc")
                    pB = engine.build_obs_2d(PB_e2, dname, sl)
                    pBsm = engine.build_obs_2d(PBsm_e2, dname, sl)
                    d_row[f"{fcl:.2f}"] = {
                        "spin_full_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA, W_LNM @ pB)[2],
                        "spin_matched_mass_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA, W_LNM @ pBsm)[2],
                        "mass_only_N90": kl_and_n90_1d(LNM_GRID, pA @ W_CHI, pB @ W_CHI)[2],
                        "joint_N90": mc_bayes_factor_stats(pA, pB, [])["N90_analytic_CLT"],
                    }
                    if fcl == 0.0:
                        ordering_sens[aname][f"{fc:.2f}"]["f_exited_B"] = stB_e2["f_exited_total"]
                ordering_sens[aname][f"{fc:.2f}"][dname] = d_row

    # 4c. Asymmetric 2g core fractions (f_core,A != f_core,B), matched birth mass, no accretion & moderate accretion
    asym_pairs = [(0.50, 0.00), (0.50, 0.25), (0.50, 0.50), (0.25, 0.50), (0.00, 0.50)]
    asym_2g = {}
    for aname in ["none", "moderate"]:
        asym_2g[aname] = {}
        for fcA, fcB in asym_pairs:
            key = f"fcA_{fcA:.2f}_fcB_{fcB:.2f}"
            asym_2g[aname][key] = {}
            PA_a, _ = engine.evolve_population(P0_A, aname, fcA)
            for dname, dcfg in detectors.items():
                sl = dcfg["sigma_lnm"]
                pA = engine.build_obs_2d(PA_a, dname, sl)
                asym_2g[aname][key][dname] = {}
                for fcl in [0.0, 0.25, 0.50, 0.75, 0.90, 1.00]:
                    PB_a, _ = engine.evolve_population(engine.build_birth_grid("B", f_cool=fcl, same_mass_as_A=True), aname, fcB)
                    pB = engine.build_obs_2d(PB_a, dname, sl)
                    asym_2g[aname][key][dname][f"{fcl:.2f}"] = {
                        "spin_only_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA, W_LNM @ pB)[2],
                        "mass_only_N90": kl_and_n90_1d(LNM_GRID, pA @ W_CHI, pB @ W_CHI)[2],
                        "joint_N90": mc_bayes_factor_stats(pA, pB, [])["N90_analytic_CLT"],
                    }

    # 4d. Mass-template alignment & lower-cutoff M_lo sensitivity
    mass_sens = {}
    for label, mca, mlo in [
        ("default_modeA15_Mlo1", 15.0, 1.0),
        ("abundance_peak_matched_modeA10p47_Mlo1", 15.0 * np.exp(-(0.6**2)), 1.0),
        ("cutoff_Mlo3_modeA15", 15.0, 3.0),
        ("cutoff_Mlo5_modeA15", 15.0, 5.0),
    ]:
        mass_sens[label] = {}
        P0A_s = engine.build_birth_grid("A", m_c_A=mca, m_lo=mlo)
        P0B_s = engine.build_birth_grid("B", f_cool=0.0, m_lo=mlo)
        for aname in acc_regimes:
            PA_s, _ = engine.evolve_population(P0A_s, aname, 0.0)
            PB_s, _ = engine.evolve_population(P0B_s, aname, 0.0)
            mass_sens[label][aname] = {}
            for dname, dcfg in detectors.items():
                sl = dcfg["sigma_lnm"]
                pA = engine.build_obs_2d(PA_s, dname, sl)
                pB = engine.build_obs_2d(PB_s, dname, sl)
                mass_sens[label][aname][dname] = kl_and_n90_1d(LNM_GRID, pA @ W_CHI, pB @ W_CHI)[2]

    # 4e. Random unequal-mass parent & observable pairing sensitivity cross-check
    pairing_sens = run_pairing_sensitivity_mc(f_core=0.5, f_cool=0.5)

    # 4f. Extended physical & numerical robustness checks
    # (i) Retrograde-to-prograde thin-disk accretion (50% random initial disk orientation)
    retro_ode_max_err = 0.0
    for a0_r in [-0.95, -0.636, -0.3]:
        for ld_r in [0.05, 0.15, 0.4, 1.0]:
            def _rhs_r(lnm, y):
                a = float(np.clip(y[0], -0.9999, 0.998))
                r = float(r_isco_signed(a))
                Ei = np.sqrt(1.0 - 2.0 / (3.0 * r))
                Li = (2.0 / (3.0 * np.sqrt(3.0))) * (1.0 + 2.0 * np.sqrt(max(3.0 * r - 2.0, 0.0)))
                da = Li / Ei - 2.0 * a
                return [0.0] if (a >= 0.998 and da > 0.0) else [da]
            sol_r = solve_ivp(_rhs_r, (0.0, ld_r), [a0_r], method="RK45", rtol=1e-10, atol=1e-12)
            retro_ode_max_err = max(retro_ode_max_err, abs(float(sol_r.y[0, -1]) - float(spin_evolve_bardeen_signed_exact(a0_r, ld_r))))

    retro_sens = {"bardeen_retrograde_ode_max_abs_err": retro_ode_max_err}
    for aname in ["moderate", "strong"]:
        retro_sens[aname] = {}
        PA_r, _ = engine.apply_accretion(P0_A, aname, f_retro=0.5)
        for fcl in [0.0, 0.5, 0.9]:
            PB_r, _ = engine.apply_accretion(engine.build_birth_grid("B", f_cool=fcl), aname, f_retro=0.5)
            PBsm_r, _ = engine.apply_accretion(engine.build_birth_grid("B", f_cool=fcl, same_mass_as_A=True), aname, f_retro=0.5)
            retro_sens[aname][f"{fcl:.2f}"] = {}
            for dname, dcfg in detectors.items():
                sl = dcfg["sigma_lnm"]
                pA_r = engine.build_obs_2d(PA_r, dname, sl)
                pB_r = engine.build_obs_2d(PB_r, dname, sl)
                pBsm_r = engine.build_obs_2d(PBsm_r, dname, sl)
                retro_sens[aname][f"{fcl:.2f}"][dname] = {
                    "spin_full_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA_r, W_LNM @ pB_r)[2],
                    "spin_matched_mass_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA_r, W_LNM @ pBsm_r)[2],
                }

    # (ii) LVK-like mass-dependent GW detection-volume weighting sensitivity (f_core=0)
    sel_weights = {
        "uniform": np.ones_like(M_GRID),
        "power_m1p5": M_GRID ** 1.5,
        "LVK_O4_like_m2p2_exp70": (M_GRID ** 2.2) * np.exp(-((M_GRID / 70.0) ** 2)),
    }
    selection_sens = {}
    for sname, sw in sel_weights.items():
        selection_sens[sname] = {}
        for aname in acc_regimes:
            PA_w = evolved_A[aname][0.0] * sw[:, None]
            PB0_w = evolved_B[aname][0.0][0.0] * sw[:, None]
            PB9_w = evolved_B[aname][0.0][0.9] * sw[:, None]
            pA_l = engine.build_obs_2d(PA_w, "LVK_O4", 0.15)
            pB0_l = engine.build_obs_2d(PB0_w, "LVK_O4", 0.15)
            pB9_l = engine.build_obs_2d(PB9_w, "LVK_O4", 0.15)
            selection_sens[sname][aname] = {
                "LVK_mass_only_N90": kl_and_n90_1d(LNM_GRID, pA_l @ W_CHI, pB0_l @ W_CHI)[2],
                "LVK_spin_00_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA_l, W_LNM @ pB0_l)[2],
                "LVK_spin_0_0p9_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA_l, W_LNM @ pB9_l)[2],
                "LVK_joint_00_N90": mc_bayes_factor_stats(pA_l, pB0_l, [])["N90_analytic_CLT"],
            }

    # (iii) True Niemeyer-Jedamzik critical-collapse Model A vs log-normal Model A (f_core=0)
    rA_nj = M_GRID / 15.0
    pA_nj = (rA_nj ** (1.0 / 0.36)) * np.exp(-(rA_nj ** (1.0 / 0.36)))
    pA_nj /= float(np.sum(pA_nj * W_LNM))
    P0A_nj = np.zeros((len(LNM_GRID), engine.n_a))
    P0A_nj[:, 0] = pA_nj * W_LNM
    P0A_nj[:, 0] /= float(P0A_nj[:, 0].sum())
    nj_sens = {"m_gmean_NJ_Msun": float(np.exp(np.sum(pA_nj * LNM_GRID * W_LNM)))}
    for aname in acc_regimes:
        PA_nj, _ = engine.evolve_population(P0A_nj, aname, 0.0)
        nj_sens[aname] = {}
        for dname, dcfg in detectors.items():
            sl = dcfg["sigma_lnm"]
            pA_n = engine.build_obs_2d(PA_nj, dname, sl)
            pB0_n = engine.build_obs_2d(evolved_B[aname][0.0][0.0], dname, sl)
            pB9_n = engine.build_obs_2d(evolved_B[aname][0.0][0.9], dname, sl)
            nj_sens[aname][dname] = {
                "mass_only_N90": kl_and_n90_1d(LNM_GRID, pA_n @ W_CHI, pB0_n @ W_CHI)[2],
                "spin_00_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA_n, W_LNM @ pB0_n)[2],
                "spin_0_0p9_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA_n, W_LNM @ pB9_n)[2],
            }

    # (iv) Capture-cross-section-weighted (sigma_cap ~ m^2) 2g formation sensitivity (f_core=f_cool=0.5)
    cap2g_sens = {}
    w_cap = (M_GRID ** 2)[:, None]
    for aname in ["none", "moderate"]:
        P1A_c, _ = engine.apply_accretion(P0_A, aname)
        P1B_c, _ = engine.apply_accretion(engine.build_birth_grid("B", f_cool=0.5), aname)
        P1A_w = P1A_c * w_cap; P1A_w *= float(P1A_c.sum()) / float(P1A_w.sum())
        P1B_w = P1B_c * w_cap; P1B_w *= float(P1B_c.sum()) / float(P1B_w.sum())
        P2A_c, _ = engine.apply_2g_mergers(P1A_w)
        P2B_c, _ = engine.apply_2g_mergers(P1B_w)
        PA_cap = 0.5 * P1A_c + 0.5 * P2A_c
        PB_cap = 0.5 * P1B_c + 0.5 * P2B_c
        cap2g_sens[aname] = {}
        for dname, dcfg in detectors.items():
            sl = dcfg["sigma_lnm"]
            pA_cp = engine.build_obs_2d(PA_cap, dname, sl)
            pB_cp = engine.build_obs_2d(PB_cap, dname, sl)
            cap2g_sens[aname][dname] = {
                "spin_only_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA_cp, W_LNM @ pB_cp)[2],
                "mass_only_N90": kl_and_n90_1d(LNM_GRID, pA_cp @ W_CHI, pB_cp @ W_CHI)[2],
                "joint_N90": mc_bayes_factor_stats(pA_cp, pB_cp, [])["N90_analytic_CLT"],
            }

    # (v) GW recoil-kick retention comparison (Lousto & Zlochower 2011, arXiv:1108.2009)
    ths_k = np.linspace(0.0, 0.5 * np.pi, 91)
    _, vp_bench = lz11_recoil_kick_kms(
        np.ones_like(ths_k),
        np.column_stack([np.sin(ths_k), np.zeros_like(ths_k), np.cos(ths_k)]),
        np.column_stack([-np.sin(ths_k), np.zeros_like(ths_k), np.cos(ths_k)]),
        np.random.default_rng(0),
    )
    rng_k = np.random.default_rng(99)
    n_k = 50000
    q_k = rng_k.uniform(0.5, 1.0, n_k)
    recoil_sens = {
        "lz11_hangup_max_kms": float(vp_bench.max()),
        "lz11_superkick_theta90_kms": float(vp_bench[-1]),
    }
    for klbl, a1m, a2m in [
        ("Model_A_spinless", np.full(n_k, 1e-3), np.full(n_k, 1e-3)),
        ("Model_B_uncooled_fcool0", beta_dist.rvs(3.5, 2.0, size=n_k, random_state=rng_k),
         beta_dist.rvs(3.5, 2.0, size=n_k, random_state=rng_k)),
        ("Model_B_fcool0p5",
         np.where(rng_k.random(n_k) < 0.5, 1e-3, beta_dist.rvs(3.5, 2.0, size=n_k, random_state=rng_k)),
         np.where(rng_k.random(n_k) < 0.5, 1e-3, beta_dist.rvs(3.5, 2.0, size=n_k, random_state=rng_k))),
    ]:
        u1k = rng_k.normal(size=(n_k, 3)); u1k /= np.linalg.norm(u1k, axis=1, keepdims=True)
        u2k = rng_k.normal(size=(n_k, 3)); u2k /= np.linalg.norm(u2k, axis=1, keepdims=True)
        vk, _ = lz11_recoil_kick_kms(q_k, a1m[:, None] * u1k, a2m[:, None] * u2k, rng_k)
        recoil_sens[klbl] = {
            "median_vkick_kms": float(np.median(vk)),
            "P_retained_vesc50": float(np.mean(vk < 50.0)),
            "P_retained_vesc200": float(np.mean(vk < 200.0)),
        }

    # (vii) Uncooled Model B spin-prior sensitivity & CMB-safer non-runaway accretion check
    spin_prior_sens = {}
    p_beta_default = engine.p_beta.copy()
    for plbl, al_p, be_p in [("Beta_2_3_mean0p40", 2.0, 3.0),
                             ("Beta_3p5_2_mean0p64", 3.5, 2.0),
                             ("Beta_6_1p5_mean0p80", 6.0, 1.5)]:
        bq_p = beta_dist.ppf((np.arange(400) + 0.5) / 400, al_p, be_p)
        klp, khp, wlp, whp = deposit_linear_1d(bq_p, engine.a_grid)
        pb_p = np.zeros(engine.n_a)
        np.add.at(pb_p, klp, wlp / 400.0); np.add.at(pb_p, khp, whp / 400.0)
        engine.p_beta = pb_p
        spin_prior_sens[plbl] = {}
        for aname in ["none", "moderate"]:
            spin_prior_sens[plbl][aname] = {}
            for dname, dcfg in detectors.items():
                sl = dcfg["sigma_lnm"]
                pA0_p = engine.build_obs_2d(evolved_A[aname][0.0], dname, sl)
                pA5_p = engine.build_obs_2d(evolved_A[aname][0.5], dname, sl)
                PB0p, _ = engine.evolve_population(engine.build_birth_grid("B", f_cool=0.0, same_mass_as_A=True), aname, 0.0)
                PB5p, _ = engine.evolve_population(engine.build_birth_grid("B", f_cool=0.5, same_mass_as_A=True), aname, 0.5)
                pB0_p = engine.build_obs_2d(PB0p, dname, sl)
                pB5_p = engine.build_obs_2d(PB5p, dname, sl)
                spin_prior_sens[plbl][aname][dname] = {
                    "matched_spin_00_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA0_p, W_LNM @ pB0_p)[2],
                    "matched_spin_0p5_0p5_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA5_p, W_LNM @ pB5_p)[2],
                }
    engine.p_beta = p_beta_default

    # Summary of symmetric 2g merger degradation relative to the no-merger (f_core = 0) baseline
    sym_2g_vs_nomerger = {}
    for dname in detectors:
        sym_2g_vs_nomerger[dname] = {}
        for aname in acc_regimes:
            sym_2g_vs_nomerger[dname][aname] = {}
            for fcl in [0.0, 0.5, 0.75, 0.9]:
                fk = f"{fcl:.2f}"
                n0_fl = dist_results[dname]["spin_only"][aname]["0.00"][fk]["N90_CLT"]
                n5_fl = dist_results[dname]["spin_only"][aname]["0.50"][fk]["N90_CLT"]
                n0_sm = spin_matched_results[dname][aname]["0.00"][fk]["N90_CLT"]
                n5_sm = spin_matched_results[dname][aname]["0.50"][fk]["N90_CLT"]
                sym_2g_vs_nomerger[dname][aname][fk] = {
                    "full_fc0_N90": n0_fl,
                    "full_fc0p5_N90": n5_fl,
                    "full_ratio_fc0p5_over_fc0": n5_fl / n0_fl,
                    "matched_fc0_N90": n0_sm,
                    "matched_fc0p5_N90": n5_sm,
                    "matched_ratio_fc0p5_over_fc0": n5_sm / n0_sm,
                }

    # Comprehensive accretion rate-law sensitivity sweep: prefactor lambda, redshift slope alpha_z,
    # Eddington cap mdot_cap, and sub-linear mass exponent gamma_m
    rate_law_configs = [
        ("z10_lam0p0",      10.0, 0.0,  1.0, 10.0, 1.0, "none"),
        ("z10_lam0p3",      10.0, 0.3,  1.0, 10.0, 1.0, None),
        ("z10_lam0p5",      10.0, 0.5,  1.0, 10.0, 1.0, "zcut10_lam0p5"),
        ("z10_lam0p75",     10.0, 0.75, 1.0, 10.0, 1.0, None),
        ("z10_lam1p0",      10.0, 1.0,  1.0, 10.0, 1.0, "moderate"),
        ("z10_lam1p0_cap1", 10.0, 1.0,  1.0, 1.0,  1.0, None),
        ("z10_lam1p0_a0p5", 10.0, 1.0,  0.5, 10.0, 1.0, None),
        ("z10_lam1p0_a1p5", 10.0, 1.0,  1.5, 10.0, 1.0, None),
        ("z10_lam1p0_gm0p5",10.0, 1.0,  1.0, 10.0, 0.5, None),
        ("z7_lam0p0",        7.0, 0.0,  1.0, 10.0, 1.0, "none"),
        ("z7_lam0p3",        7.0, 0.3,  1.0, 10.0, 1.0, "zcut7_lam0p3"),
        ("z7_lam0p5",        7.0, 0.5,  1.0, 10.0, 1.0, None),
        ("z7_lam0p75",       7.0, 0.75, 1.0, 10.0, 1.0, None),
        ("z7_lam1p0",        7.0, 1.0,  1.0, 10.0, 1.0, "strong"),
        ("z7_lam1p0_cap1",   7.0, 1.0,  1.0, 1.0,  1.0, None),
        ("z7_lam1p0_gm0p5",  7.0, 1.0,  1.0, 10.0, 0.5, None),
    ]
    P0_B0_rl = engine.build_birth_grid("B", f_cool=0.0)
    P0_B9_rl = engine.build_birth_grid("B", f_cool=0.9)
    P0_B1_rl = engine.build_birth_grid("B", f_cool=1.0)
    P0_B0_sm_rl = engine.build_birth_grid("B", f_cool=0.0, same_mass_as_A=True)
    P0_B5_sm_rl = engine.build_birth_grid("B", f_cool=0.5, same_mass_as_A=True)
    P0_B9_sm_rl = engine.build_birth_grid("B", f_cool=0.9, same_mass_as_A=True)
    m_edges_arr = np.exp(engine.lnm_edges)

    rate_law_sens = {}
    for rlbl, zc_r, lam_r, az_r, cap_r, gm_r, reuse_key in rate_law_configs:
        ak = reuse_key if reuse_key is not None else f"rl_{rlbl}"
        if ak != "none":
            engine.prepare_accretion(ak, zc_r, lam_r, alpha_z=az_r, mdot_cap=cap_r, gamma_m=gm_r)
            _, ld_e_r = engine.acc_grid[ak]
            chi_e_r = spin_up_bardeen_exact(np.full_like(ld_e_r, 1e-3), ld_e_r)
            idx_on = np.where(ld_e_r > 1e-6)[0]
            m_on = float(m_edges_arr[idx_on[0]]) if len(idx_on) else float("inf")
            idx_05 = np.where(chi_e_r >= 0.5)[0]
            m_05 = float(m_edges_arr[idx_05[0]]) if len(idx_05) else float("inf")
        else:
            m_on, m_05 = float("inf"), float("inf")
        mf31, cf31, _, _ = evolve_pbh_accretion(
            31.6228, z_cut=zc_r, lambda_scale=lam_r, alpha_z=az_r, mdot_cap=cap_r, gamma_m=gm_r,
        )
        PA0_r, stA0_r = engine.evolve_population(P0_A, ak, 0.0)
        PA5_r, _ = engine.evolve_population(P0_A, ak, 0.5)
        PB0s_r, _ = engine.evolve_population(P0_B0_sm_rl, ak, 0.0)
        PB5s0_r, _ = engine.evolve_population(P0_B5_sm_rl, ak, 0.0)
        PB9s_r, _ = engine.evolve_population(P0_B9_sm_rl, ak, 0.0)
        PB5s5_r, _ = engine.evolve_population(P0_B5_sm_rl, ak, 0.5)
        PB0f_r, _ = engine.evolve_population(P0_B0_rl, ak, 0.0)
        PB9f_r, _ = engine.evolve_population(P0_B9_rl, ak, 0.0)
        PB1f_r, _ = engine.evolve_population(P0_B1_rl, ak, 0.0)
        entry_r = {
            "z_cut": zc_r,
            "lambda_scale": lam_r,
            "alpha_z": az_r,
            "mdot_cap": cap_r,
            "gamma_m": gm_r,
            "M_onset_Msun": m_on,
            "M_halfspin_Msun": m_05,
            "M_final_from_31p6": mf31,
            "chi_final_from_31p6": cf31,
            "f_exited_A": stA0_r["f_exited_total"],
        }
        for dname, dcfg in detectors.items():
            sl = dcfg["sigma_lnm"]
            chi_thr_r = 0.25 if dname == "LVK_O4" else 0.15
            pA0_r = engine.build_obs_2d(PA0_r, dname, sl)
            pA5_r = engine.build_obs_2d(PA5_r, dname, sl)
            pB0s_r = engine.build_obs_2d(PB0s_r, dname, sl)
            pB5s0_r = engine.build_obs_2d(PB5s0_r, dname, sl)
            pB9s_r = engine.build_obs_2d(PB9s_r, dname, sl)
            pB5s5_r = engine.build_obs_2d(PB5s5_r, dname, sl)
            pB0f_r = engine.build_obs_2d(PB0f_r, dname, sl)
            pB9f_r = engine.build_obs_2d(PB9f_r, dname, sl)
            pB1f_r = engine.build_obs_2d(PB1f_r, dname, sl)
            # Low-mass (m < 12 M_sun) spin-excess rate-law invariance check
            mask_lo_r = M_GRID < 12.0
            pmA0_lo = (pA0_r * W_2D)[mask_lo_r]; pmB0_lo = (pB0s_r * W_2D)[mask_lo_r]
            pmA5_lo = (pA5_r * W_2D)[mask_lo_r]
            fA0_lo = float(pmA0_lo.sum()); fB0_lo = float(pmB0_lo.sum()); fA5_lo = float(pmA5_lo.sum())
            hi_chi_mask = np.abs(CHI_GRID) > chi_thr_r
            entry_r[dname] = {
                "matched_spin_00_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA0_r, W_LNM @ pB0s_r)[2],
                "matched_spin_0_0p5_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA0_r, W_LNM @ pB5s0_r)[2],
                "matched_spin_0_0p9_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA0_r, W_LNM @ pB9s_r)[2],
                "matched_spin_0p5_0p5_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA5_r, W_LNM @ pB5s5_r)[2],
                "matched_joint_00_N90": mc_bayes_factor_stats(pA0_r, pB0s_r, [], n_rep=0)["N90_analytic_CLT"],
                "matched_joint_0_0p9_N90": mc_bayes_factor_stats(pA0_r, pB9s_r, [], n_rep=0)["N90_analytic_CLT"],
                "matched_joint_0p5_0p5_N90": mc_bayes_factor_stats(pA5_r, pB5s5_r, [], n_rep=0)["N90_analytic_CLT"],
                "full_spin_00_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA0_r, W_LNM @ pB0f_r)[2],
                "full_spin_0_0p9_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA0_r, W_LNM @ pB9f_r)[2],
                "full_spin_0_1p0_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA0_r, W_LNM @ pB1f_r)[2],
                "full_mass_0_N90": kl_and_n90_1d(LNM_GRID, pA0_r @ W_CHI, pB0f_r @ W_CHI)[2],
                "low_mass_P_hi_A_fc0": float(pmA0_lo[:, hi_chi_mask].sum() / fA0_lo) if fA0_lo > 0.0 else 0.0,
                "low_mass_P_hi_B_fc0": float(pmB0_lo[:, hi_chi_mask].sum() / fB0_lo) if fB0_lo > 0.0 else 0.0,
                "low_mass_f_lo_B_fc0": fB0_lo,
                "low_mass_P_hi_A_fc0p5": float(pmA5_lo[:, hi_chi_mask].sum() / fA5_lo) if fA5_lo > 0.0 else 0.0,
            }
        rate_law_sens[rlbl] = entry_r

    cmb_safe_sens = {
        "zcut10_lam0p5": {
            "M_final_from_31p6": rate_law_sens["z10_lam0p5"]["M_final_from_31p6"],
            "chi_final_from_31p6": rate_law_sens["z10_lam0p5"]["chi_final_from_31p6"],
            "f_exited_A": rate_law_sens["z10_lam0p5"]["f_exited_A"],
            "LVK_O4": {
                "matched_spin_00_N90": rate_law_sens["z10_lam0p5"]["LVK_O4"]["matched_spin_00_N90"],
                "matched_spin_0_0p9_N90": rate_law_sens["z10_lam0p5"]["LVK_O4"]["matched_spin_0_0p9_N90"],
            },
            "ET_CE": {
                "matched_spin_00_N90": rate_law_sens["z10_lam0p5"]["ET_CE"]["matched_spin_00_N90"],
                "matched_spin_0_0p9_N90": rate_law_sens["z10_lam0p5"]["ET_CE"]["matched_spin_0_0p9_N90"],
            },
        },
        "zcut7_lam0p3": {
            "M_final_from_31p6": rate_law_sens["z7_lam0p3"]["M_final_from_31p6"],
            "chi_final_from_31p6": rate_law_sens["z7_lam0p3"]["chi_final_from_31p6"],
            "f_exited_A": rate_law_sens["z7_lam0p3"]["f_exited_A"],
            "LVK_O4": {
                "matched_spin_00_N90": rate_law_sens["z7_lam0p3"]["LVK_O4"]["matched_spin_00_N90"],
                "matched_spin_0_0p9_N90": rate_law_sens["z7_lam0p3"]["LVK_O4"]["matched_spin_0_0p9_N90"],
            },
            "ET_CE": {
                "matched_spin_00_N90": rate_law_sens["z7_lam0p3"]["ET_CE"]["matched_spin_00_N90"],
                "matched_spin_0_0p9_N90": rate_law_sens["z7_lam0p3"]["ET_CE"]["matched_spin_0_0p9_N90"],
            },
        },
    }

    # Reverse-direction (Model B true vs Model A true) exact finite-N MC check on Review Round 2 headline points
    reverse_dir_mc_check = {}
    for lbl_r, ak_r, fc_r, fcl_r, sm_r in [
        ("none_0_0_full",          "none",          0.0, 0.0, False),
        ("none_0_0p5_full",        "none",          0.0, 0.5, False),
        ("none_0p5_0_full",        "none",          0.5, 0.0, False),
        ("none_0p5_0p5_full",      "none",          0.5, 0.5, False),
        ("none_0_0p9_matched",     "none",          0.0, 0.9, True),
        ("z10_lam0p5_0_0_matched", "zcut10_lam0p5", 0.0, 0.0, True),
        ("mod_0_0_matched",        "moderate",      0.0, 0.0, True),
        ("z7_lam0p3_0_0_matched",  "zcut7_lam0p3",  0.0, 0.0, True),
        ("strong_0_0_matched",     "strong",        0.0, 0.0, True),
    ]:
        PA_rv, _ = engine.evolve_population(P0_A, ak_r, fc_r)
        PB_rv, _ = engine.evolve_population(engine.build_birth_grid("B", f_cool=fcl_r, same_mass_as_A=sm_r), ak_r, fc_r)
        reverse_dir_mc_check[lbl_r] = {}
        for dname, dcfg in detectors.items():
            sl = dcfg["sigma_lnm"]
            cA_rv = W_LNM @ engine.build_obs_2d(PA_rv, dname, sl)
            cB_rv = W_LNM @ engine.build_obs_2d(PB_rv, dname, sl)
            _, _, nAB_clt = kl_and_n90_1d(CHI_GRID, cA_rv, cB_rv)
            nmax_rv = max(int(nAB_clt * 1.3) + 15, 25)
            nAB_mc, _ = _exact_mc_n90_1d(CHI_GRID, cA_rv, cB_rv, n_max=nmax_rv, n_rep=20000, seed=7)
            nBA_mc, _ = _exact_mc_n90_1d(CHI_GRID, cB_rv, cA_rv, n_max=max(nmax_rv, 260), n_rep=20000, seed=7)
            reverse_dir_mc_check[lbl_r][dname] = {
                "A_true_CLT": nAB_clt,
                "A_true_MC_N90": nAB_mc,
                "B_true_MC_N90": nBA_mc,
            }

    # Continuous 3x3 Fisher information matrix on (f_cool, f_core, lambda) at z_cut=10 (matched birth mass)
    fc_f, fcl_f, lam_f = 0.25, 0.50, 0.75
    dfc_f, dfcl_f, dlam_f = 0.02, 0.02, 0.02
    engine.prepare_accretion("fisher_lam_p", 10.0, lam_f + dlam_f)
    engine.prepare_accretion("fisher_lam_m", 10.0, lam_f - dlam_f)
    fisher_3x3 = {"fiducial": {"z_cut": 10.0, "f_cool": fcl_f, "f_core": fc_f, "lambda": lam_f}}
    for dname, dcfg in detectors.items():
        sl = dcfg["sigma_lnm"]
        def _fobs(fcl_v, fc_v, ak_v):
            PB_f, _ = engine.evolve_population(engine.build_birth_grid("B", f_cool=fcl_v, same_mass_as_A=True), ak_v, fc_v)
            return engine.build_obs_2d(PB_f, dname, sl)
        p0_f = _fobs(fcl_f, fc_f, "rl_z10_lam0p75")
        dp_fcl = (_fobs(fcl_f + dfcl_f, fc_f, "rl_z10_lam0p75") - _fobs(fcl_f - dfcl_f, fc_f, "rl_z10_lam0p75")) / (2.0 * dfcl_f)
        dp_fc = (_fobs(fcl_f, fc_f + dfc_f, "rl_z10_lam0p75") - _fobs(fcl_f, fc_f - dfc_f, "rl_z10_lam0p75")) / (2.0 * dfc_f)
        dp_lam = (_fobs(fcl_f, fc_f, "fisher_lam_p") - _fobs(fcl_f, fc_f, "fisher_lam_m")) / (2.0 * dlam_f)
        fisher_3x3[dname] = {}
        for mtag, parr, dps, w_arr in [
            ("spin_only_1D", W_LNM @ p0_f, [W_LNM @ dp_fcl, W_LNM @ dp_fc, W_LNM @ dp_lam], W_CHI),
            ("joint_2D", p0_f, [dp_fcl, dp_fc, dp_lam], W_2D),
        ]:
            Fm = np.array([[float(np.sum(w_arr * (dps[i] * dps[j]) / np.maximum(parr, 1e-300))) for j in range(3)] for i in range(3)])
            Cm = np.linalg.inv(Fm)
            sd100 = np.sqrt(np.diag(Cm) / 100.0)
            sd100_un = 1.0 / np.sqrt(np.diag(Fm) * 100.0)
            corr = Cm / np.outer(np.sqrt(np.diag(Cm)), np.sqrt(np.diag(Cm)))
            fisher_3x3[dname][mtag] = {
                "cond_F": float(np.linalg.cond(Fm)),
                "sigma_N100_marg": {"f_cool": float(sd100[0]), "f_core": float(sd100[1]), "lambda": float(sd100[2])},
                "sigma_N100_unmarg": {"f_cool": float(sd100_un[0]), "f_core": float(sd100_un[1]), "lambda": float(sd100_un[2])},
                "rho_fcool_fcore": float(corr[0, 1]),
                "rho_fcool_lambda": float(corr[0, 2]),
                "rho_fcore_lambda": float(corr[1, 2]),
            }

    # Type-I error calibration (at N90) and N=50 rate-law / 2g misspecification false-positive audit
    def _eval_fp_fn(p_true, p_hypA, p_hypB, N_ev, w_arr, n_rep=8000, seed=42):
        pt = np.maximum(p_true, 1e-300); pt /= float(np.sum(pt * w_arr))
        pa = np.maximum(p_hypA, 1e-300); pa /= float(np.sum(pa * w_arr))
        pb = np.maximum(p_hypB, 1e-300); pb /= float(np.sum(pb * w_arr))
        pm = (pt * w_arr).ravel(); pm /= float(pm.sum())
        llr_AB = np.log(pa / pb).ravel()
        rng_f = np.random.default_rng(seed)
        idx = rng_f.choice(len(pm), size=(n_rep, N_ev), replace=True, p=pm)
        s = llr_AB[idx].sum(axis=1)
        return float(np.mean(s > LN_10)), float(np.mean(s < -LN_10)), float(s.mean())

    type1_calib = {}
    for clbl, cak, cfc, cfcl, nlvk, net in [
        ("none_0_0", "none", 0.0, 0.0, 10, 2),
        ("none_0p5_0p5", "none", 0.5, 0.5, 244, 60),
        ("mod_0_0", "moderate", 0.0, 0.0, 18, 5),
        ("strong_0_0", "strong", 0.0, 0.0, 35, 10),
    ]:
        PA_c1, _ = engine.evolve_population(P0_A, cak, cfc)
        PB_c1, _ = engine.evolve_population(engine.build_birth_grid("B", f_cool=cfcl, same_mass_as_A=True), cak, cfc)
        type1_calib[clbl] = {}
        for dname, sl, nev in [("LVK_O4", 0.15, nlvk), ("ET_CE", 0.02, net)]:
            cA_c = W_LNM @ engine.build_obs_2d(PA_c1, dname, sl)
            cB_c = W_LNM @ engine.build_obs_2d(PB_c1, dname, sl)
            pA_ok, fp_B, _ = _eval_fp_fn(cA_c, cA_c, cB_c, nev, W_CHI, n_rep=20000)
            fp_A, pB_ok, _ = _eval_fp_fn(cB_c, cA_c, cB_c, nev, W_CHI, n_rep=20000)
            type1_calib[clbl][dname] = {"N_ev": nev, "power_A": pA_ok, "FP_declare_B_given_A": fp_B, "power_B": pB_ok, "FP_declare_A_given_B": fp_A}

    misspec_audit = {}
    for mlbl, tmod, tak, tfc, oak, ofc in [
        ("trueA_mod_obs_none", "A", "moderate", 0.0, "none", 0.0),
        ("trueA_z10l0p5_obs_mod", "A", "zcut10_lam0p5", 0.0, "moderate", 0.0),
        ("trueA_z7l0p3_obs_strong", "A", "zcut7_lam0p3", 0.0, "strong", 0.0),
        ("trueB_z10l0p5_obs_mod", "B", "zcut10_lam0p5", 0.0, "moderate", 0.0),
        ("trueB_z7l0p3_obs_strong", "B", "zcut7_lam0p3", 0.0, "strong", 0.0),
        ("trueA_fc0p25_obs_fc0", "A", "none", 0.25, "none", 0.0),
        ("trueA_fc0p50_obs_fc0", "A", "none", 0.50, "none", 0.0),
        ("trueB_fc0_obs_fc0p50", "B", "none", 0.0, "none", 0.50),
    ]:
        P0_mt = P0_A if tmod == "A" else engine.build_birth_grid("B", f_cool=0.0, same_mass_as_A=True)
        Pt_m, _ = engine.evolve_population(P0_mt, tak, tfc)
        PoA_m, _ = engine.evolve_population(P0_A, oak, ofc)
        PoB_m, _ = engine.evolve_population(engine.build_birth_grid("B", f_cool=0.0, same_mass_as_A=True), oak, ofc)
        misspec_audit[mlbl] = {}
        for dname, dcfg in detectors.items():
            sl = dcfg["sigma_lnm"]
            pt2 = engine.build_obs_2d(Pt_m, dname, sl)
            pa2 = engine.build_obs_2d(PoA_m, dname, sl)
            pb2 = engine.build_obs_2d(PoB_m, dname, sl)
            pA1, pB1, m1 = _eval_fp_fn(W_LNM @ pt2, W_LNM @ pa2, W_LNM @ pb2, 50, W_CHI, n_rep=8000)
            pA2, pB2, m2 = _eval_fp_fn(pt2, pa2, pb2, 50, W_2D, n_rep=8000)
            misspec_audit[mlbl][dname] = {
                "wrong_1D_rate": pB1 if tmod == "A" else pA1,
                "mean_lnBF_AB_1D": m1,
                "wrong_2D_rate": pB2 if tmod == "A" else pA2,
                "mean_lnBF_AB_2D": m2,
            }

    # (viii) Nuisance-marginalized & strictly conservative profile-GLRT model selection
    # Tests whether unknown horizon-reentry Model A (z_cut in [7,30], f_core_A in [0,0.5],
    # and optionally floating birth peak m_c_A in [8,22] M_sun) can mimic Model B under matched birth mass!
    z_nuis = [30.0, 15.0, 10.0, 7.0]
    fc_nuis = [0.0, 0.10, 0.25, 0.40, 0.50]
    mc_nuis = [8.0, 10.0, 12.0, 15.0, 18.0, 22.0]
    engine.prepare_accretion("z15", 15.0, 1.0)
    z_key_map = {30.0: "none", 15.0: "z15", 10.0: "moderate", 7.0: "strong"}

    fam_A_2d = {dn: {} for dn in detectors}
    fam_A_3d = {dn: {} for dn in detectors}
    for mc_v in mc_nuis:
        P0A_m = P0_A if mc_v == 15.0 else engine.build_birth_grid("A", m_c_A=mc_v)
        for zc_v in z_nuis:
            ak = z_key_map[zc_v]
            for fc_v in fc_nuis:
                PA_m, _ = engine.evolve_population(P0A_m, ak, fc_v)
                for dn, dcfg in detectors.items():
                    po_m = engine.build_obs_2d(PA_m, dn, dcfg["sigma_lnm"])
                    fam_A_3d[dn][(zc_v, fc_v, mc_v)] = po_m
                    if mc_v == 15.0:
                        fam_A_2d[dn][(zc_v, fc_v)] = po_m

    def _eval_glrt_and_marg(p_true, fam_alt, is_1d=False, n_max=500, n_rep=1500, seed=42):
        w = W_CHI if is_1d else W_2D
        pt = np.maximum(p_true, 1e-300); pt /= float(np.sum(pt * w))
        pm = (pt * w).ravel(); pm /= float(pm.sum())
        log_pt = np.log(pt).ravel()
        keys = list(fam_alt.keys())
        log_alts = []
        kls = []
        for k in keys:
            qa = np.maximum(fam_alt[k], 1e-300); qa /= float(np.sum(qa * w))
            lqa = np.log(qa).ravel()
            kls.append(float(np.sum(pm * (log_pt - lqa))))
            log_alts.append(lqa)
        best_i = int(np.argmin(kls))
        best_k = keys[best_i]
        best_kl = kls[best_i]
        log_alts = np.array(log_alts)

        def _bsearch(mode):
            rng_g = np.random.default_rng(seed)
            def _p(N_ev):
                idx = rng_g.choice(len(pm), size=(n_rep, N_ev), replace=True, p=pm)
                ll_t = log_pt[idx].sum(axis=1)
                ll_a = log_alts[:, idx].sum(axis=2)
                if mode == "glrt":
                    lnbf = ll_t - ll_a.max(axis=0)
                else:
                    mx = ll_a.max(axis=0)
                    lnbf = ll_t - (mx + np.log(np.mean(np.exp(ll_a - mx[None, :]), axis=0)))
                return float(np.mean(lnbf > LN_10))
            if _p(n_max) < 0.90:
                return None
            lo, hi = 1, n_max
            while lo < hi:
                mid = (lo + hi) // 2
                if _p(mid) >= 0.90:
                    hi = mid
                else:
                    lo = mid + 1
            return int(lo)

        return {
            "worst_A_param": str(best_k),
            "min_KL_nats": best_kl,
            "N90_profile_GLRT": _bsearch("glrt"),
            "N90_Bayes_marg": _bsearch("marg"),
        }

    nuisance_marg_sens = {}
    for tlbl, t_zc, t_fc, t_fcl in [
        ("B_none_fc0_fcl0", 30.0, 0.0, 0.0),
        ("B_mod_fc0_fcl0", 10.0, 0.0, 0.0),
        ("B_none_fc0_fcl0p5", 30.0, 0.0, 0.5),
        ("B_mod_fc0p25_fcl0", 10.0, 0.25, 0.0),
    ]:
        PB_nt, _ = engine.evolve_population(
            engine.build_birth_grid("B", f_cool=t_fcl, same_mass_as_A=True),
            z_key_map[t_zc], t_fc,
        )
        nuisance_marg_sens[tlbl] = {}
        for dn, dcfg in detectors.items():
            pB_2d = engine.build_obs_2d(PB_nt, dn, dcfg["sigma_lnm"])
            pB_1d = W_LNM @ pB_2d
            fam_1d = {k: W_LNM @ v for k, v in fam_A_2d[dn].items()}
            nuisance_marg_sens[tlbl][dn] = {
                "spin_only_2D_nuisance": _eval_glrt_and_marg(pB_1d, fam_1d, is_1d=True),
                "joint_2D_nuisance_zc_fc": _eval_glrt_and_marg(pB_2d, fam_A_2d[dn], is_1d=False),
                "joint_3D_nuisance_zc_fc_mc": _eval_glrt_and_marg(pB_2d, fam_A_3d[dn], is_1d=False),
            }

    # Expanded unknown-(z_cut, lambda, mdot_cap, f_core,A) nuisance check reusing precomputed rate-law grids
    exp_acc_keys = [
        "none", "z15", "zcut10_lam0p5", "rl_z10_lam0p75", "moderate", "rl_z10_lam1p0_cap1",
        "zcut7_lam0p3", "rl_z7_lam0p5", "rl_z7_lam0p75", "strong", "rl_z7_lam1p0_cap1",
    ]
    fam_A_exp = {dn: {} for dn in detectors}
    for ak in exp_acc_keys:
        for fc_v in fc_nuis:
            PA_e, _ = engine.evolve_population(P0_A, ak, fc_v)
            for dn, dcfg in detectors.items():
                fam_A_exp[dn][(ak, fc_v)] = engine.build_obs_2d(PA_e, dn, dcfg["sigma_lnm"])

    nuisance_marg_expanded_rate_law = {}
    for tlbl, t_ak, t_fc, t_fcl in [
        ("B_none_fc0_fcl0", "none", 0.0, 0.0),
        ("B_z10_lam0p5_fc0_fcl0", "zcut10_lam0p5", 0.0, 0.0),
        ("B_mod_fc0_fcl0", "moderate", 0.0, 0.0),
        ("B_none_fc0_fcl0p5", "none", 0.0, 0.5),
        ("B_mod_fc0p25_fcl0", "moderate", 0.25, 0.0),
    ]:
        PB_nt, _ = engine.evolve_population(
            engine.build_birth_grid("B", f_cool=t_fcl, same_mass_as_A=True), t_ak, t_fc,
        )
        nuisance_marg_expanded_rate_law[tlbl] = {}
        for dn, dcfg in detectors.items():
            pB_2d = engine.build_obs_2d(PB_nt, dn, dcfg["sigma_lnm"])
            pB_1d = W_LNM @ pB_2d
            fam_1d = {k: W_LNM @ v for k, v in fam_A_exp[dn].items()}
            nuisance_marg_expanded_rate_law[tlbl][dn] = {
                "spin_only_expanded_rate_law": _eval_glrt_and_marg(pB_1d, fam_1d, is_1d=True),
                "joint_expanded_rate_law": _eval_glrt_and_marg(pB_2d, fam_A_exp[dn], is_1d=False),
            }

    # (ix) Template-free (model-independent) mass-spin observables under matched birth mass:
    # Pearson correlation rho(ln m_obs, |chi_eff,obs|) and low-mass spin tail P(|chi| > chi_thr | m < 12 M_sun)
    def _obs_mass_spin_stats(p2d, m_cut=12.0, chi_thr=0.25):
        pm = p2d * W_2D; pm /= float(pm.sum())
        lnm_2d = LNM_GRID[:, None]
        achi_2d = np.abs(CHI_GRID[None, :])
        mu_m = float(np.sum(pm * lnm_2d))
        mu_c = float(np.sum(pm * achi_2d))
        cov = float(np.sum(pm * (lnm_2d - mu_m) * (achi_2d - mu_c)))
        sd_m = float(np.sqrt(np.sum(pm * (lnm_2d - mu_m) ** 2)))
        sd_c = float(np.sqrt(np.sum(pm * (achi_2d - mu_c) ** 2)))
        rho = cov / (sd_m * sd_c) if (sd_m > 0.0 and sd_c > 0.0) else 0.0
        mask_lo = M_GRID < m_cut
        pm_lo = pm[mask_lo]
        f_lo = float(pm_lo.sum())
        p_hi = float(pm_lo[:, np.abs(CHI_GRID) > chi_thr].sum() / f_lo) if f_lo > 0.0 else 0.0
        return rho, f_lo, p_hi

    template_free_obs = {}
    for dn, dcfg in detectors.items():
        sl = dcfg["sigma_lnm"]
        chi_thr = 0.25 if dn == "LVK_O4" else 0.15
        template_free_obs[dn] = {"m_cut_Msun": 12.0, "chi_thr": chi_thr}
        for aname in acc_regimes:
            template_free_obs[dn][aname] = {}
            for fc in [0.0, 0.25, 0.50]:
                pA_tf = engine.build_obs_2d(evolved_A[aname][fc], dn, sl)
                pB0_tf = engine.build_obs_2d(evolved_B_sm[aname][fc][0.0], dn, sl)
                pB5_tf = engine.build_obs_2d(evolved_B_sm[aname][fc][0.5], dn, sl)
                rA, fA, qA = _obs_mass_spin_stats(pA_tf, 12.0, chi_thr)
                rB0, fB0, qB0 = _obs_mass_spin_stats(pB0_tf, 12.0, chi_thr)
                rB5, fB5, qB5 = _obs_mass_spin_stats(pB5_tf, 12.0, chi_thr)
                n_lo_req = None
                for nl in range(1, 300):
                    k_crit = int(binom.ppf(0.99, nl, qA)) + 1
                    if 1.0 - float(binom.cdf(k_crit - 1, nl, qB0)) >= 0.90:
                        n_lo_req = nl
                        break
                n_tot_est = int(np.ceil(n_lo_req / fB0)) if (n_lo_req and fB0 > 0.0) else None
                template_free_obs[dn][aname][f"{fc:.2f}"] = {
                    "rho_A": rA, "rho_B_fcool0": rB0, "rho_B_fcool0p5": rB5,
                    "P_hi_lo_A": qA, "P_hi_lo_B_fcool0": qB0, "P_hi_lo_B_fcool0p5": qB5,
                    "f_lo_B": fB0,
                    "N_lo_binom_p01_pow90": n_lo_req,
                    "N_tot_est_binom": n_tot_est,
                }

    # Save recoil kick samples for Figure 3c
    recoil_plot_samples = {}
    rng_kp = np.random.default_rng(99)
    q_kp = rng_kp.uniform(0.5, 1.0, n_k)
    for klbl, a1m, a2m in [
        ("Model_A_spinless", np.full(n_k, 1e-3), np.full(n_k, 1e-3)),
        ("Model_B_uncooled_fcool0", beta_dist.rvs(3.5, 2.0, size=n_k, random_state=rng_kp),
         beta_dist.rvs(3.5, 2.0, size=n_k, random_state=rng_kp)),
        ("Model_B_fcool0p5",
         np.where(rng_kp.random(n_k) < 0.5, 1e-3, beta_dist.rvs(3.5, 2.0, size=n_k, random_state=rng_kp)),
         np.where(rng_kp.random(n_k) < 0.5, 1e-3, beta_dist.rvs(3.5, 2.0, size=n_k, random_state=rng_kp))),
    ]:
        u1k = rng_kp.normal(size=(n_k, 3)); u1k /= np.linalg.norm(u1k, axis=1, keepdims=True)
        u2k = rng_kp.normal(size=(n_k, 3)); u2k /= np.linalg.norm(u2k, axis=1, keepdims=True)
        recoil_plot_samples[klbl], _ = lz11_recoil_kick_kms(q_kp, a1m[:, None] * u1k, a2m[:, None] * u2k, rng_kp)
    # (vi) K2G orientation sampling convergence (n_iso=2000 vs 10000) & [0.5,200] obs-edge check
    eng_iso = PopulationEngine(n_a=51, n_iso=10000, n_beta_q=400)
    eng_iso.prepare_detector("ET_CE", 0.02, 0.02)
    eng_iso.acc_grid = engine.acc_grid
    PA_i10, _ = eng_iso.evolve_population(eng_iso.build_birth_grid("A"), "strong", 0.5)
    PB_i10, _ = eng_iso.evolve_population(eng_iso.build_birth_grid("B", f_cool=0.5), "strong", 0.5)
    pA_i10 = eng_iso.build_obs_2d(PA_i10, "ET_CE", 0.02)
    pB_i10 = eng_iso.build_obs_2d(PB_i10, "ET_CE", 0.02)
    lnm_ext = np.linspace(np.log(0.5), np.log(200.0), 601)
    pA_t = mass_pdf_A(LNM_GRID) * W_LNM; pA_t /= pA_t.sum()
    pB_t = mass_pdf_B_number(LNM_GRID) * W_LNM; pB_t /= pB_t.sum()
    obs_edge_sens = {}
    for dname, dcfg in detectors.items():
        sl = dcfg["sigma_lnm"]
        K_ext = np.exp(-0.5 * ((lnm_ext[:, None] - LNM_GRID[None, :]) / sl) ** 2) / (np.sqrt(2 * np.pi) * sl)
        obs_edge_sens[dname] = {
            "mass_only_trunc_1_100": dist_results[dname]["mass_only"]["none"]["0.00"]["N90_CLT"],
            "mass_only_ext_0p5_200": kl_and_n90_1d(lnm_ext, K_ext @ pA_t, K_ext @ pB_t)[2],
        }
    n_iso_conv = {
        "n_iso_2000_ET_strong_0p5_0p5_spin_N90": dist_results["ET_CE"]["spin_only"]["strong"]["0.50"]["0.50"]["N90_CLT"],
        "n_iso_10000_ET_strong_0p5_0p5_spin_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA_i10, W_LNM @ pB_i10)[2],
        "n_iso_2000_ET_strong_0p5_0p5_joint_N90": dist_results["ET_CE"]["joint"]["strong"]["0.50"]["0.50"]["N90_CLT"],
        "n_iso_10000_ET_strong_0p5_0p5_joint_N90": mc_bayes_factor_stats(pA_i10, pB_i10, [])["N90_analytic_CLT"],
    }

    # ------------------------------------------------------------------
    print("[5/6] Testing clustered merger-rate redshift evolution & grid convergence...")
    z_max_list = [1.0, 2.0, 5.0, 10.0, 20.0, 30.0]
    z_sup_list = [0.5, 1.0, 2.0, 5.0, 10.0]
    z_results = {}
    for zmax in z_max_list:
        zg = np.linspace(0.01, zmax, 600)
        p_pois = redshift_shape_pdf(zg, mode="poisson")
        z_results[f"zmax_{zmax:.0f}"] = {}
        for zsup in z_sup_list:
            p_cl = redshift_shape_pdf(zg, mode="clustered", z_sup=zsup)
            kl_cp, _, n90 = kl_and_n90_1d(zg, p_cl, p_pois)
            z_results[f"zmax_{zmax:.0f}"][f"zsup_{zsup:.1f}"] = {"KL_nats": kl_cp, "N90_CLT": n90}

    # Redshift robustness check (z_sup = 2.0): fixed-observing-time ratio T_obs^90(z_max)/T_obs^90(z_sup),
    # heteroscedastic redshift noise sigma_z = alpha*(1+z), and soft SNR horizon p_det = 1/(1+(z/z_h)^4)
    def _unnorm_dN_dz(zg_i, mode="poisson", z_sup=2.0):
        tz_i = t_of_z_yr(zg_i)
        ts_i = float(t_of_z_yr(z_sup)[0])
        if mode == "poisson":
            R_i = (tz_i / tz_i[0]) ** (-34.0 / 37.0)
        else:
            R_i = np.where(tz_i <= ts_i,
                           (ts_i / tz_i[0]) ** (-45.0 / 14.0) * (tz_i / ts_i) ** (-34.0 / 37.0),
                           (tz_i / tz_i[0]) ** (-45.0 / 14.0))
        return R_i * dVc_dz_shape(zg_i) / (1.0 + zg_i)

    z_rob_zsup2 = {}
    zg2_ref = np.linspace(0.01, 2.0, 600)
    w2_ref = np.full_like(zg2_ref, zg2_ref[1] - zg2_ref[0]); w2_ref[0] *= 0.5; w2_ref[-1] *= 0.5
    T_ref_z2 = z_results["zmax_2"]["zsup_2.0"]["N90_CLT"] / float(np.sum(_unnorm_dN_dz(zg2_ref, "clustered", 2.0) * w2_ref))
    for zmax in z_max_list:
        zg = np.linspace(0.01, zmax, 600)
        wz = np.full_like(zg, zg[1] - zg[0]); wz[0] *= 0.5; wz[-1] *= 0.5
        rate_int = float(np.sum(_unnorm_dN_dz(zg, "clustered", 2.0) * wz))
        entry = {
            "fixed_N_N90": z_results[f"zmax_{zmax:.0f}"]["zsup_2.0"]["N90_CLT"],
            "T_obs_ratio_vs_zmax2": (z_results[f"zmax_{zmax:.0f}"]["zsup_2.0"]["N90_CLT"] / rate_int) / T_ref_z2,
        }
        if zmax in (2.0, 5.0, 10.0):
            p_cl = redshift_shape_pdf(zg, "clustered", 2.0)
            p_po = redshift_shape_pdf(zg, "poisson", 2.0)
            for tag_n, alp in [("ET_sigz_0p05", 0.05), ("LVK_sigz_0p20", 0.20)]:
                sz = alp * (1.0 + zg)
                Kz = np.exp(-0.5 * ((zg[:, None] - zg[None, :]) / sz[None, :]) ** 2) / (np.sqrt(2.0 * np.pi) * sz[None, :])
                entry[f"N90_{tag_n}"] = kl_and_n90_1d(zg, Kz @ (p_cl * wz), Kz @ (p_po * wz))[2]
            zgs = np.linspace(0.01, min(2.0 * zmax, 30.0), 800)
            ws = np.full_like(zgs, zgs[1] - zgs[0]); ws[0] *= 0.5; ws[-1] *= 0.5
            pdet = 1.0 / (1.0 + (zgs / zmax) ** 4)
            rcs = _unnorm_dN_dz(zgs, "clustered", 2.0) * pdet
            rps = _unnorm_dN_dz(zgs, "poisson", 2.0) * pdet
            entry["N90_soft_horizon"] = kl_and_n90_1d(zgs, rcs / float(np.sum(rcs * ws)), rps / float(np.sum(rps * ws)))[2]
        z_rob_zsup2[f"zmax_{zmax:.0f}"] = entry
    # Grid convergence: (n_m, n_chi) for birth mass, spin, AND finite-volume strong-accretion ET/CE mass+spin
    grid_conv = {}
    for nx_m, nx_c in [(201, 121), (401, 241), (801, 481)]:
        lnm_g = np.linspace(np.log(M_LO), np.log(M_HI), nx_m)
        cg = np.linspace(-1.0, 1.0, nx_c)
        wm = np.full_like(lnm_g, lnm_g[1] - lnm_g[0]); wm[0] *= 0.5; wm[-1] *= 0.5
        Km_g = np.exp(-0.5 * ((lnm_g[:, None] - lnm_g[None, :]) / 0.02) ** 2) / (np.sqrt(2 * np.pi) * 0.02)
        pmA = Km_g @ (mass_pdf_A(lnm_g) * wm)
        pmB = Km_g @ (mass_pdf_B_number(lnm_g) * wm)
        pcA = trap_chi_eff_pdf_convolved(1e-3, 1e-3, cg, 0.02)
        pcB = trap_chi_eff_pdf_convolved(0.636, 0.636, cg, 0.02)
        # Also test finite-volume strong accretion (z_cut=7) mass-only KL at ET/CE (sigma=0.02)
        edges_g = np.empty(nx_m + 1)
        edges_g[0] = lnm_g[0]; edges_g[1:-1] = 0.5 * (lnm_g[:-1] + lnm_g[1:]); edges_g[-1] = lnm_g[-1]
        lnmf_e_g = np.interp(edges_g, engine.lnm_edges, engine.acc_grid["strong"][0])
        def _advect_1d_mass(p_birth):
            w_in = p_birth * wm; w_in /= float(w_in.sum())
            w_out = np.zeros(nx_m)
            l0_g, l1_g = float(edges_g[0]), float(edges_g[-1])
            for jj in range(nx_m):
                yl, yh = float(lnmf_e_g[jj]), float(lnmf_e_g[jj + 1])
                if yl >= l1_g or yh <= l0_g or yh <= yl:
                    continue
                al, ah = max(yl, l0_g), min(yh, l1_g)
                ks = max(int(np.searchsorted(edges_g, al, side="right")) - 1, 0)
                ke = min(int(np.searchsorted(edges_g, ah, side="left")), nx_m)
                for kk in range(ks, ke):
                    ov = min(ah, float(edges_g[kk + 1])) - max(al, float(edges_g[kk]))
                    if ov > 0.0:
                        w_out[kk] += w_in[jj] * (ov / (yh - yl))
            w_out /= float(w_out.sum())
            return Km_g @ w_out
        pmA_s = _advect_1d_mass(mass_pdf_A(lnm_g))
        pmB_s = _advect_1d_mass(mass_pdf_B_number(lnm_g))
        grid_conv[f"({nx_m},{nx_c})"] = {
            "KL_mass_ETCE_none": kl_and_n90_1d(lnm_g, pmA, pmB)[0],
            "KL_mass_ETCE_strong": kl_and_n90_1d(lnm_g, pmA_s, pmB_s)[0],
            "KL_spin_ETCE_000_vs_064": kl_and_n90_1d(cg, pcA, pcB)[0],
        }

    # Spin-magnitude grid convergence: n_a = 51 vs 101 on ET/CE none(0.5, 0.5) & LVK strong matched(0, 0.9)
    eng_101 = PopulationEngine(n_a=101, n_iso=2000, n_beta_q=400)
    eng_101.prepare_detector("ET_CE", 0.02, 0.02)
    eng_101.prepare_detector("LVK_O4", 0.15, 0.12)
    eng_101.acc_grid["strong"] = engine.acc_grid["strong"]
    PA_101_n, _ = eng_101.evolve_population(eng_101.build_birth_grid("A"), "none", 0.5)
    PB_101_n, _ = eng_101.evolve_population(eng_101.build_birth_grid("B", f_cool=0.5), "none", 0.5)
    pA_101_e = eng_101.build_obs_2d(PA_101_n, "ET_CE", 0.02)
    pB_101_e = eng_101.build_obs_2d(PB_101_n, "ET_CE", 0.02)
    PA_101_s, _ = eng_101.evolve_population(eng_101.build_birth_grid("A"), "strong", 0.0)
    PB_101_s, _ = eng_101.evolve_population(eng_101.build_birth_grid("B", f_cool=0.9, same_mass_as_A=True), "strong", 0.0)
    pA_101_sl = eng_101.build_obs_2d(PA_101_s, "LVK_O4", 0.15)
    pB_101_sl = eng_101.build_obs_2d(PB_101_s, "LVK_O4", 0.15)
    spin_grid_conv = {
        "n_a_51": {
            "ET_none_0p5_0p5_spin_N90": dist_results["ET_CE"]["spin_only"]["none"]["0.50"]["0.50"]["N90_CLT"],
            "ET_none_0p5_0p5_joint_N90": dist_results["ET_CE"]["joint"]["none"]["0.50"]["0.50"]["N90_CLT"],
            "LVK_strong_matched_0_0p9_spin_N90": spin_matched_results["LVK_O4"]["strong"]["0.00"]["0.90"]["N90_CLT"],
        },
        "n_a_101": {
            "ET_none_0p5_0p5_spin_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA_101_e, W_LNM @ pB_101_e)[2],
            "ET_none_0p5_0p5_joint_N90": mc_bayes_factor_stats(pA_101_e, pB_101_e, [])["N90_analytic_CLT"],
            "LVK_strong_matched_0_0p9_spin_N90": kl_and_n90_1d(CHI_GRID, W_LNM @ pA_101_sl, W_LNM @ pB_101_sl)[2],
        },
    }
    print("  Spin-grid conv (n_a=51 vs 101):",
          {k: {kk: round(vv, 3) for kk, vv in v.items()} for k, v in spin_grid_conv.items()})

    # ------------------------------------------------------------------
    print("[6/6] Generating updated publication figures & writing results_main.json...")
    # Figure 1: 2x3 ET/CE Spin-Only N_det^90 heatmaps
    # Top row: Full revised templates (distinct birth masses, accretion + 2g w/ BMR12 mass growth on both)
    # Bottom row: Matched-birth-mass control (isolating pure spin-origin signatures from mass-induced accretion)
    fig, axes = plt.subplots(2, 3, figsize=(13.6, 7.6), sharex=True, sharey=True)
    col_specs = [
        ("none", r"No Accretion ($z_{\rm cut}=30$)"),
        ("moderate", r"Moderate Accr. ($z_{\rm cut}=10, \lambda=1$)"),
        ("strong", r"Strong Accr. ($z_{\rm cut}=7, \lambda=1$)"),
    ]
    row_specs = [
        (dist_results["ET_CE"]["spin_only"], "Full Revised Templates\n(Model A $15.0\\,M_\\odot$ vs B $dn/d\\ln m$, $4.0\\,M_\\odot$)"),
        (spin_matched_results["ET_CE"], "Matched-Birth-Mass Control\n(Pure Spin Isolation)"),
    ]
    for r_idx, (src, row_lbl) in enumerate(row_specs):
        for c_idx, (aname, col_title) in enumerate(col_specs):
            ax = axes[r_idx, c_idx]
            mat = np.array([[src[aname][f"{fc:.2f}"][f"{fcl:.2f}"]["N90_CLT"]
                             for fcl in f_cools] for fc in f_cores])
            ax.imshow(np.log10(np.clip(mat, 1.0, 1e5)), origin="lower", aspect="auto",
                      cmap="viridis_r", vmin=0.3, vmax=4.2)
            ax.set_xticks(range(len(f_cools))); ax.set_xticklabels([f"{x:.2f}" for x in f_cools])
            ax.set_yticks(range(len(f_cores))); ax.set_yticklabels([f"{x:.2f}" for x in f_cores])
            if r_idx == 0:
                ax.set_title(col_title, fontsize=10.5)
            if r_idx == 1:
                ax.set_xlabel(r"Scalar cooling fraction $f_{\rm cool}$ (Model B)", fontsize=9.5)
            if c_idx == 0:
                ax.set_ylabel(row_lbl + "\n" + r"Symmetric 2g fraction $f_{\rm core}$", fontsize=9.0)
            for i in range(len(f_cores)):
                for j in range(len(f_cools)):
                    val = mat[i, j]
                    if not np.isfinite(val):
                        txt = r"$\infty$"
                        col_t = "white"
                    elif val >= 1e4:
                        txt = ">1e4"
                        col_t = "white"
                    else:
                        txt = f"{val:.0f}" if val >= 10 else f"{val:.1f}"
                        col_t = "white" if np.log10(min(val, 1e5)) > 2.3 else "black"
                    ax.text(j, i, txt, ha="center", va="center", fontsize=7.5, color=col_t)
    fig.suptitle(
        r"ET/CE Spin-Only $N_{\rm det}^{90}$ (BF $>10$, 90% prob.): Simplified Symmetric Accretion ($\lambda=1$) & 2g Mergers (BMR12 Mass Growth)",
        fontsize=11.0,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(os.path.join(HERE, "fig1_spin_distinguishability_map.png"), dpi=160)
    plt.close(fig)

    # Figure 2: 2x2 summary of (a) Birth & evolved mass distributions, (b) Accretion spin-up (simplified rate law),
    # (c) Asymmetric 2g degeneracy shift (fcA vs fcB), (d) Clustered vs Poisson redshift scaling
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.4))
    ax_m, ax_a, ax_asym, ax_z = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    # (a) Mass distributions dn/dln m (smooth finite-volume densities)
    ax_m.plot(M_GRID, pA0, color="navy", lw=2.0, label=r"Model A birth ($15.0\,M_\odot$)")
    ax_m.plot(M_GRID, pB0, color="crimson", lw=2.0, label=r"Model B birth $dn/d\ln m \propto f_B/m$")
    ax_m.plot(M_GRID, pB0_leg, color="crimson", lw=1.2, ls=":", alpha=0.65, label=r"Abundance $f_B(m)$ (no $1/m$)")
    PA_mod05_m = evolved_A["moderate"][0.50].sum(axis=1) / W_LNM
    PA_mod05_m /= float(np.sum(PA_mod05_m * W_LNM))
    PB_mod05_m = evolved_B["moderate"][0.50][0.0].sum(axis=1) / W_LNM
    PB_mod05_m /= float(np.sum(PB_mod05_m * W_LNM))
    ax_m.plot(M_GRID, PA_mod05_m, color="navy", lw=1.8, ls="--", label=r"Model A ($z_{\rm cut}=10, \lambda=1, f_{\rm core}=0.5$)")
    ax_m.plot(M_GRID, PB_mod05_m, color="crimson", lw=1.8, ls="--", label=r"Model B ($z_{\rm cut}=10, \lambda=1, f_{\rm core}=0.5$)")
    ax_m.set_xscale("log"); ax_m.set_xlim(1.0, 100.0); ax_m.set_ylim(0.0, 0.88)
    ax_m.set_xlabel(r"PBH mass $M\,[M_\odot]$")
    ax_m.set_ylabel(r"Normalized number PDF $p(\ln M)$")
    ax_m.set_title("(a) Number Mass Distributions & 2g/Accretion Growth")
    ax_m.grid(alpha=0.3); ax_m.legend(fontsize=7.1, loc="upper left", framealpha=0.9)

    # (b) Thin-disk accretion spin-up under simplified rate law (baseline lambda=1 & lower-rate checks)
    for zc, col in [(30, "gray"), (15, "teal"), (10, "navy"), (7, "crimson")]:
        c = acc_curves[f"zcut_{zc}"]
        lbl0 = rf"$z_{{\rm cut}}={zc}, \lambda=1$ ($\chi_0=10^{{-3}}$)"
        ax_a.plot(c["M_init"], c["chi_final_from_0"], color=col, lw=1.8, label=lbl0)
        if zc in (10, 7):
            ax_a.plot(c["M_init"], c["chi_final_from_0636"], color=col, lw=1.3, ls="--",
                      label=rf"$z_{{\rm cut}}={zc}, \lambda=1$ ($\chi_0=0.636$)")
    c10_lo = acc_curves["zcut_10_lam0p5"]
    c7_lo = acc_curves["zcut_7_lam0p3"]
    ax_a.plot(c10_lo["M_init"], c10_lo["chi_final_from_0"], color="navy", lw=1.5, ls=":",
              label=r"$z_{\rm cut}=10, \lambda=0.5$ ($\chi_0=10^{-3}$)")
    ax_a.plot(c7_lo["M_init"], c7_lo["chi_final_from_0"], color="crimson", lw=1.5, ls=":",
              label=r"$z_{\rm cut}=7, \lambda=0.3$ ($\chi_0=10^{-3}$)")
    ax_a.set_xscale("log")
    ax_a.set_xlabel(r"Initial PBH mass $M_i\,[M_\odot]$")
    ax_a.set_ylabel(r"Final spin $\chi_f$ (at $z_{\rm cut}$)")
    ax_a.set_title("(b) Thin-Disk Spin-Up (Simplified Rate Law)")
    ax_a.grid(alpha=0.3); ax_a.legend(fontsize=6.5, loc=(0.02, 0.06), framealpha=0.92)

    # (c) Asymmetric 2g core fractions (matched birth mass, no accretion, ET/CE)
    fcl_vals = [0.0, 0.25, 0.50, 0.75, 0.90, 1.00]
    asym_styles = [
        ("fcA_0.50_fcB_0.00", r"$f_{\rm core,A}=0.50, f_{\rm core,B}=0.00$", "crimson", "-o"),
        ("fcA_0.50_fcB_0.25", r"$f_{\rm core,A}=0.50, f_{\rm core,B}=0.25$", "darkorange", "-s"),
        ("fcA_0.50_fcB_0.50", r"$f_{\rm core,A}=0.50, f_{\rm core,B}=0.50$ (sym.)", "navy", "-^"),
        ("fcA_0.25_fcB_0.50", r"$f_{\rm core,A}=0.25, f_{\rm core,B}=0.50$", "teal", "-D"),
        ("fcA_0.00_fcB_0.50", r"$f_{\rm core,A}=0.00, f_{\rm core,B}=0.50$", "gray", "-v"),
    ]
    for key, lbl, col, fmt in asym_styles:
        ys = [min(asym_2g["none"][key]["ET_CE"][f"{x:.2f}"]["spin_only_N90"], 5e4) for x in fcl_vals]
        ax_asym.plot(fcl_vals, ys, fmt, color=col, lw=1.6, ms=4.5, label=lbl)
    ax_asym.set_yscale("log"); ax_asym.set_ylim(1.0, 6e4)
    ax_asym.set_xlabel(r"Scalar cooling fraction $f_{\rm cool}$ (Model B)")
    ax_asym.set_ylabel(r"ET/CE Spin-Only $N_{\rm det}^{90}$ (clipped at $5\times 10^4$)")
    ax_asym.set_title(r"(c) Asymmetric 2g Degeneracy: $1-f_{\rm core,A} \approx (1-f_{\rm core,B})f_{\rm cool}$")
    ax_asym.grid(alpha=0.3); ax_asym.legend(fontsize=7.3, loc="upper left")

    # (d) Clustered vs Poisson redshift scaling
    for zsup, col in [(0.5, "crimson"), (1.0, "darkorange"), (2.0, "navy"), (5.0, "teal"), (10.0, "gray")]:
        ys = [z_results[f"zmax_{zm:.0f}"][f"zsup_{zsup:.1f}"]["N90_CLT"] for zm in z_max_list]
        ax_z.plot(z_max_list, ys, marker="o", color=col, lw=1.7, label=rf"$z_{{\rm sup}}={zsup:.1f}$")
    ax_z.set_yscale("log")
    ax_z.set_xlabel(r"Detector redshift horizon $z_{\max}$")
    ax_z.set_ylabel(r"$N_{\rm det}^{90}$ (BF $>10$, 90% prob.)")
    ax_z.set_title(r"(d) Clustered ($t^{-45/14}$) vs Poisson ($t^{-34/37}$) Redshift Scaling")
    ax_z.grid(alpha=0.3); ax_z.legend(fontsize=7.8)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_accretion_and_redshift.png"), dpi=160)
    plt.close(fig)

    # Figure 3: 2x2 Extended Robustness, Rate-Law Sensitivity & Selection Summary
    # (a) LVK-O4 spin-only N90 vs f_cool (lambda=1: matched-mass monotonic degradation vs full-template mass-mediated offset)
    # (b) Strong sensitivity to accretion rate-law prefactor lambda (matched-mass LVK & ET at f_core=0)
    # (c) LVK-O4 mass-only sensitivity to lower cutoff M_lo, abundance-peak alignment, and V_det(m) selection
    # (d) GW recoil-kick CDF / survival curves (Lousto & Zlochower 2011) vs cluster escape velocity v_esc
    fig, axes3 = plt.subplots(2, 2, figsize=(12.4, 8.2))
    ax1, ax_lam, ax2, ax3 = axes3[0, 0], axes3[0, 1], axes3[1, 0], axes3[1, 1]

    # (a) LVK-O4 spin-only N90 vs f_cool at f_core = 0 (solid = matched-mass, dashed = full distinct-mass)
    fcl_sub = [0.0, 0.25, 0.50, 0.75, 0.90]
    for aname, col, lbl in [("none", "gray", r"No accr. ($z_{\rm cut}=30$)"),
                            ("moderate", "navy", r"Mod. accr. ($z_{\rm cut}=10, \lambda=1$)"),
                            ("strong", "crimson", r"Strong accr. ($z_{\rm cut}=7, \lambda=1$)")]:
        y_sm = [spin_matched_results["LVK_O4"][aname]["0.00"][f"{x:.2f}"]["N90_CLT"] for x in fcl_sub]
        y_fl = [dist_results["LVK_O4"]["spin_only"][aname]["0.00"][f"{x:.2f}"]["N90_CLT"] for x in fcl_sub]
        ax1.plot(fcl_sub, y_sm, "-o", color=col, lw=1.9, ms=4.5, label=lbl + " (matched $m$)")
        if aname != "none":
            ax1.plot(fcl_sub, y_fl, "--s", color=col, lw=1.4, ms=4.0, alpha=0.8, label=lbl + " (full $m$)")
    ax1.set_yscale("log"); ax1.set_ylim(5.0, 3e3)
    ax1.set_xlabel(r"Scalar cooling fraction $f_{\rm cool}$ ($f_{\rm core}=0$)")
    ax1.set_ylabel(r"LVK-O4 Spin-Only $N_{\rm det}^{90}$")
    ax1.set_title(r"(a) LVK-O4 Accretion ($\lambda=1$): Pure Spin vs Mass-Mediated")
    ax1.grid(alpha=0.3); ax1.legend(fontsize=6.9, loc="upper left")

    # (b) Strong dependence on simplified rate-law prefactor lambda (matched birth mass, f_core=0)
    lam_vals = [0.0, 0.3, 0.5, 0.75, 1.0]
    lam_keys_10 = ["z10_lam0p0", "z10_lam0p3", "z10_lam0p5", "z10_lam0p75", "z10_lam1p0"]
    lam_keys_7 = ["z7_lam0p0", "z7_lam0p3", "z7_lam0p5", "z7_lam0p75", "z7_lam1p0"]
    for zlbl, keys, col in [(r"$z_{\rm cut}=10$", lam_keys_10, "navy"),
                            (r"$z_{\rm cut}=7$", lam_keys_7, "crimson")]:
        y_lvk0 = [rate_law_sens[k]["LVK_O4"]["matched_spin_00_N90"] for k in keys]
        y_et0 = [rate_law_sens[k]["ET_CE"]["matched_spin_00_N90"] for k in keys]
        y_lvk9 = [rate_law_sens[k]["LVK_O4"]["matched_spin_0_0p9_N90"] for k in keys]
        ax_lam.plot(lam_vals, y_lvk0, "-o", color=col, lw=1.9, ms=4.5, label=zlbl + r" LVK $(0, 0)$")
        ax_lam.plot(lam_vals, y_et0, ":^", color=col, lw=1.5, ms=4.5, label=zlbl + r" ET $(0, 0)$")
        ax_lam.plot(lam_vals, y_lvk9, "--s", color=col, lw=1.5, ms=4.2, alpha=0.85, label=zlbl + r" LVK $(0, 0.9)$")
    ax_lam.set_yscale("log"); ax_lam.set_ylim(1.2, 2.5e3)
    ax_lam.set_xlabel(r"Simplified rate-law prefactor $\lambda$ ($\dot{m} = \min[10,\, 0.016\,\lambda\,(M/M_\odot)((1+z)/20)^{-1}]$)")
    ax_lam.set_ylabel(r"Matched-Mass Spin-Only $N_{\rm det}^{90}$ ($f_{\rm core}=0$)")
    ax_lam.set_title(r"(b) Strong Dependence on Simplified Accretion Prefactor $\lambda$")
    ax_lam.grid(alpha=0.3); ax_lam.legend(fontsize=6.9, loc="center left", ncol=2)

    # (c) LVK-O4 mass-only sensitivity bars across accretion regimes (baseline lambda=1)
    cats = [
        ("Default\n($M_{\\rm lo}=1$)", [mass_sens["default_modeA15_Mlo1"][a]["LVK_O4"] for a in ["none", "moderate", "strong"]]),
        ("Abund.\nmatched", [mass_sens["abundance_peak_matched_modeA10p47_Mlo1"][a]["LVK_O4"] for a in ["none", "moderate", "strong"]]),
        ("$M_{\\rm lo}=3$\n$M_\\odot$", [mass_sens["cutoff_Mlo3_modeA15"][a]["LVK_O4"] for a in ["none", "moderate", "strong"]]),
        ("$M_{\\rm lo}=5$\n$M_\\odot$", [mass_sens["cutoff_Mlo5_modeA15"][a]["LVK_O4"] for a in ["none", "moderate", "strong"]]),
        ("LVK $V_{\\rm det}$\n($m^{2.2}e^{-(m/70)^2}$)", [selection_sens["LVK_O4_like_m2p2_exp70"][a]["LVK_mass_only_N90"] for a in ["none", "moderate", "strong"]]),
    ]
    x_pos = np.arange(len(cats))
    bw = 0.25
    for idx_a, (albl, col) in enumerate([("None", "gray"), (r"Moderate ($\lambda=1$)", "navy"), (r"Strong ($\lambda=1$)", "crimson")]):
        vals = [c[1][idx_a] for c in cats]
        ax2.bar(x_pos + (idx_a - 1) * bw, vals, width=bw, color=col, alpha=0.85, label=albl)
    ax2.set_yscale("log"); ax2.set_ylim(2.0, 120.0)
    ax2.set_xticks(x_pos); ax2.set_xticklabels([c[0] for c in cats], fontsize=7.8)
    ax2.set_ylabel(r"LVK-O4 Mass-Only $N_{\rm det}^{90}$ ($f_{\rm core}=0$)")
    ax2.set_title("(c) Mass-Only Sensitivity to Cutoffs & Selection")
    ax2.grid(axis="y", alpha=0.3); ax2.legend(fontsize=7.3, loc="upper left")

    # (d) GW recoil-kick retention CDF P(v_kick < v_esc)
    v_grid = np.geomspace(10.0, 3000.0, 300)
    for klbl, lbl, col, ls in [
        ("Model_A_spinless", r"Model A (spinless 1g+1g)", "navy", "-"),
        ("Model_B_fcool0p5", r"Model B ($f_{\rm cool}=0.5$)", "darkorange", "--"),
        ("Model_B_uncooled_fcool0", r"Model B (uncooled $f_{\rm cool}=0$)", "crimson", "-."),
    ]:
        vs = np.sort(recoil_plot_samples[klbl])
        cdf_v = np.searchsorted(vs, v_grid, side="right") / float(len(vs))
        ax3.plot(v_grid, cdf_v, color=col, ls=ls, lw=2.0, label=lbl)
    ax3.axvline(50.0, color="gray", ls=":", lw=1.2, label=r"$v_{\rm esc}=50, 200\,\mathrm{km/s}$")
    ax3.axvline(200.0, color="gray", ls=":", lw=1.2)
    ax3.set_xscale("log"); ax3.set_xlim(10.0, 3000.0); ax3.set_ylim(0.0, 1.05)
    ax3.set_xlabel(r"Cluster escape speed $v_{\rm esc}\,[\mathrm{km/s}]$")
    ax3.set_ylabel(r"2g retention probability $P(v_{\rm kick} < v_{\rm esc})$")
    ax3.set_title("(d) GW Recoil Retention (LZ11 NR Fit, $q\\in[0.5,1]$)")
    ax3.grid(alpha=0.3); ax3.legend(fontsize=7.3, loc="lower right")

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_robustness_and_selection.png"), dpi=160)
    plt.close(fig)

    out = {
        "benchmarks": {
            "bardeen_1970_M_ratio_max_abs_err": bardeen_max_err,
            "bardeen_nonzero_chi0_max_abs_err": nonzero_chi0_max_err,
            "hbr16_q1_nonspinning_af": a_eq,
            "hbr16_ref": 0.68646,
            "bmr12_q1_erad_spinless": erad_0,
            "bmr12_q1_erad_aligned_extremal": erad_pos,
            "bmr12_q1_erad_antialigned_extremal": erad_neg,
            "exact_trap_conv_max_abs_err": trap_max_err,
            "accretion_25node_interp_err_eliminated": acc_ode_interp_err_25,
            "accretion_analytic_scaling_benchmark": acc_analytic_bench,
        },
        "mass_template_stats": mass_stats,
        "null_calibration_test": null_test,
        "matched_mass_fcool1_max_KL": matched_null_max_kl,
        "mc_convergence_N100_ETCE": mc_conv,
        "finite_N_mc_vs_clt_check": finite_n_mc_check,
        "reverse_direction_finite_N_mc_check": reverse_dir_mc_check,
        "mass_grid_convergence_KL": grid_conv,
        "spin_grid_convergence_n_a": spin_grid_conv,
        "k2g_n_iso_convergence": n_iso_conv,
        "obs_domain_edge_check": obs_edge_sens,
        "accretion_curves": acc_curves,
        "f_exited_100Msun": exited_stats,
        "distinguishability": dist_results,
        "spin_only_matched_birth_mass": spin_matched_results,
        "joint_matched_birth_mass": joint_matched_results,
        "binary_class_fractions_equal_mass": binary_class_fractions,
        "symmetric_2g_vs_nomerger_summary": sym_2g_vs_nomerger,
        "ablation_from_original": ablation,
        "ordering_sensitivity_2g_then_acc": ordering_sens,
        "asymmetric_2g_sensitivity": asym_2g,
        "mass_alignment_and_cutoff_sensitivity": mass_sens,
        "pairing_sensitivity_mc": pairing_sens,
        "retrograde_accretion_sensitivity": retro_sens,
        "selection_volume_sensitivity": selection_sens,
        "niemeyer_jedamzik_model_A_sensitivity": nj_sens,
        "capture_weighted_2g_sensitivity": cap2g_sens,
        "recoil_kick_retention_lz11": recoil_sens,
        "spin_prior_sensitivity": spin_prior_sens,
        "rate_law_sensitivity": rate_law_sens,
        "cmb_safe_accretion_sensitivity": cmb_safe_sens,
        "nuisance_marginalized_selection": nuisance_marg_sens,
        "nuisance_marg_expanded_rate_law": nuisance_marg_expanded_rate_law,
        "fisher_3x3_degeneracy_matrix": fisher_3x3,
        "type1_error_calibration": type1_calib,
        "misspecification_audit_N50": misspec_audit,
        "template_free_mass_spin_observables": template_free_obs,
        "redshift_evolution": z_results,
        "redshift_robustness_zsup2": z_rob_zsup2,
        "runtime_s": float(time.time() - t0),
    }
    with open(os.path.join(HERE, "results_main.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE in {time.time() - t0:.1f}s -> {os.path.join(HERE, 'results_main.json')}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Complementary experimental and astrophysical bounds on photon couplings M_gamma
of specified n != 1 inverse-power-law chameleon models:

    S = int d^4x sqrt(-g) [ (M_Pl^2/2) R - (1/2)(d phi)^2 - V(phi)
                            - (beta_m/M_Pl) rho_m phi - (1/4) F^2
                            - (1/(4 M_gamma)) phi F^2 + (1/M_e^4) d_mu phi d_nu phi T_e^{mu nu} ]

with M_gamma = M_Pl / beta_gamma and V(phi) = Lambda^4 + Lambda^{4+n} / phi^n.
For n = -4 (quartic chameleon), V(phi) = (lambda/4) phi^4 (with lambda = 4 giving V = phi^4 = Lambda^{4-4}/phi^{-4}).

Natural units: hbar = c = k_B = 1; base energy unit = eV.
"""

import json
import os
import numpy as np
from scipy import interpolate
from scipy.special import roots_legendre

# ---------------------------------------------------------------------------
# Physical constants (natural units, base = eV)
# ---------------------------------------------------------------------------
PI = np.pi
ALPHA = 1.0 / 137.035999084
M_E = 510998.950                  # electron mass [eV]
M_P = 938.27208816e6              # proton mass [eV]
M_U = 931.49410242e6              # atomic mass unit [eV]
M_PL = 2.43536e27                 # reduced Planck mass [eV]
M_PL_GEV = M_PL * 1e-9            # reduced Planck mass [GeV]

HBAR = 6.582119569e-16            # eV * s
C_CM = 2.99792458e10              # cm / s
HBARC_CM = HBAR * C_CM            # eV * cm = 1.9732698e-5 eV cm
EV_TO_J = 1.602176634e-19         # J / eV
EV_TO_ERG = 1.602176634e-12       # erg / eV
# Check: (1 g * c^2 / eV_to_J) * (hbar*c)^3 = (0.898755e14 / 1.602176634e-19) * (1.973269804e-5)^3
G_CM3_TO_EV4 = (C_CM**2 * 1e-7 / EV_TO_J) * (HBARC_CM**3)
# B_SI [T] -> energy density u = B^2/(2 mu0) [J/m^3] = (1/(2 mu0 * EV_TO_J)) * (HBARC_CM*1e-2)^3 [eV^4]; so B_HL^2 = 2 u.
MU0 = 4.0e-7 * PI
TESLA_TO_EV2 = np.sqrt((1.0 / (MU0 * EV_TO_J)) * (HBARC_CM * 1e-2)**3)

R_SUN_CM = 6.957e10
R_SUN_EV = R_SUN_CM / HBARC_CM
AU_CM = 1.495978707e13
L_SUN_W = 3.828e26
L_SUN_EV2 = L_SUN_W / (EV_TO_J / HBAR)  # eV^2
A0_EV = 1.0 / (ALPHA * M_E)       # Bohr radius [eV^-1]
R_PROTON_FM = 0.8414
R_PROTON_EV = R_PROTON_FM * 1e-13 / HBARC_CM

LAMBDA_DE = 2.4e-3                # 2.4 meV [eV]
LAMBDA_UEV = 1.0e-6               # 1 ueV [eV]

# Solar core (AGSS09 inner point, updated after loading)
# Earth/detector densities
RHO_ROCK = 2.7 * G_CM3_TO_EV4     # Gran Sasso rock overburden ~2.7 g/cm^3
RHO_XE = 2.94 * G_CM3_TO_EV4      # liquid xenon ~2.94 g/cm^3
RHO_PB = 11.34 * G_CM3_TO_EV4     # lead shield ~11.34 g/cm^3
RHO_H_VAC = 1.0e-18 * G_CM3_TO_EV4  # ~10^-11 mbar residual gas (Parthey 2011)
R_H_VAC = 1.0e-3 / (HBARC_CM * 1e-2)  # 1 mm in eV^-1 (as in Elder & Sakstein 2024)
RHO_MW = 1.0e-24 * G_CM3_TO_EV4   # Milky Way ISM

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")


def load_data():
    with np.load(os.path.join(DATA_DIR, "agss09.npz")) as ag:
        solar = {k: ag[k] for k in ag.files}
    # Use only the measured bin centers as a recoil-scale check, without a fit.
    bins = np.loadtxt(os.path.join(DATA_DIR, "data_bin30_wo_bkg.txt"))[:, 0]
    xenon = {"E_bin": bins}
    lab = {
        "AI_n": np.loadtxt(os.path.join(DATA_DIR, "AI_n.csv"), delimiter=","),
        "LFS_n": np.loadtxt(os.path.join(DATA_DIR, "LFS_n.csv"), delimiter=","),
        "TP_n": np.loadtxt(os.path.join(DATA_DIR, "TP_n.csv"), delimiter=","),
    }
    return solar, xenon, lab


# ---------------------------------------------------------------------------
# Chameleon potential, VEV, and effective mass for general viable n
# ---------------------------------------------------------------------------
def chameleon_phi_m2(rho, beta_m, Lam, n, lam_neg4=4.0):
    """
    Returns (phi_min [eV], m_eff^2 [eV^2]) computed in log-space (no overflow/underflow for large n)
    for V(phi) = Lambda^4 + Lambda^{4+n}/phi^n (n > 0)
    or V(phi) = (lam_neg4/4) phi^4 (n = -4; lam_neg4=4 gives V = phi^4)
    or V(phi) = Lambda^{4-p} phi^p for even negative integers n = -p <= -4.
    rho in eV^4, Lam in eV.
    """
    rho = np.asarray(rho, dtype=float)
    is_scalar = (rho.ndim == 0)
    if n > 0:
        log_num = np.log(n) + np.log(M_PL) + (4.0 + n) * np.log(Lam)
        log_den = np.log(beta_m) + np.log(rho)
        log_phi = (log_num - log_den) / (1.0 + n)
        log_m2 = np.log(1.0 + n) + log_den - np.log(M_PL) - log_phi
        # Clip safely to float64 exponent range
        phi = np.exp(np.clip(log_phi, -700.0, 700.0))
        m2 = np.exp(np.clip(log_m2, -700.0, 700.0))
        if is_scalar:
            return float(phi), float(m2)
        return phi, m2
    elif n == -4:
        log_phi = (np.log(beta_m) + np.log(rho) - np.log(lam_neg4) - np.log(M_PL)) / 3.0
        phi_abs = np.exp(np.clip(log_phi, -700.0, 700.0))
        m2 = 3.0 * lam_neg4 * (phi_abs**2)
        if is_scalar:
            return float(-phi_abs), float(m2)
        return -phi_abs, m2
    elif n < -2 and (abs(n) % 2 == 0) and float(n).is_integer():
        p = -n
        log_phi = (np.log(beta_m) + np.log(rho) - np.log(p) - np.log(M_PL) - (4.0 - p) * np.log(Lam)) / (p - 1.0)
        phi_abs = np.exp(np.clip(log_phi, -700.0, 700.0))
        log_m2 = np.log(p - 1.0) + np.log(beta_m) + np.log(rho) - np.log(M_PL) - log_phi
        m2 = np.exp(np.clip(log_m2, -700.0, 700.0))
        if is_scalar:
            return float(-phi_abs), float(m2)
        return -phi_abs, m2
    else:
        raise ValueError(f"Unsupported/non-chameleon power n={n}")


def chameleon_phi_vac(R_vac, Lam, n, xi=0.55, lam_neg4=4.0):
    """
    Vacuum-chamber field magnitude |phi_vac| satisfying m_eff(|phi_vac|) * R_vac = 1/xi,
    computed in log-space for arbitrary n.
    """
    if n > 0:
        log_phi = (np.log(n * (n + 1.0)) + (4.0 + n) * np.log(Lam) + 2.0 * np.log(xi * R_vac)) / (n + 2.0)
        return float(np.exp(np.clip(log_phi, -700.0, 700.0)))
    elif n == -4:
        return float(1.0 / (np.sqrt(3.0 * lam_neg4) * xi * R_vac))
    elif n < -2 and (abs(n) % 2 == 0) and float(n).is_integer():
        p = -n
        log_phi = -(np.log(p * (p - 1.0)) + (4.0 - p) * np.log(Lam) + 2.0 * np.log(xi * R_vac)) / (p - 2.0)
        return float(np.exp(np.clip(log_phi, -700.0, 700.0)))
    else:
        raise ValueError(f"Unsupported n={n}")


def build_solar_grid(solar, N_r=400, r_min_frac=0.0015, r_max_frac=0.985):
    """Interpolate AGSS09 onto a chosen radial grid (or use raw AGSS09 if N_r is None)."""
    rf_raw = solar["rFrac"]
    if N_r is None:
        mask = (rf_raw >= r_min_frac) & (rf_raw <= r_max_frac)
        return {k: solar[k][mask] for k in ["r", "rFrac", "T", "rho", "ne", "nH", "nHe3", "nHe4", "nbar", "nbar2", "wp", "kappa"]}
    rf = np.geomspace(r_min_frac, r_max_frac, N_r)
    out = {"rFrac": rf}
    for k in ["r", "T", "rho", "ne", "nH", "nHe3", "nHe4", "nbar", "nbar2", "wp", "kappa"]:
        fn = interpolate.interp1d(rf_raw, solar[k], kind="linear", bounds_error=False,
                                  fill_value=(solar[k][0], solar[k][-1]))
        out[k] = fn(rf)
    return out


# ---------------------------------------------------------------------------
# Bulk solar magnetic field (Couvidat et al. 2003 / O'Shea et al. 2024)
# ---------------------------------------------------------------------------
def b_solar_ev2(r_frac, profile="mid"):
    """
    Quadrupolar radial amplitude B(r) in eV^2.
    profile: 'low' = [200, 4, 3] T, 'mid' = [1600, 27, 3.5] T, 'high' = [3000, 50, 4] T, 'zero' = 0.
    """
    if profile == "zero":
        return np.zeros_like(r_frac, dtype=float)
    amps = {
        "low": (200.0, 4.0, 3.0),
        "mid": (1600.0, 27.0, 3.5),
        "high": (3000.0, 50.0, 4.0),
    }[profile]
    B0, B1, B2 = [a * TESLA_TO_EV2 for a in amps]
    r0 = 0.712
    lam = 1.0 + 10.0 * r0
    K0 = (1.0 + lam) * (1.0 + 1.0 / lam) ** lam
    B = np.zeros_like(r_frac, dtype=float)
    m0 = r_frac < r0
    x0 = r_frac[m0] / r0
    B[m0] = B0 * K0 * (x0**2) * ((1.0 - x0**2) ** lam)
    m1 = (r_frac > 0.712) & (r_frac < 0.752)
    B[m1] = B1 * (1.0 - ((r_frac[m1] - 0.732) / 0.02) ** 2)
    m2 = (r_frac > 0.925) & (r_frac < 0.995)
    B[m2] = B2 * (1.0 - ((r_frac[m2] - 0.96) / 0.035) ** 2)
    return B


def gaunt_lookup(z_table, T_arr, w):
    """Nearest-upper lookup matching Chluba et al. 2019 tables (Z1, Z2)."""
    T_norm = T_arr / M_E
    idx_T = np.clip(np.searchsorted(z_table[0, 1:], T_norm), 0, z_table.shape[1] - 2)
    w_grid = z_table[1:, 0]
    idx_w = np.clip(np.searchsorted(w_grid, w / T_arr), 0, z_table.shape[0] - 2)
    return z_table[idx_w + 1, idx_T + 1]


def primakoff_I_uv(u, v, x_gl, w_gl):
    """
    Numerical evaluation of:
        I(u, v) = int_{-1}^{1} (1 - x^2) / ((u - x)(u + v - x)) dx
    via Gauss-Legendre quadrature (avoids catastrophic cancellation for u -> 1 or v >> u).
    u, v: 1D arrays of shape (M,).
    """
    denom = (u[:, None] - x_gl[None, :]) * (u[:, None] + v[:, None] - x_gl[None, :])
    return np.sum(w_gl[None, :] * (1.0 - x_gl[None, :] ** 2) / denom, axis=1)


def solar_spectrum_per_bg2(grid, z1, z2, w_arr, m2_r,
                           b_profile="mid", mode="standard",
                           ang_factor=0.8):
    """
    Compute dN_dot / dw divided by beta_gamma^2 [dimensionless in natural units: eV / eV = 1]
    separately for Primakoff (P) and bulk magnetic field (B) channels.

    mode = 'standard':
        - 2 transverse photon polarizations: prefactor alpha / (4 pi M_Pl^2)
        - tabulated Debye screening kappa^2 = 4 pi alpha sum_all Z_i^2 n_i / T (from AGSS09 kappa.dat)
        - Gauss-Legendre I(u, v)
        - quadrupolar angular average <9 cos^2 theta sin^2 theta> * <sin^2(k,B)> = (6/5)*(2/3) = 4/5
    mode = 'comparison':
        - comparison settings, not a fit to any experimental data:
          alpha/(8 pi M_Pl^2), K2 = 8 pi alpha nbar / T, ang_factor = 2/3.
    """
    r = grid["r"]
    rf = grid["rFrac"]
    T = grid["T"]
    ne = grid["ne"]
    nH = grid["nH"]
    nHe3 = grid["nHe3"]
    nHe4 = grid["nHe4"]
    nbar = grid["nbar"]
    wp2 = grid["wp"] ** 2
    kappa2 = grid["kappa"] ** 2
    B_arr = b_solar_ev2(rf, profile=b_profile)
    x_gl, w_gl = np.polynomial.legendre.leggauss(64)

    if mode == "standard":
        pref_P = ALPHA / (4.0 * PI * M_PL**2)
        ang_B = ang_factor
    elif mode == "comparison":
        pref_P = ALPHA / (8.0 * PI * M_PL**2)
        ang_B = 2.0 / 3.0
    elif mode == "standard_gl128":
        pref_P = ALPHA / (4.0 * PI * M_PL**2)
        ang_B = ang_factor
        x_gl, w_gl = np.polynomial.legendre.leggauss(128)
    else:
        raise ValueError(mode)

    dN_P = np.zeros_like(w_arr, dtype=float)
    dN_B = np.zeros_like(w_arr, dtype=float)

    for iw, w in enumerate(w_arr):
        mask = (w * w > wp2) & (w * w > m2_r) & (T > 0.0)
        if not np.any(mask):
            continue
        rr = r[mask]
        Tr = T[mask]
        ner = ne[mask]
        nHr = nH[mask]
        nHe3r = nHe3[mask]
        nHe4r = nHe4[mask]
        nbarr = nbar[mask]
        mg2 = wp2[mask]
        ms2 = m2_r[mask]
        k2 = kappa2[mask] if mode != "comparison" else (8.0 * PI * ALPHA * nbarr / Tr)
        sumZ2n = (k2 * Tr / (4.0 * PI * ALPHA)) if mode != "comparison" else nbarr
        Br = B_arr[mask]

        xT = w / Tr
        bose = np.where(xT < 500.0, 1.0 / np.expm1(np.clip(xT, 1e-12, 500.0)), 0.0)

        kg = np.sqrt(w * w - mg2)
        kp = np.sqrt(w * w - ms2)
        u = kg / (2.0 * kp) + kp / (2.0 * kg)
        v = k2 / (2.0 * kg * kp)

        Ival = primakoff_I_uv(u, v, x_gl, w_gl)
        int_P = np.zeros_like(r)
        int_P[mask] = pref_P * (rr**2) * sumZ2n * bose * (w**2) * (kp / kg) * Ival
        dN_P[iw] = np.trapezoid(int_P, r)

        if b_profile != "zero" and np.any(Br > 0.0):
            g1 = gaunt_lookup(z1, Tr, w)
            g2 = gaunt_lookup(z2, Tr, w)
            p1 = 64.0 * PI**2 * ALPHA**3 / (3.0 * M_E**2 * w**3)
            p3 = np.sqrt(M_E * ner**2 / (2.0 * PI * Tr))
            p4 = -np.expm1(-np.clip(xT, 0.0, 500.0))
            ions = nHr * g1 + 4.0 * g2 * (nHe4r + nHe3r)
            Gam = p1 * p3 * p4 * ions + 8.0 * PI * ALPHA**2 * ner / (3.0 * M_E**2)
            num = w * ((w * w - ms2) ** 1.5) * Gam
            den = (mg2 - ms2) ** 2 + (w * Gam) ** 2
            int_B = np.zeros_like(r)
            int_B[mask] = (2.0 * ang_B / (PI * M_PL**2)) * (rr**2) * (Br**2) * (num / den) * bose
            dN_B[iw] = np.trapezoid(int_B, r)

    return dN_P, dN_B


def solar_luminosity_bound(dN_tot_per_bg2, w_arr, frac=0.03):
    """Returns upper bound on beta_gamma and lower bound on M_gamma [GeV] for L_phi <= frac * L_sun."""
    L_per_bg2 = np.trapezoid(w_arr * dN_tot_per_bg2, w_arr)  # eV^2
    if L_per_bg2 <= 0.0:
        return np.inf, 0.0, 0.0
    bg_max = np.sqrt(frac * L_SUN_EV2 / L_per_bg2)
    Mg_min_GeV = M_PL_GEV / bg_max
    return float(bg_max), float(Mg_min_GeV), float(L_per_bg2 / L_SUN_EV2)


# ---------------------------------------------------------------------------
# Inverse Primakoff scattering through the solar profile
# ---------------------------------------------------------------------------
def primakoff_mfp_and_tau(grid, beta_gamma, w_eV=3000.0, m_eV=0.0):
    """
    Optical depth for a relativistic scalar at fixed energy in a static medium.
    Reverse the production cross section, including both transverse photon
    states, to obtain d tau/dr = n_Z * alpha g^2/8 * w^2/(kg*kp) * I(u,v).
    This is the net conversion coefficient with thermal stimulated factors
    cancelled by their inverse. The scalars used for this check are light.
    """
    r = grid["r"]
    T = grid["T"]
    wp2 = grid["wp"] ** 2
    k2 = grid["kappa"] ** 2
    # Resolve the small forward-angle region in the fixed-energy test.
    x_gl, w_gl = roots_legendre(256)
    mask = (w_eV * w_eV > wp2) & (w_eV * w_eV > m_eV**2) & (T > 0.0)
    Gamma_back = np.zeros_like(r)
    if np.any(mask):
        kg = np.sqrt(w_eV**2 - wp2[mask])
        kp = np.sqrt(w_eV**2 - m_eV**2)
        u = kg / (2.0 * kp) + kp / (2.0 * kg)
        v = k2[mask] / (2.0 * kg * kp)
        Ival = primakoff_I_uv(u, v, x_gl, w_gl)
        sumZ2n = k2[mask] * T[mask] / (4.0 * PI * ALPHA)
        # Reverse reaction on static targets, summed over photon polarizations.
        # The escape estimates here use the relativistic light-scalar limit.
        Mg = M_PL / beta_gamma
        Gamma_back[mask] = sumZ2n * (ALPHA / (8.0 * Mg**2)) * (w_eV**2 / (kg*kp)) * Ival
    # As for the nucleon column, use a constant continuation to r=0.
    tau = np.trapezoid(Gamma_back, r) + Gamma_back[0]*r[0]
    return float(tau)


def recoil_check(bin_centers_keV, energy_keV=3.):
    """Massless projectile on a free electron at rest. No xenon recoil fit.

    Use k' = k / (1 + k(1-cos(theta))/m_e) and E_R = k-k'.
    For comparison to Vagnozzi et al. (2103.15834), see Eqs. C16,C24,C27.
    The incident energy needed to reach E_R is smallest for backscattering.
    """
    e = energy_keV
    m = M_E * 1.e-3
    bins = np.asarray(bin_centers_keV)
    emin = (bins + np.sqrt(bins**2 + 2*m*bins)) / 2.
    return {
        "scope": "free-electron kinematics only, no xenon exclusions or fitted rate",
        "incident_keV": e, "electron_mass_keV": m,
        "ER_max_keV": 2*e*e / (m + 2*e), "ER_max_leading_keV": 2*e*e/m,
        "bin_centers_keV": bins.tolist(),
        "incident_min_keV_for_each_center": emin.tolist(),
    }


# ---------------------------------------------------------------------------
# Horizontal Branch (HB) & Red Giant (RG) tip Primakoff cooling
# ---------------------------------------------------------------------------
def hb_primakoff_eps_per_bg2(rho_g_cm3=1.0e4, T_keV=8.6, m_eV=0.0, Y=1.0, N_w=300, use_degeneracy=False):
    """
    Specific energy-loss rate epsilon_P / beta_gamma^2 [erg g^-1 s^-1] for scalar Primakoff emission
    in a helium-burning HB star core (default: rho = 1e4 g/cm^3, T = 8.6 keV, Y = 1).
    Two transverse modes and static targets. The calibration is applied separately.
    """
    rho = rho_g_cm3 * G_CM3_TO_EV4
    T = T_keV * 1e3
    # Pure He4 (Y=1): mu_e = 2, n_e = rho / (2 m_u), n_He = rho / (4 m_u), sum_all Z^2 n_i = n_e + 4 n_He = 3 * n_e
    n_e = rho / (2.0 * M_U)
    n_He = rho / (4.0 * M_U)
    n_eff_sum = n_e + 4.0 * n_He  # non-degenerate
    if use_degeneracy:
        # Thomas-Fermi correction approximation for electrons (p_F = (3 pi^2 n_e)^(1/3))
        p_F = (3.0 * PI**2 * n_e) ** (1.0 / 3.0)
        E_F = np.sqrt(p_F**2 + M_E**2)
        k_TF2 = 4.0 * ALPHA * p_F * E_F / PI
        k_i2 = 4.0 * PI * ALPHA * 4.0 * n_He / T
        kappa2 = k_TF2 + k_i2
        # Electron Pauli blocking reduces electron target contribution by ~n_e_eff/n_e
        wp2 = 4.0 * PI * ALPHA * n_e / E_F
        sumZ2n = 4.0 * n_He + (k_TF2 * T / (4.0 * PI * ALPHA))
    else:
        kappa2 = 4.0 * PI * ALPHA * n_eff_sum / T
        wp2 = 4.0 * PI * ALPHA * n_e / M_E
        sumZ2n = n_eff_sum

    w_min = max(np.sqrt(wp2), m_eV) * 1.0001
    w_max = max(25.0 * T, w_min * 10.0)
    w_arr = np.geomspace(w_min, w_max, N_w)
    x_gl, w_gl = np.polynomial.legendre.leggauss(64)

    kg = np.sqrt(w_arr**2 - wp2)
    kp = np.sqrt(w_arr**2 - m_eV**2)
    u = kg / (2.0 * kp) + kp / (2.0 * kg)
    v = kappa2 / (2.0 * kg * kp)
    Ival = primakoff_I_uv(u, v, x_gl, w_gl)
    xT = w_arr / T
    bose = np.where(xT < 500.0, 1.0 / np.expm1(np.clip(xT, 1e-12, 500.0)), 0.0)
    # Volume emissivity Q = int dw * w * [alpha/(16 pi^2 M_Pl^2) * w^2 * kp/kg * I * sumZ2n * bose]
    # Check against solar dN/dw = 4 pi r^2 * dN/(dV dw) => dN/(dV dw) = (1/(4 pi)) * alpha/(4 pi M_Pl^2) * ... = alpha/(16 pi^2 M_Pl^2)
    q_w = (ALPHA / (16.0 * PI**2 * M_PL**2)) * sumZ2n * bose * (w_arr**3) * (kp / kg) * Ival
    Q_ev5 = float(np.trapezoid(q_w, w_arr))  # eV^5
    # Specific rate epsilon = Q / rho [eV] -> erg g^-1 s^-1
    # Convert [eV] to erg / (g * s): 1 eV / (hbar) [s^-1] * (c^2 in erg/g) = (1/HBAR) * (C_CM^2)
    eps_erg_g_s = (Q_ev5 / rho) * (C_CM**2 / HBAR)
    return eps_erg_g_s, float(np.sqrt(wp2)), float(np.sqrt(kappa2))


def hb_bound(beta_m, Lam, n, lam_neg4=4.0, eps_max=10.0, rho_g_cm3=1.0e4, T_keV=8.6,
             ayala_calib=True):
    """
    HB star cooling bound on beta_gamma and M_gamma [GeV].
    Note: classic Raffelt criterion is <epsilon_P> < 10 erg g^-1 s^-1.
    At rho=1e4 g/cm^3, T=8.6 keV (canonical HB core center, Raffelt 1996 Sec. 2.2),
    scale by the massless result to match the Ayala et al. (2014) coupling.
    This is a single-zone proxy, not a stellar-evolution calculation.
    """
    rho = rho_g_cm3 * G_CM3_TO_EV4
    _, m2 = chameleon_phi_m2(rho, beta_m, Lam, n, lam_neg4=lam_neg4)
    m_hb = float(np.sqrt(m2))
    eps_bg2, wp_hb, kap_hb = hb_primakoff_eps_per_bg2(rho_g_cm3=rho_g_cm3, T_keV=T_keV, m_eV=m_hb)
    if eps_bg2 <= 0.0 or m_hb > 10.0 * T_keV * 1e3:
        return np.inf, 0.0, m_hb, wp_hb
    # Standard Raffelt central criterion: epsilon_P <= 10 erg/g/s (and note Ayala et al. 2014 full stellar evolution
    # yields g_agamma < 6.6e-11 GeV^-1 for m << T, corresponding to eps_core(1e4, 8.6 keV) ~ 37 erg/g/s in our single zone)
    if ayala_calib:
        eps0, _, _ = hb_primakoff_eps_per_bg2(rho_g_cm3=1.0e4, T_keV=8.6, m_eV=0.0)
        g_ayala = 6.6e-11 / 1e9  # eV^-1
        bg_ayala = M_PL * g_ayala
        eps_eff_limit = eps0 * bg_ayala**2
    else:
        eps_eff_limit = eps_max
    bg_max = np.sqrt(eps_eff_limit / eps_bg2)
    return float(bg_max), float(M_PL_GEV / bg_max), m_hb, wp_hb


def hb_tau(beta_gamma, rho_g_cm3=1.0e4, T_keV=8.6, m_eV=0.0, R_hb_cm=3.0e9):
    """Optical depth of a chameleon of energy 3*T_HB through an HB helium core (R ~ 3e9 cm)."""
    rho = rho_g_cm3 * G_CM3_TO_EV4
    T = T_keV * 1e3
    w = 3.0 * T
    n_e = rho / (2.0 * M_U)
    n_He = rho / (4.0 * M_U)
    sumZ2n = n_e + 4.0 * n_He
    kappa2 = 4.0 * PI * ALPHA * sumZ2n / T
    wp2 = 4.0 * PI * ALPHA * n_e / M_E
    if w**2 <= wp2 or w**2 <= m_eV**2:
        return 0.0
    # Resolve the small forward-angle region in the fixed-energy test.
    x_gl, w_gl = roots_legendre(512)
    kg = np.sqrt(w**2 - wp2)
    kp = np.sqrt(w**2 - m_eV**2)
    u = np.array([kg / (2.0 * kp) + kp / (2.0 * kg)])
    v = np.array([kappa2 / (2.0 * kg * kp)])
    Ival = float(primakoff_I_uv(u, v, x_gl, w_gl)[0])
    Mg = M_PL / beta_gamma
    Gamma_back = sumZ2n * (ALPHA / (8.0 * Mg**2)) * (w**2 / (kg*kp)) * Ival
    return float(Gamma_back * (R_hb_cm / HBARC_CM))


# ---------------------------------------------------------------------------
# CAST 2018 GridPix recast (arXiv:1808.00066: B=9.0 T, L=9.26 m, 0.2-10 keV)
# ---------------------------------------------------------------------------
def magnetic_shell_per_bg2(grid, z1, z2, w_eV, Bt_T=10., ms2=0.):
    """Nominal thin shell at 0.70 R_sun with isotropic <B_perp^2>.

    Evaluate plasma parameters at the nearest radius, use width 0.01 R_sun,
    and return dN/dw normalized to beta_gamma^2 for a constant linear vertex.
    The light 10 T case is the reference for both CAST recasts.
    """
    it = int(np.argmin(abs(grid["rFrac"]-.70)))
    temp, ne, wp2 = grid["T"][it], grid["ne"][it], grid["wp"][it]**2
    nH, nHe = grid["nH"][it], grid["nHe3"][it]+grid["nHe4"][it]
    spec = np.zeros_like(w_eV, dtype=float)
    cut = (w_eV**2 > max(wp2,ms2)) & (w_eV/temp < 500.)
    w = w_eV[cut]
    if not w.size:
        return spec
    tr = np.full_like(w,temp)
    ions = nH*gaunt_lookup(z1,tr,w) + 4.*nHe*gaunt_lookup(z2,tr,w)
    ff = (64.*PI**2 * ALPHA**3 / (3.*M_E**2*w**3) *
          np.sqrt(M_E*ne**2 / (2.*PI*temp)) * (-np.expm1(-w/temp)) * ions)
    gamma = ff + 8.*PI*ALPHA**2*ne/(3.*M_E**2)
    geom = (.7*R_SUN_EV)**2 * (.01*R_SUN_EV) * (Bt_T*TESLA_TO_EV2)**2
    spec[cut] = (2.*(2./3.)/(PI*M_PL**2) * geom * (w*(w*w-ms2)**1.5*gamma /
                ((wp2-ms2)**2 + (w*gamma)**2)) / np.expm1(w/temp))
    return spec


def cast_calibration(grid, z1, z2, n_w=300):
    """Match the 10 T reference shell to CAST's bolometric luminosity.

    The local damping formula is a shape proxy only. Its absolute luminosity
    at beta_gamma=6.46e10 differs from the 0.10 L_sun reference of arXiv:
    1808.00066, p.5. Only the REFERENCE gets this normalization. Never
    apply it to the tested solar source or the 30 T symmetron comparison.
    """
    w = np.geomspace(10., 30000., n_w)
    spec = magnetic_shell_per_bg2(grid, z1, z2, w)
    beta0 = 6.46e10
    lfrac = np.trapezoid(w*spec, w)*beta0**2/L_SUN_EV2
    return dict(beta_ref=beta0, target_L_over_Lsun=.10, unscaled_L_over_Lsun=lfrac,
                reference_multiplier=.10/lfrac, N_w=n_w)


def cast_reference_spectrum(grid, z1, z2, w):
    """Bolometrically normalized spectral proxy for both CAST comparisons."""
    norm = cast_calibration(grid, z1, z2)["reference_multiplier"]
    return norm*magnetic_shell_per_bg2(grid, z1, z2, w)


def cast_recast_bound(grid, z1, z2, beta_m, Lam, n, lam_neg4=4.0,
                      L_cast_m=9.26, rho_cast_vac_g_cm3=1e-12,
                      bg_tach_pub=5.7e10, b_profile="mid", N_w=120):
    """
    Flat-response sensitivity proxy using CAST 2018 GridPix (beta_gamma < 5.7e10
    for tachocline-only flux, 0.2-10 keV, 1 < beta_m < 1e6, n=1, Lambda=2.4 meV).
    Anchors the detector integrated signal (flux * P_{phi->gamma}) over [0.2, 10] keV
    to the tachocline benchmark used by CAST (R_t=0.7 R_sun, dr=0.01 R_sun, B_t=10 T,
    from Brax, Lindner, Zioutas PRD 85, 043014 (2012)), scaling as beta_gamma^4.
    Also applies a core mass cut (m_core < T_core), lead mass cut (m_Pb < 5 keV),
    and magnet vacuum mass coherence factor sinc^2(qL/2) with q = m_vac^2/(2 w).
    """
    w_keV = np.linspace(0.2, 10.0, N_w)
    w_eV = w_keV * 1e3
    _, m2_r = chameleon_phi_m2(grid["rho"], beta_m, Lam, n, lam_neg4=lam_neg4)
    m_core = float(np.sqrt(m2_r[0]))
    _, m2_pb = chameleon_phi_m2(RHO_PB, beta_m, Lam, n, lam_neg4=lam_neg4)
    m_pb = float(np.sqrt(m2_pb))
    if m_core >= grid["T"][0] or m_pb >= 5000.0:
        return np.inf, 0.0, m_core, 0.0

    # Vacuum effective mass inside CAST bore (rho_vac ~ 10^-12 g/cm^3 or cavity-limited R_bore=2.15 cm)
    rho_vac = rho_cast_vac_g_cm3 * G_CM3_TO_EV4
    _, m2_vac = chameleon_phi_m2(rho_vac, beta_m, Lam, n, lam_neg4=lam_neg4)
    R_bore_ev = 2.15 / HBARC_CM
    # In cavity limit for n>0, m_vac = max(m_min(rho_vac), 1/(xi R_bore))
    if n > 0:
        m_vac = max(float(np.sqrt(m2_vac)), 1.0 / (0.55 * R_bore_ev))
    else:
        m_vac = float(np.sqrt(m2_vac))

    # Full-Sun spectrum (corrected Primakoff + full B)
    dN_P, dN_B = solar_spectrum_per_bg2(grid, z1, z2, w_eV, m2_r, b_profile=b_profile, mode="standard")
    dN_full = dN_P + dN_B

    # Coherence factor in CAST bore: P ~ (B L / (2 M_gamma))^2 * sinc^2(m_vac^2 L / (4 w))
    L_ev = L_cast_m * 100.0 / HBARC_CM
    x_coh = m_vac**2 * L_ev / (4.0 * w_eV)
    form_new = np.sinc(x_coh / PI)**2
    dN_tach_ref = cast_reference_spectrum(grid, z1, z2, w_eV)
    # Compare integrated rate [0.2, 10] keV (scaled against CAST published beta_gamma < 5.7e10)
    sig_new = float(np.trapezoid(dN_full * form_new, w_eV))
    sig_ref = float(np.trapezoid(dN_tach_ref, w_eV))
    if sig_new <= 0.0 or sig_ref <= 0.0:
        return np.inf, 0.0, m_core, 0.0
    bg_max = bg_tach_pub * (sig_ref / sig_new) ** 0.25
    return float(bg_max), float(M_PL_GEV / bg_max), m_core, float(sig_new / sig_ref)


# ---------------------------------------------------------------------------
# Hydrogen 1s-2s comparison, formal linearized scale only
# ---------------------------------------------------------------------------
def hydrogen_1s2s_bound(beta_m, Lam, n, lam_neg4=4.0, use_elder_coeff=False,
                        R_vac_ev=R_H_VAC, rho_vac=RHO_H_VAC):
    """
    Formal scales only. The inferred proton interior can violate matter dominance.
    The hydrogen 1s-2s fractional tolerance is
    |delta E_{1-2}| / E_{1-2} < 4.2e-15 (Parthey et al. 2011, PRL 107, 203001).

    Linearized analytical formula:
      phi(r > R_p) = phi_out - B/r - alpha/(16 pi M_gamma r^2)
      B = (1/(4 pi)) * (lambda_s * m_p / M - f(lambda_s) * alpha / (M_gamma R_p))
      delta H_m = -(m_e B / (M r)),   delta H_gamma = -(alpha B / (2 M_gamma r^2))
      <1s|1/r|1s> = 1/a0, <2s|1/r|2s> = 1/(4 a0) => E2 - E1 has +(3/4) m_e B / (M a0)
      <1s|1/r^2|1s> = 2/a0^2, <2s|1/r^2|2s> = 1/(4 a0^2) => E2 - E1 has +(7/8) alpha B / (M_gamma a0^2)
    Note: Elder & Sakstein (2305.15638) Table I had <2s|1/r^2|2s> = 4/a0^2 and omitted 1/2 in delta V,
    giving coefficient +2 instead of +7/8 (a factor 16/7 = 2.29).
    """
    M = M_PL / beta_m
    phi_min_vac, _ = chameleon_phi_m2(rho_vac, beta_m, Lam, n, lam_neg4=lam_neg4)
    phi_cav = chameleon_phi_vac(R_vac_ev, Lam, n, xi=0.55, lam_neg4=lam_neg4)
    if n > 0:
        phi_out = min(abs(phi_min_vac), abs(phi_cav))
        # Proton interior density rho_p = 3 m_p / (4 pi R_p^3)
        rho_p = 3.0 * M_P / (4.0 * PI * R_PROTON_EV**3)
        _, m2_in = chameleon_phi_m2(rho_p, beta_m, Lam, n, lam_neg4=lam_neg4)
        m_in = float(np.sqrt(m2_in))
    else:
        phi_out = abs(phi_min_vac)  # for n=-4, |phi| is smaller at lower density
        rho_p = 3.0 * M_P / (4.0 * PI * R_PROTON_EV**3)
        _, m2_in = chameleon_phi_m2(rho_p, beta_m, Lam, n, lam_neg4=lam_neg4)
        m_in = float(np.sqrt(m2_in))

    # Screening factor of the proton
    lam_s = min(4.0 * PI * phi_out * R_PROTON_EV * M / M_P, 1.0)
    f_lam = 0.25 if (lam_s < 1.0 and m_in * R_PROTON_EV > 1.0) else 0.6
    c_gam = 2.0 if use_elder_coeff else (7.0 / 8.0)

    E_12 = 0.75 * ALPHA / (2.0 * A0_EV)  # 10.2 eV
    dE_max = 4.2e-15 * E_12

    # | (3/4 m_e / (M a0) + c_gam alpha / (M_gamma a0^2)) * (1/(4 pi)) * (lam_s m_p / M - f_lam alpha / (M_gamma R_p)) | <= dE_max
    # Define x = 1 / M_gamma >= 0: quadratic | A2 x^2 + A1 x + A0 | <= dE_max
    A0 = (3.0 / 4.0) * (M_E / (M * A0_EV)) * (lam_s * M_P / (4.0 * PI * M))
    A1 = (c_gam * ALPHA / A0_EV**2) * (lam_s * M_P / (4.0 * PI * M)) - \
         (3.0 / 4.0) * (M_E / (M * A0_EV)) * (f_lam * ALPHA / (4.0 * PI * R_PROTON_EV))
    A2 = -(c_gam * ALPHA / A0_EV**2) * (f_lam * ALPHA / (4.0 * PI * R_PROTON_EV))

    # Conservative upper bound on x = 1/M_gamma above which |A2 x^2 + A1 x + A0| > dE_max for ALL larger x
    # (also check pure-EM term alone: |A2| x^2 <= dE_max)
    # Solve A2 x^2 + A1 x + A0 = -dE_max (since A2 < 0, as x -> inf, poly -> -inf)
    disc = A1**2 - 4.0 * A2 * (A0 + dE_max)
    x_root = (-A1 - np.sqrt(max(disc, 0.0))) / (2.0 * A2)  # positive root since A2 < 0
    x_pure_em = np.sqrt(dE_max / abs(A2))
    # Also check validity condition M_gamma / M >> E^2 / rho_p ~ 1e-4 (matter dominates proton core)
    Mg_min_eV = 1.0 / max(x_root, 1e-300)
    Mg_pure_em_GeV = (1.0 / x_pure_em) * 1e-9
    Mg_min_GeV = Mg_min_eV * 1e-9
    # Diagnostic: require a factor of 10 above the 1e-4 scale.
    valid_matter_dom = (Mg_min_eV / M) >= 1e-3
    # Pure matter-only shift in this approximation
    matter_excluded = (A0 > dE_max)
    # Cancellation locus where B = 0: x_cancel = lam_s m_p R_p / (f_lam alpha M)
    x_cancel = (lam_s * M_P * R_PROTON_EV) / (f_lam * ALPHA * M)
    return {
        "Mg_min_GeV": float(Mg_min_GeV),
        "Mg_pure_em_GeV": float(Mg_pure_em_GeV),
        "bg_max": float(M_PL_GEV / Mg_min_GeV),
        "lam_s": float(lam_s),
        "f_lam": float(f_lam),
        "phi_out_eV": float(phi_out),
        "m_in_R_p": float(m_in * R_PROTON_EV),
        "matter_excluded": bool(matter_excluded),
        "valid_matter_dom": bool(valid_matter_dom),
        "Mg_cancel_GeV": float(1e-9 / x_cancel) if x_cancel > 0 else np.inf,
    }


# ---------------------------------------------------------------------------
# Electron g - 2 (Brax et al. 2018, PRD 97, 084015, as in 2305.15638 Eq. 32)
# ---------------------------------------------------------------------------
def electron_gminus2_bound(beta_m, Lam, n, lam_neg4=4.0, c1=1.0, da_max=0.77e-12):
    """
    delta a_e = 3 (m_e / (4 pi M))^2 + 4 / (M_gamma M) * (m_e / (4 pi))^2 * (c1 + 3/2) < 0.77e-12
    Valid when m_eff(rho_trap) << m_e (using rho_vac ~ 1e-18 g/cm^3 -> always true for lab benchmarks).
    """
    M = M_PL / beta_m
    _, m2_vac = chameleon_phi_m2(RHO_H_VAC, beta_m, Lam, n, lam_neg4=lam_neg4)
    if np.sqrt(m2_vac) >= 0.1 * M_E:
        return np.inf, 0.0, False
    t_m = 3.0 * (M_E / (4.0 * PI * M)) ** 2
    rem = da_max - t_m
    if rem <= 0:
        return 0.0, np.inf, True  # excluded by pure matter coupling alone
    coeff = 4.0 * (M_E / (4.0 * PI)) ** 2 * (c1 + 1.5) / M
    Mg_min_eV = coeff / rem
    Mg_min_GeV = Mg_min_eV * 1e-9
    return float(M_PL_GEV / Mg_min_GeV), float(Mg_min_GeV), True


# ---------------------------------------------------------------------------
# Validity windows for GammeV-CHASE & Starlight polarization
# ---------------------------------------------------------------------------
def gammev_and_pol_windows(beta_m, Lam, n, lam_neg4=4.0):
    """
    GammeV-CHASE (Steffen et al. 2010, PRL 105, 261803; 2305.15638 Sec. VI.A):
      M_gamma > 2e-12 M_Pl = 4.87e6 GeV when:
        (i) m_eff(rho_vac=1e-12 g/cm^3) < omega_laser = 2.33 eV
        (ii) m_eff(rho_wall=8 g/cm^3) > omega_laser = 2.33 eV (chameleon bounces off chamber wall)
    Starlight polarization (Burrage 2008, PRD 77, 043009; 2305.15638 Sec. VI.E):
      M_gamma > 1.1e9 GeV when:
        m_eff(rho_MW = 1e-24 g/cm^3) < 1.3e-11 eV
      (caveat: depends on uncertain Milky Way B-field & density modeling).
    """
    _, m2_gvac = chameleon_phi_m2(1e-12 * G_CM3_TO_EV4, beta_m, Lam, n, lam_neg4=lam_neg4)
    _, m2_gwall = chameleon_phi_m2(8.0 * G_CM3_TO_EV4, beta_m, Lam, n, lam_neg4=lam_neg4)
    _, m2_mw = chameleon_phi_m2(RHO_MW, beta_m, Lam, n, lam_neg4=lam_neg4)
    gammev_active = (np.sqrt(m2_gvac) < 2.33) and (np.sqrt(m2_gwall) > 2.33)
    pol_active = np.sqrt(m2_mw) < 1.3e-11
    return {
        "gammev_active": bool(gammev_active),
        "gammev_Mg_min_GeV": float(2e-12 * M_PL_GEV) if gammev_active else 0.0,
        "gammev_m_vac_eV": float(np.sqrt(m2_gvac)),
        "gammev_m_wall_eV": float(np.sqrt(m2_gwall)),
        "pol_active": bool(pol_active),
        "pol_Mg_min_GeV": 1.1e9 if pol_active else 0.0,
        "pol_m_MW_eV": float(np.sqrt(m2_mw)),
    }


def finite(value):
    """Represent missing sensitivities by null, including in strict JSON."""
    return float(value) if np.isfinite(value) and value > 0. else None


def solar_point(grid, z1, z2, m2, w, profile="mid", mode="standard"):
    p, b = solar_spectrum_per_bg2(grid, z1, z2, w, m2, b_profile=profile, mode=mode)
    bg, mg, _ = solar_luminosity_bound(p+b, w)
    lp = np.trapezoid(w*p, w)
    lb = np.trapezoid(w*b, w)
    return dict(bg_sol=finite(bg), Mg_sol_GeV=finite(mg),
                Mg_primakoff_only_GeV=finite(solar_luminosity_bound(p, w)[1]),
                L_B_over_L_P=float(lb/lp) if lp > 0. else None)


def point(grid, z1, z2, w, n, bm, Lam, quartic=4.):
    """A missing estimate means a conservative mass cut or zero benchmark rate."""
    _, m2 = chameleon_phi_m2(grid["rho"], bm, Lam, n, lam_neg4=quartic)
    mc = np.sqrt(m2[0])
    hot = mc < grid["T"][0]
    out = dict(n=n, beta_m=bm, Lambda_eV=Lam if n > 0 else None,
               quartic_lambda=quartic if n == -4 else None, m_core_eV=mc,
               solar_core_cut_pass=bool(hot))
    if hot:
        out.update(solar_point(grid, z1, z2, m2, w))
        bgc, mgc, _, cast_ratio = cast_recast_bound(grid, z1, z2, bm, Lam, n, lam_neg4=quartic)
    else:
        out.update(bg_sol=None, Mg_sol_GeV=None, Mg_primakoff_only_GeV=None, L_B_over_L_P=None)
        bgc, mgc, cast_ratio = np.inf, 0., 0.
    bgh, mgh, mh, _ = hb_bound(bm, Lam, n, lam_neg4=quartic)
    gp = gammev_and_pol_windows(bm, Lam, n, lam_neg4=quartic)
    h = hydrogen_1s2s_bound(bm, Lam, n, lam_neg4=quartic)
    _, mg2, g2_ok = electron_gminus2_bound(bm, Lam, n, lam_neg4=quartic)
    out.update(m_hb_eV=mh, hb_mass_cut_pass=bool(mh <= 86000.),
               bg_hb=finite(bgh), Mg_hb_GeV=finite(mgh),
               bg_cast=finite(bgc), Mg_cast_GeV=finite(mgc), cast_ratio=finite(cast_ratio),
               hydrogen_formal=h, gminus2_proxy_GeV=finite(mg2) if g2_ok else None,
               gammev_pol_proxies=gp)
    return out


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    solar, xenon, lab = load_data()
    grid = build_solar_grid(solar)
    z1, z2 = solar["Z1"], solar["Z2"]
    w = np.geomspace(10., 30000., 300)
    recoil = recoil_check(xenon["E_bin"])
    print("Free electron recoil at 3 keV (keV)", recoil["ER_max_keV"])
    print("Incident energy to reach the first center (keV)", recoil["incident_min_keV_for_each_center"][0])
    # Photon normalization and stellar proxy checks.
    zero = np.zeros_like(grid["r"])
    p0, _ = solar_spectrum_per_bg2(grid, z1, z2, w, zero, b_profile="zero")
    pc, _ = solar_spectrum_per_bg2(grid, z1, z2, w, zero, b_profile="zero", mode="comparison")
    g = M_PL_GEV * 1e-10
    eps, wp, kappa = hb_primakoff_eps_per_bg2()
    eps_rg, _, _ = hb_primakoff_eps_per_bg2(rho_g_cm3=1e6, use_degeneracy=True)
    # Observed 95% upper limits, CAST 1808.00066 Table 3, original source model.
    published_cast = {2: 5.69e10, 4: 5.67e10, 6: 5.67e10}
    validation = {
        "CAST_table3_published": {str(i): {"beta_gamma_95": bg, "Mg_GeV": M_PL_GEV/bg}
                                  for i,bg in published_cast.items()},
        "cast_calibration": cast_calibration(grid, z1, z2),
        "axion_benchmark_g_1e-10": {
            "L_over_Lsun": np.trapezoid(w*p0, w)*g*g/L_SUN_EV2,
            "Phi_cm2_s": np.trapezoid(p0, w)*g*g/(4.*PI*AU_CM**2*HBAR),
            "primakoff_L_over_half_prefactor_double_screening": np.trapezoid(w*p0, w)/np.trapezoid(w*pc, w),
            "max_frac_kappa_difference": np.max(abs(solar["kappa"]/np.sqrt(4*PI*ALPHA*solar["nbar"]/solar["T"])-1)),
        },
        "hb_ayala_calib": {
            "Mg_central_10erg_GeV": M_PL_GEV * np.sqrt(eps/10.),
            "eps_at_ayala_6.6e-11": eps*(M_PL_GEV*6.6e-11)**2, "wp_hb_keV": wp/1e3,
            "kappa_hb_keV": kappa/1e3, "eps_rg_over_eps_hb": eps_rg/eps,
        },
        "hydrogen_formal_n1_bm1e3": {
            "coefficient_2": hydrogen_1s2s_bound(1.e3, LAMBDA_DE, 1., use_elder_coeff=True),
            "coefficient_7_8": hydrogen_1s2s_bound(1.e3, LAMBDA_DE, 1.),
        },
        "n4_input_curves": {k: np.interp(4., *lab[k].T) for k in ("AI_n", "TP_n")},
        "recoil_kinematics": recoil,
    }
    configs = [(100, 150, 64, 30), (200, 200, 64, 30), (400, 300, 64, 30),
               (800, 500, 64, 30), (None, 800, 64, 30), (None, 800, 128, 30),
               (None, 800, 128, 50)]
    conv = []
    for nr, nw, ngl, cut in configs:
        gr = build_solar_grid(solar, N_r=nr)
        _, m2 = chameleon_phi_m2(gr["rho"], 100., LAMBDA_DE, 2.)
        ww = np.geomspace(10., cut*1e3, nw)
        row = solar_point(gr, z1, z2, m2, ww, mode="standard_gl128" if ngl == 128 else "standard")
        row.update(N_r=len(gr["r"]), N_w=nw, N_GL=ngl, wmax_keV=cut)
        conv.append(row)
    # Fixed energy mesh isolates radial undersampling of a magnetic resonance.
    resonant = []
    for nr in (200, 400, 800, None):
        gr = build_solar_grid(solar, N_r=nr)
        _, m2r = chameleon_phi_m2(gr["rho"], 100., LAMBDA_UEV, 3.)
        trial = solar_point(gr,z1,z2,m2r,w)
        resonant.append(dict(N_r=len(gr["r"]), N_w=len(w),
                             sampled_total_GeV=trial["Mg_sol_GeV"],
                             primakoff_only_GeV=trial["Mg_primakoff_only_GeV"]))
    validation["n3_1ueV_resonance_diagnostic"] = resonant
    sens = {}
    _, mr = chameleon_phi_m2(grid["rho"], 100., LAMBDA_DE, 2.)
    for field in ("zero", "low", "mid", "high"):
        row = solar_point(grid, z1, z2, mr, w, profile=field)
        row.update(bg_1pct=row["bg_sol"]/np.sqrt(3.), bg_10pct=row["bg_sol"]*np.sqrt(10./3.))
        sens[field] = row

    benchmarks = {}
    curves = {}
    powers = [.5, 2./3., 1., 2., 3., 4., 6., 10., 50., 200.]
    for tag, Lam in (("2.4meV", LAMBDA_DE), ("1ueV", LAMBDA_UEV)):
        table, series = {}, {}
        for n in powers + ([-4.] if Lam == LAMBDA_DE else []):
            row = point(grid, z1, z2, w, n, 100., Lam)
            table[str(round(n, 4))] = row
            print(tag, "n", round(n, 4), "Solar, HB, CAST proxy (GeV)",
                  row["Mg_sol_GeV"], row["Mg_hb_GeV"], row["Mg_cast_GeV"])
        for n in [.5, 1., 2., 4.] + ([-4.] if Lam == LAMBDA_DE else []):
            rows = [point(grid, z1, z2, w, n, b, Lam) for b in np.geomspace(1., 1.e14, 29)]
            keys = ("beta_m", "m_core_eV", "m_hb_eV", "Mg_sol_GeV", "Mg_primakoff_only_GeV",
                    "Mg_hb_GeV", "Mg_cast_GeV", "gminus2_proxy_GeV")
            c = {k: [r[k] for r in rows] for k in keys}
            c["gammev_active"] = [r["gammev_pol_proxies"]["gammev_active"] for r in rows]
            c["pol_active"] = [r["gammev_pol_proxies"]["pol_active"] for r in rows]
            c["hydrogen_formal_GeV"] = [r["hydrogen_formal"]["Mg_min_GeV"] for r in rows]
            series[str(n)] = c
        benchmarks[tag], curves[tag] = table, series
    quartic = [point(grid, z1, z2, w, -4., 100., LAMBDA_DE, x)
               for x in (1.e-16, 1.e-8, 1.e-4, 1., 4.)]
    # Massless opacity scales. In this test tau is proportional to beta_gamma^2.
    bs = primakoff_mfp_and_tau(solar, 1.)**(-.5)
    bh = hb_tau(1.)**(-.5)
    irad = int(np.argmin(abs(grid["rFrac"] - .3)))
    br = 2.*grid["rho"][irad]/(3000.*TESLA_TO_EV2)**2
    out = {
        "scope": ("Transparent, transverse photon benchmarks. CAST values are sensitivity proxies only, normalized to the reference solar luminosity. "
                  "Resonance-sensitive samples (including n=3 at 1 micro-eV), hydrogen, g-2, afterglow and polarization proxies are diagnostics only. "
                  "Null is no estimate under the stated cuts. No detector exclusions."),
        "validation": validation, "convergence": conv, "solar_sensitivity_n2_bm100": sens,
        "benchmarks": benchmarks, "neg4_lambda_scan": quartic, "curves": curves,
        "ceilings": {"bg_tau_sun": bs, "Mg_tau_sun_GeV": M_PL_GEV/bs,
                     "bg_tau_hb": bh, "Mg_tau_hb_GeV": M_PL_GEV/bh,
                     "bg_backreact_bm1": br, "bg_backreact_bm100": br*100.},
        "meta": {"rho_core_eV4": grid["rho"][0], "T_core_eV": grid["T"][0],
                 "M_PL_GeV": M_PL_GEV, "G_CM3_TO_EV4": G_CM3_TO_EV4, "TESLA_TO_EV2": TESLA_TO_EV2},
    }
    path = os.path.join(OUT_DIR, "chameleon_results.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write("\n")
    print("Saved", os.path.basename(path))


if __name__ == "__main__":
    main()

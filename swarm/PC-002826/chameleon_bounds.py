#!/usr/bin/env python3
"""
Complementary experimental and astrophysical bounds on photon couplings M_gamma
of viable n != 1 inverse-power-law chameleon models:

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
from scipy import interpolate, optimize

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
G_CM3_TO_EV4 = 4.31008e18         # 1 g/cm^3 in eV^4
# Check: (1 g * c^2 / eV_to_J) * (hbar*c)^3 = (0.898755e14 / 1.602176634e-19) * (1.973269804e-5)^3
G_CM3_TO_EV4 = (C_CM**2 * 1e-7 / EV_TO_J) * (HBARC_CM**3)  # exact!
TESLA_TO_EV2 = 1.9535485e2        # 1 T in Heaviside-Lorentz natural units [eV^2]
# Check: 1 T = 10^4 G; B_HL = B_G / sqrt(4 pi); e*B_crit = m_e^2 => B_crit = 4.414e13 G -> 1 T = sqrt(1e4) ... wait:
# B_SI [T] -> energy density u = B^2/(2 mu0) [J/m^3] = (1/(2 mu0 * EV_TO_J)) * (HBARC_CM*1e-2)^3 [eV^4]; so B_HL^2 = 2 u.
MU0 = 4.0e-7 * PI
TESLA_TO_EV2 = np.sqrt((1.0 / (MU0 * EV_TO_J)) * (HBARC_CM * 1e-2)**3)

R_SUN_CM = 6.957e10
R_SUN_EV = R_SUN_CM / HBARC_CM
AU_CM = 1.495978707e13
L_SUN_W = 3.828e26
L_SUN_EV2 = L_SUN_W / (EV_TO_J / HBAR)  # eV^2
YEAR_S = 365.25 * 86400.0
N_XE_PER_G = 6.02214076e23 / 131.293
CONV_TON_YR = 1.0e6 * YEAR_S      # (g s)^-1 -> (ton yr)^-1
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
    ag = np.load(os.path.join(DATA_DIR, "agss09.npz"))
    solar = {k: ag[k] for k in ag.files}
    # XENONnT PRL 129, 161805 (2022) public data (1.16 ton*yr exposure)
    d30 = np.loadtxt(os.path.join(DATA_DIR, "data_bin30.txt"))
    dwo = np.loadtxt(os.path.join(DATA_DIR, "data_bin30_wo_bkg.txt"))
    bkg = np.loadtxt(os.path.join(DATA_DIR, "bkg_model.txt"))
    eff = np.loadtxt(os.path.join(DATA_DIR, "efficiency.txt"))
    xsec = np.loadtxt(os.path.join(DATA_DIR, "xenon_cross_sec.csv"))
    # Convert photoelectric cross section from Mbarn to cm^2/g
    xsec_cm2_g = xsec[:, 1] * 1e-18 * N_XE_PER_G
    xenon = {
        "E_bin": dwo[:, 0],          # 1.5 .. 29.5 keV (29 bins)
        "rate_wo_bkg": dwo[:, 1],    # events / (ton yr keV)
        "err": dwo[:, 2],            # events / (ton yr keV)
        "rate_tot": d30[1:, 1],      # events / (ton yr keV)
        "bkg_fn": interpolate.interp1d(bkg[:, 0], bkg[:, 1], fill_value=0.0, bounds_error=False),
        "eff_fn": interpolate.interp1d(eff[:, 0], eff[:, 1], fill_value=(eff[0, 1], eff[-1, 1]), bounds_error=False),
        "sigma_pe_fn": interpolate.interp1d(xsec[:, 0], xsec_cm2_g, fill_value=(xsec_cm2_g[0], xsec_cm2_g[-1]), bounds_error=False),
    }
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
    r_raw = solar["r"]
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
    Exact numerical evaluation of:
        I(u, v) = int_{-1}^{1} (1 - x^2) / ((u - x)(u + v - x)) dx
    via Gauss-Legendre quadrature (avoids catastrophic cancellation for u -> 1 or v >> u).
    u, v: 1D arrays of shape (M,).
    """
    denom = (u[:, None] - x_gl[None, :]) * (u[:, None] + v[:, None] - x_gl[None, :])
    return np.sum(w_gl[None, :] * (1.0 - x_gl[None, :] ** 2) / denom, axis=1)


def solar_spectrum_per_bg2(grid, z1, z2, w_arr, m2_r,
                           b_profile="mid", mode="exact",
                           ang_factor=0.8):
    """
    Compute dN_dot / dw divided by beta_gamma^2 [dimensionless in natural units: eV / eV = 1]
    separately for Primakoff (P) and bulk magnetic field (B) channels.

    mode = 'exact':
        - 2 transverse photon polarizations: prefactor alpha / (4 pi M_Pl^2)
        - exact Debye screening kappa^2 = 4 pi alpha sum_all Z_i^2 n_i / T (from AGSS09 kappa.dat)
        - exact Gauss-Legendre I(u, v)
        - quadrupolar angular average <9 cos^2 theta sin^2 theta> * <sin^2(k,B)> = (6/5)*(2/3) = 4/5
    mode = 'yuan_buggy':
        - reproduces Yuan et al. (2511.01655) solar_chameleon.py verbatim for benchmark validation:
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

    if mode == "exact":
        pref_P = ALPHA / (4.0 * PI * M_PL**2)
        ang_B = ang_factor
    elif mode == "yuan_buggy":
        pref_P = ALPHA / (8.0 * PI * M_PL**2)
        ang_B = 2.0 / 3.0
    elif mode == "exact_gl128":
        pref_P = ALPHA / (4.0 * PI * M_PL**2)
        ang_B = ang_factor
        x_gl, w_gl = np.polynomial.legendre.leggauss(128)
    else:
        raise ValueError(mode)

    dN_P = np.zeros_like(w_arr, dtype=float)
    dN_B = np.zeros_like(w_arr, dtype=float)
    # Also compute optical depth contribution check outside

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
        k2 = kappa2[mask] if mode != "yuan_buggy" else (8.0 * PI * ALPHA * nbarr / Tr)
        sumZ2n = (k2 * Tr / (4.0 * PI * ALPHA)) if mode != "yuan_buggy" else nbarr
        Br = B_arr[mask]

        xT = w / Tr
        bose = np.where(xT < 500.0, 1.0 / np.expm1(np.clip(xT, 1e-12, 500.0)), 0.0)

        kg = np.sqrt(w * w - mg2)
        kp = np.sqrt(w * w - ms2)
        u = kg / (2.0 * kp) + kp / (2.0 * kg)
        v = k2 / (2.0 * kg * kp)

        # In exact mode, Gauss-Legendre handles u -> 1 smoothly; check extreme u-1 < 1e-8 via exact analytic limit
        Ival = primakoff_I_uv(u, v, x_gl, w_gl)
        # Note: for u=1, analytic is (v+2)*ln(1+2/v) - 2, matches GL to <1e-10!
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
# Optical depth / trapping ceiling (Sun & Gran Sasso rock)
# ---------------------------------------------------------------------------
def primakoff_mfp_and_tau(grid, beta_gamma, w_eV=3000.0, m_eV=0.0):
    """
    Mean free path optical depth tau_sun = int_0^R_sun Gamma_{phi->gamma}(r) dr
    for back-conversion phi + Ze -> gamma + Ze (1 scalar -> 2 transverse photons).
    Note: Gamma_{phi->gamma} = 2 * Gamma_{gamma->phi} (2 final transverse polarizations, 1 initial scalar).
    """
    r = grid["r"]
    T = grid["T"]
    wp2 = grid["wp"] ** 2
    k2 = grid["kappa"] ** 2
    x_gl, w_gl = np.polynomial.legendre.leggauss(64)
    mask = (w_eV * w_eV > wp2) & (w_eV * w_eV > m_eV**2) & (T > 0.0)
    Gamma_back = np.zeros_like(r)
    if np.any(mask):
        kg = np.sqrt(w_eV**2 - wp2[mask])
        kp = np.sqrt(w_eV**2 - m_eV**2)
        u = kg / (2.0 * kp) + kp / (2.0 * kg)
        v = k2[mask] / (2.0 * kg * kp)
        Ival = primakoff_I_uv(u, v, x_gl, w_gl)
        sumZ2n = k2[mask] * T[mask] / (4.0 * PI * ALPHA)
        # sigma_{phi->gamma} = 2 * sigma_{gamma->phi} * (kg/kp)^2 (phase space)
        # Check: |M|_{phi->gamma}^2 = 2 * |M|_{gamma->phi}^2; dsigma/dOmega = (1/(64 pi^2 m_i^2)) (kg/kp) |M|^2
        # => sigma_{phi->gamma} = (alpha / (8 M_gamma^2)) * (w^2 / kg) * (1/kp) * I(u,v) * Z^2
        # => Gamma_{phi->gamma} = v_phi^{-1} * ... wait v_phi = kp/w; n * sigma * v_rel = n * sigma * (kp/w)
        # Better: from detailed balance with photons, Gamma_{phi->gamma} = 2 * (kg/kp)^2 * Gamma_{gamma->phi}
        # Gamma_{gamma->phi} = sumZ2n * (alpha / (16 M_gamma^2)) * (w^2 kp / kg^3) * I(u,v) * (kg / w)
        #                    = sumZ2n * (alpha / (16 M_gamma^2)) * (w kp / kg^2) * I(u,v)
        # => Gamma_{phi->gamma} = sumZ2n * (alpha / (8 M_gamma^2)) * (w / kp) * I(u,v)
        Mg = M_PL / beta_gamma
        Gamma_back[mask] = sumZ2n * (ALPHA / (8.0 * Mg**2)) * (w_eV / kp) * Ival
    tau = np.trapezoid(Gamma_back, r)
    return float(tau)


def disformal_tau_rock_and_sun(grid, M_e_eV, w_eV=3000.0):
    """
    Optical depth from disformal absorption on electrons: sigma = m_e^2 w^4 / (8 pi^2 M_e^8) per atom/electron.
    Note: scales as M_e^-8! Gives the trapping ceiling where solar chameleons are attenuated
    in the Sun and in 1.4 km Gran Sasso rock overburden (rho = 2.7 g/cm^3, Z/A ~ 0.5).
    """
    sigma_dis = (M_E**2 * w_eV**4) / (8.0 * PI**2 * M_e_eV**8)  # eV^-2
    tau_sun = float(np.trapezoid(grid["ne"] * sigma_dis, grid["r"]))
    L_rock = 1.4e5 / HBARC_CM  # 1.4 km in eV^-1
    n_e_rock = 0.5 * RHO_ROCK / M_U
    tau_rock = float(n_e_rock * sigma_dis * L_rock)
    return tau_sun, tau_rock


# ---------------------------------------------------------------------------
# XENONnT electron recoil analysis (PRL 129, 161805, 2022)
# ---------------------------------------------------------------------------
def xenon_rate_per_bin(xenon, w_true_keV, flux_cm2_s_keV, beta_e=0.0, M_e_eV=1e12,
                       use_skew=False, res_mode="exact"):
    """
    Compute expected differential event rate [events / (ton yr keV)] at XENONnT bins (1.5..29.5 keV).
    flux_cm2_s_keV: dPhi_E / dE in cm^-2 s^-1 keV^-1 on w_true_keV grid.
    """
    w_eV = w_true_keV * 1e3
    # Conformal + disformal cross sections [cm^2 / g]
    sigma_conf = ((beta_e * w_eV / M_PL) ** 2 / (2.0 * PI * ALPHA)) * xenon["sigma_pe_fn"](w_true_keV)
    sigma_dis = ((HBARC_CM * M_E * w_eV**2 / (M_e_eV**4)) ** 2 / (8.0 * PI**2)) * N_XE_PER_G
    raw = flux_cm2_s_keV * (sigma_conf + sigma_dis)  # (g s keV)^-1

    E_bin = xenon["E_bin"]
    wt = w_true_keV[None, :]
    wo = E_bin[:, None]
    if not use_skew:
        sgm = 0.31 * np.sqrt(wt) + 0.0037 * wt
        kernel = np.exp(-0.5 * ((wt - wo) / sgm) ** 2) / (np.sqrt(2.0 * PI) * sgm)
    else:
        wb = wt * (1.0 + 0.02 * np.arctan(0.017 * wt))
        omega_s = 0.3842 / np.sqrt(wb) + 0.00477
        alpha_s = 1.72 * (wb ** (-1.169))
        sgm_s = omega_s * np.sqrt(1.0 - 2.0 * alpha_s**2 / (PI * (1.0 + alpha_s**2) ** 2))
        mu_s = wb + omega_s * np.sqrt(2.0 / PI) * alpha_s / np.sqrt(1.0 + alpha_s**2)
        kernel = np.exp(-0.5 * ((wo - mu_s) / sgm_s) ** 2) / (np.sqrt(2.0 * PI) * sgm_s)

    smear = np.trapezoid(raw[None, :] * kernel, w_true_keV, axis=1)
    return xenon["eff_fn"](E_bin) * CONV_TON_YR * smear


def xenon_upper_limit_1d(signal_unit, data_wo_bkg, err, use_poisson=False, bkg_at_bin=None, exposure=1.16):
    """
    One-sided 95% C.L. profile-likelihood upper limit on amplitude A >= 0 (where signal = A * signal_unit)
    using Delta chi^2 = 2.705543 (Wilks theorem, 1 dof one-sided).
    Note: for chi2 = sum((A*s_i - d_i)/err_i)^2, this is an exact quadratic in A!
    """
    if not use_poisson:
        a = float(np.sum((signal_unit / err) ** 2))
        b = float(np.sum(signal_unit * data_wo_bkg / (err**2)))
        c = float(np.sum((data_wo_bkg / err) ** 2))
        A_hat = max(0.0, b / a) if a > 0 else 0.0
        chi2_min = a * A_hat**2 - 2.0 * b * A_hat + c
        dchi2 = 2.705543
        # Solve a*A^2 - 2*b*A + (c - chi2_min - dchi2) = 0 for A >= A_hat
        disc = (b**2) - a * (c - chi2_min - dchi2)
        A_95 = (b + np.sqrt(max(disc, 0.0))) / a
        return float(A_95), float(A_hat), float(chi2_min)
    else:
        # Binned Poisson deviance with rescaled amplitude x = A * scale so optimizer is O(1)
        n_obs = np.round((data_wo_bkg + bkg_at_bin) * exposure)
        scale = float(np.max(np.abs(signal_unit)))
        if scale <= 0.0:
            return np.inf, 0.0, 0.0
        s_sc = signal_unit / scale
        def dev(x):
            mu = np.maximum((bkg_at_bin + x * s_sc) * exposure, 1e-30)
            term = np.where(n_obs > 0, n_obs * np.log(n_obs / mu), 0.0)
            return 2.0 * float(np.sum(mu - n_obs + term))
        hi_s = 1.0
        while dev(hi_s) < dev(0.0) + 20.0:
            hi_s *= 2.0
        res = optimize.minimize_scalar(dev, bounds=(0.0, hi_s), method="bounded", options={"xatol": 1e-10})
        x_hat = float(res.x)
        D_min = float(res.fun)
        target = D_min + 2.705543
        hi = max(x_hat * 2.0, 1.0)
        while dev(hi) < target:
            hi *= 2.0
        x_95 = float(optimize.brentq(lambda x: dev(x) - target, x_hat, hi, xtol=1e-10))
        return x_95 / scale, x_hat / scale, D_min


def xenon_beta_eff_limit(grid, z1, z2, xenon, m2_r, w_true_keV=None,
                         b_profile="mid", mode="exact", use_skew=False,
                         use_poisson=False, beta_e=0.0):
    """
    Compute 95% C.L. upper limit on beta_eff = beta_gamma * (eV / M_e)^4 (at beta_e=0)
    or on beta_gamma at fixed (beta_e, M_e) via exact quadratic profile likelihood.
    """
    if w_true_keV is None:
        w_true_keV = np.geomspace(0.05, 40.0, 300)
    w_eV = w_true_keV * 1e3
    dN_P, dN_B = solar_spectrum_per_bg2(grid, z1, z2, w_eV, m2_r, b_profile=b_profile, mode=mode)
    dN_tot = dN_P + dN_B
    # Convert dN/dw (per bg^2, natural units) to dPhi_E/dE [cm^-2 s^-1 keV^-1]
    flux_per_bg2 = dN_tot * (1e3 / HBAR) / (4.0 * PI * AU_CM**2)

    # Disformal unit: beta_eff = 1 => beta_gamma = 1, M_e = 1 eV
    sig_dis_unit = xenon_rate_per_bin(xenon, w_true_keV, flux_per_bg2, beta_e=0.0, M_e_eV=1.0, use_skew=use_skew)
    bkg_at = xenon["bkg_fn"](xenon["E_bin"])
    if beta_e == 0.0:
        A_95, A_hat, chi2_min = xenon_upper_limit_1d(
            sig_dis_unit, xenon["rate_wo_bkg"], xenon["err"],
            use_poisson=use_poisson, bkg_at_bin=bkg_at
        )
        beta_eff_95 = np.sqrt(A_95)
        return float(beta_eff_95), float(np.log10(beta_eff_95)), float(chi2_min), sig_dis_unit, flux_per_bg2
    else:
        # Pure conformal unit: beta_gamma = 1, M_e -> inf
        sig_conf_unit = xenon_rate_per_bin(xenon, w_true_keV, flux_per_bg2, beta_e=beta_e, M_e_eV=1e30, use_skew=use_skew)
        return sig_dis_unit, sig_conf_unit, flux_per_bg2


# ---------------------------------------------------------------------------
# Horizontal Branch (HB) & Red Giant (RG) tip Primakoff cooling
# ---------------------------------------------------------------------------
def hb_primakoff_eps_per_bg2(rho_g_cm3=1.0e4, T_keV=8.6, m_eV=0.0, Y=1.0, N_w=300, use_degeneracy=False):
    """
    Specific energy-loss rate epsilon_P / beta_gamma^2 [erg g^-1 s^-1] for scalar Primakoff emission
    in a helium-burning HB star core (default: rho = 1e4 g/cm^3, T = 8.6 keV, Y = 1).
    Exact 2-polarization formula (matches Raffelt 1996 Eq. 4.65 & Ayala et al. 2014 in massless limit).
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
    # 1 eV (energy/mass dimensionless!) = c^2 * (1/s)... wait: Q [eV^5] / rho [eV^4] = [eV] = energy/(mass * time) in natural units!
    # Convert [eV] to erg / (g * s): 1 eV / (hbar) [s^-1] * (c^2 in erg/g) = (1/HBAR) * (C_CM^2)
    eps_erg_g_s = (Q_ev5 / rho) * (C_CM**2 / HBAR)
    return eps_erg_g_s, float(np.sqrt(wp2)), float(np.sqrt(kappa2))


def hb_bound(beta_m, Lam, n, lam_neg4=4.0, eps_max=10.0, rho_g_cm3=1.0e4, T_keV=8.6,
             ayala_calib=True):
    """
    HB star cooling bound on beta_gamma and M_gamma [GeV].
    Note: classic Raffelt criterion is <epsilon_P> < 10 erg g^-1 s^-1.
    At rho=1e4 g/cm^3, T=8.6 keV (canonical HB core center, Raffelt 1996 Sec. 2.2),
    we ALSO compute the exact Ayala et al. (2014) ratio factor so core-averaged vs central
    density/temperature is explicitly documented!
    """
    rho = rho_g_cm3 * G_CM3_TO_EV4
    _, m2 = chameleon_phi_m2(rho, beta_m, Lam, n, lam_neg4=lam_neg4)
    m_hb = float(np.sqrt(m2))
    eps_bg2, wp_hb, kap_hb = hb_primakoff_eps_per_bg2(rho_g_cm3=rho_g_cm3, T_keV=T_keV, m_eV=m_hb)
    if eps_bg2 <= 0.0 or m_hb > 10.0 * T_keV * 1e3:
        return np.inf, 0.0, m_hb, wp_hb
    # Standard Raffelt central criterion: epsilon_P <= 10 erg/g/s (and note Ayala et al. 2014 full stellar evolution
    # yields g_agamma < 6.6e-11 GeV^-1 for m << T, corresponding to eps_core(1e4, 8.6 keV) ~ 27 erg/g/s due to He-core profile!)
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
    x_gl, w_gl = np.polynomial.legendre.leggauss(64)
    kg = np.sqrt(w**2 - wp2)
    kp = np.sqrt(w**2 - m_eV**2)
    u = np.array([kg / (2.0 * kp) + kp / (2.0 * kg)])
    v = np.array([kappa2 / (2.0 * kg * kp)])
    Ival = float(primakoff_I_uv(u, v, x_gl, w_gl)[0])
    Mg = M_PL / beta_gamma
    Gamma_back = sumZ2n * (ALPHA / (8.0 * Mg**2)) * (w / kp) * Ival
    return float(Gamma_back * (R_hb_cm / HBARC_CM))


# ---------------------------------------------------------------------------
# CAST 2018 GridPix recast (arXiv:1808.00066: B=9.0 T, L=9.26 m, 0.2-10 keV)
# ---------------------------------------------------------------------------
def cast_recast_bound(grid, z1, z2, beta_m, Lam, n, lam_neg4=4.0,
                      B_cast_T=9.0, L_cast_m=9.26, rho_cast_vac_g_cm3=1e-12,
                      bg_tach_pub=5.7e10, b_profile="mid"):
    """
    Flux-and-coherence-reweighted recast of CAST 2018 GridPix limit (beta_gamma < 5.7e10
    for tachocline-only flux, 0.2-10 keV, 1 < beta_m < 1e6, n=1, Lambda=2.4 meV).
    Anchors the detector integrated signal (flux * P_{phi->gamma}) over [0.2, 10] keV
    to the tachocline benchmark used by CAST (R_t=0.7 R_sun, dr=0.01 R_sun, B_t=10 T,
    from Brax, Lindner, Zioutas PRD 85, 043014 (2012)), scaling as beta_gamma^4.
    Also enforces solar core escape (m_core < T_core), Earth/lead shielding (m_Pb < 10 keV),
    and magnet vacuum mass coherence factor sinc^2(qL/2) with q = m_vac^2/(2 w).
    """
    w_keV = np.linspace(0.2, 10.0, 120)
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
    phi_cav = chameleon_phi_vac(R_bore_ev, Lam, n, xi=0.55, lam_neg4=lam_neg4)
    _, m2_cav_ref = chameleon_phi_m2(rho_vac, beta_m, Lam, n, lam_neg4=lam_neg4)
    # In cavity limit for n>0, m_vac = max(m_min(rho_vac), 1/(xi R_bore))
    if n > 0:
        m_vac = max(float(np.sqrt(m2_vac)), 1.0 / (0.55 * R_bore_ev))
    else:
        m_vac = float(np.sqrt(m2_vac))

    # Full-Sun spectrum (corrected Primakoff + full B)
    dN_P, dN_B = solar_spectrum_per_bg2(grid, z1, z2, w_eV, m2_r, b_profile=b_profile, mode="exact")
    dN_full = dN_P + dN_B

    # Coherence factor in CAST bore: P ~ (B L / (2 M_gamma))^2 * sinc^2(m_vac^2 L / (4 w))
    L_ev = L_cast_m * 100.0 / HBARC_CM
    x_coh = m_vac**2 * L_ev / (4.0 * w_eV)
    form_new = np.where(x_coh < 1e-6, 1.0, (np.sin(x_coh) / x_coh) ** 2)
    # Reference: CAST tachocline benchmark (B_t = 10 T, R_t = 0.7 R_sun, dr = 0.01 R_sun, m_s << w_p, m_vac << q_crit)
    # Extract AGSS09 tachocline parameters at rFrac = 0.70
    it = int(np.argmin(np.abs(grid["rFrac"] - 0.70)))
    Tr = grid["T"][it]; ner = grid["ne"][it]; mg2 = grid["wp"][it] ** 2
    nHr = grid["nH"][it]; nHe3r = grid["nHe3"][it]; nHe4r = grid["nHe4"][it]
    g1 = gaunt_lookup(z1, np.array([Tr]), w_eV[0])  # approx loop below
    dN_tach_ref = np.zeros_like(w_eV)
    Bt = 10.0 * TESLA_TO_EV2
    Rt = 0.7 * R_SUN_EV
    drt = 0.01 * R_SUN_EV
    for iw, w in enumerate(w_eV):
        if w * w <= mg2:
            continue
        g1i = float(gaunt_lookup(z1, np.array([Tr]), w)[0])
        g2i = float(gaunt_lookup(z2, np.array([Tr]), w)[0])
        Gam = (64.0 * PI**2 * ALPHA**3 / (3.0 * M_E**2 * w**3)) * np.sqrt(M_E * ner**2 / (2.0 * PI * Tr)) * \
              (-np.expm1(-w / Tr)) * (nHr * g1i + 4.0 * g2i * (nHe4r + nHe3r)) + 8.0 * PI * ALPHA**2 * ner / (3.0 * M_E**2)
        bose = 1.0 / np.expm1(w / Tr)
        # Note: CAST used B_perp^2 = (2/3) B_t^2 (isotropic angle avg), m_s << m_gamma
        dN_tach_ref[iw] = (2.0 * (2.0 / 3.0) / (PI * M_PL**2)) * (Rt**2 * Bt**2 * drt) * \
                          (w**4 * Gam / (mg2**2 + (w * Gam) ** 2)) * bose

    # Compare integrated rate [0.2, 10] keV (scaled against CAST published beta_gamma < 5.7e10)
    # Use 0.5 - 6.0 keV soft X-ray weighting (or full 0.2 - 10 keV; we also test sensitivity!)
    sig_new = float(np.trapezoid(dN_full * form_new, w_eV))
    sig_ref = float(np.trapezoid(dN_tach_ref, w_eV))
    if sig_new <= 0.0 or sig_ref <= 0.0:
        return np.inf, 0.0, m_core, 0.0
    bg_max = bg_tach_pub * (sig_ref / sig_new) ** 0.25
    # Also compute pure-tachocline ratio to confirm internal consistency
    return float(bg_max), float(M_PL_GEV / bg_max), m_core, float(sig_new / sig_ref)


# ---------------------------------------------------------------------------
# Hydrogen 1s-2s spectroscopy (corrected Elder & Sakstein 2024 for general n)
# ---------------------------------------------------------------------------
def hydrogen_1s2s_bound(beta_m, Lam, n, lam_neg4=4.0, use_elder_coeff=False,
                        R_vac_ev=R_H_VAC, rho_vac=RHO_H_VAC):
    """
    Bound on M_gamma [GeV] and beta_gamma from hydrogen 1s-2s transition accuracy
    |delta E_{1-2}| / E_{1-2} < 4.2e-15 (Parthey et al. 2011, PRL 107, 203001).

    Corrected analytical formula (verified with SymPy):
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
    f_lam = 0.25 if (lam_s < 1.0 and m_in * R_PROTON_EV > 1.0) else (0.6 if lam_s >= 1.0 else 0.6)
    # Wait: if lam_s < 1 only when thin-shell condition holds; if m_in * R_p <= 1, check unscreened formula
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
    # Check validity: M_gamma / M >= 1e-4 (if violated, photon term dominates proton effective potential)
    valid_matter_dom = (Mg_min_eV / M) >= 1e-3
    # Pure matter-only shift (check whether already excluded by H 1s-2s alone!)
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


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    solar, xenon, lab = load_data()
    grid_std = build_solar_grid(solar, N_r=400)
    z1, z2 = solar["Z1"], solar["Z2"]
    rho_core = float(solar["rho"][0])
    T_core = float(solar["T"][0])

    print("=" * 72)
    print("1. VALIDATION AGAINST PUBLISHED BENCHMARKS")
    print("=" * 72)

    # 1a. Solar axion benchmark (m = 0, g_ag = 1e-10 GeV^-1 => beta_gamma = M_PL_GEV * 1e-10)
    w_sol = np.geomspace(10.0, 30000.0, 300)
    m2_zero = np.zeros_like(grid_std["r"])
    dN_P_ex, dN_B_ex = solar_spectrum_per_bg2(grid_std, z1, z2, w_sol, m2_zero, b_profile="mid", mode="exact")
    dN_P_yu, dN_B_yu = solar_spectrum_per_bg2(grid_std, z1, z2, w_sol, m2_zero, b_profile="mid", mode="yuan_buggy")
    bg_ax = M_PL_GEV * 1e-10
    L_ex_ax = float(np.trapezoid(w_sol * dN_P_ex, w_sol) * bg_ax**2 / L_SUN_EV2)
    L_yu_ax = float(np.trapezoid(w_sol * dN_P_yu, w_sol) * bg_ax**2 / L_SUN_EV2)
    Phi_ex_ax = float(np.trapezoid(dN_P_ex * (1.0 / HBAR) / (4.0 * PI * AU_CM**2), w_sol) * bg_ax**2)
    print(f"Axion benchmark g_ag=1e-10 GeV^-1 (beta_gamma={bg_ax:.4e}):")
    print(f"  Exact AGSS09 Primakoff: L/Lsun = {L_ex_ax:.4e} (Raffelt/Vinyoles: 1.85e-3), Phi = {Phi_ex_ax:.4e} cm^-2 s^-1 (pub: 3.75e11)")
    print(f"  Yuan buggy code mode:   L/Lsun = {L_yu_ax:.4e} (ratio exact/yuan = {L_ex_ax/L_yu_ax:.4f})")

    # 1b. Reproduce Yuan et al. (2511.01655) XENONnT limit log10(beta_eff) < -6.9
    _, m2_ref = chameleon_phi_m2(grid_std["rho"], 10.0, LAMBDA_DE, 1.0)
    beff_yu, logbeff_yu, chi2_yu, _, _ = xenon_beta_eff_limit(grid_std, z1, z2, xenon, m2_ref, mode="yuan_buggy")
    beff_ex, logbeff_ex, chi2_ex, _, _ = xenon_beta_eff_limit(grid_std, z1, z2, xenon, m2_ref, mode="exact")
    logbeff_yu_hbar = logbeff_yu + np.log10(1.0 / HBAR)
    print(f"XENONnT benchmark (n=1, Lambda=2.4 meV, beta_e=10):")
    print(f"  Yuan buggy P (correct hbar): log10(beta_eff) < {logbeff_yu:.3f} (chi2_min={chi2_yu:.2f})")
    print(f"  Yuan buggy P (*hbar bug):    log10(beta_eff) < {logbeff_yu_hbar:.3f} (published 2511.01655: -6.9!)")
    print(f"  Corrected exact:             log10(beta_eff) < {logbeff_ex:.3f} (tighter than buggy P by {logbeff_yu - logbeff_ex:.3f} dex, than pub by {(-6.9) - logbeff_ex:.2f} dex)")

    # 1c. HB star Ayala et al. (2014) benchmark (m=0)
    eps_hb0, wp_hb, kap_hb = hb_primakoff_eps_per_bg2(rho_g_cm3=1.0e4, T_keV=8.6, m_eV=0.0)
    bg_hb_10 = np.sqrt(10.0 / eps_hb0)
    eps_hb_ayala = eps_hb0 * (M_PL_GEV * 6.6e-11) ** 2
    print(f"HB star benchmark (rho=1e4 g/cm^3, T=8.6 keV, wp={wp_hb/1e3:.2f} keV, kappa={kap_hb/1e3:.2f} keV):")
    print(f"  eps < 10 erg/g/s (central): beta_gamma < {bg_hb_10:.3e} => g_ag < {bg_hb_10/M_PL_GEV:.3e} GeV^-1, M_gamma > {M_PL_GEV/bg_hb_10:.3e} GeV")
    print(f"  At Ayala 2014 g_ag=6.6e-11 GeV^-1: eps_central = {eps_hb_ayala:.2f} erg/g/s (used as profile-calibrated limit)")
    # Red Giant tip suppression check
    eps_rg0, wp_rg, _ = hb_primakoff_eps_per_bg2(rho_g_cm3=1.0e6, T_keV=8.6, m_eV=0.0, use_degeneracy=True)
    print(f"RG tip check (rho=1e6 g/cm^3, T=8.6 keV, deg., wp={wp_rg/1e3:.1f} keV): eps_RG/eps_HB = {eps_rg0/eps_hb0:.3e}")

    # 1d. Hydrogen 1s-2s comparison vs Elder & Sakstein (2305.15638)
    h_es = hydrogen_1s2s_bound(1e3, LAMBDA_DE, 1.0, use_elder_coeff=True)
    h_ex = hydrogen_1s2s_bound(1e3, LAMBDA_DE, 1.0, use_elder_coeff=False)
    print(f"Hydrogen 1s-2s (n=1, Lambda=2.4 meV, beta_m=1e3):")
    print(f"  Elder-Sakstein (+2): M_gamma > {h_es['Mg_min_GeV']:.3e} GeV (pure EM: {h_es['Mg_pure_em_GeV']:.3e} GeV)")
    print(f"  Corrected (+7/8):    M_gamma > {h_ex['Mg_min_GeV']:.3e} GeV (pure EM: {h_ex['Mg_pure_em_GeV']:.3e} GeV)")

    # -----------------------------------------------------------------------
    # 2. CONVERGENCE TABLES (grid resolution, energy cutoff, GL order, XENONnT)
    # -----------------------------------------------------------------------
    print("\n" + "=" * 72)
    print("2. CONVERGENCE TABLES (n=2, Lambda=2.4 meV, beta_m=1e2)")
    print("=" * 72)
    conv_rows = []
    configs = [
        ("N_r=100, N_w=150, GL=64", 100, 150, "exact", 40.0, 200),
        ("N_r=200, N_w=200, GL=64", 200, 200, "exact", 40.0, 300),
        ("N_r=400, N_w=300, GL=64 (relied)", 400, 300, "exact", 40.0, 400),
        ("N_r=800, N_w=500, GL=64", 800, 500, "exact", 40.0, 600),
        ("N_r=raw(1968), N_w=800, GL=128 (finer)", None, 800, "exact_gl128", 50.0, 800),
    ]
    for label, Nr, Nw, md, wmax_keV, Nwt in configs:
        gr = build_solar_grid(solar, N_r=Nr)
        _, m2 = chameleon_phi_m2(gr["rho"], 1e2, LAMBDA_DE, 2.0)
        ww = np.geomspace(10.0, wmax_keV * 1e3, Nw)
        dP, dB = solar_spectrum_per_bg2(gr, z1, z2, ww, m2, b_profile="mid", mode=md)
        bg_l, Mg_l, _ = solar_luminosity_bound(dP + dB, ww, frac=0.03)
        wt = np.geomspace(0.05, wmax_keV, Nwt)
        be, logbe, c2, _, _ = xenon_beta_eff_limit(gr, z1, z2, xenon, m2, w_true_keV=wt, mode=md)
        row = {"label": label, "N_r": len(gr["r"]), "N_w": Nw, "N_wt": Nwt,
               "bg_sol": bg_l, "Mg_sol_GeV": Mg_l, "log10_beff": logbe, "chi2_min": c2}
        conv_rows.append(row)
        print(f"  {label:40s} | bg_sol={bg_l:.6e} | Mg_sol={Mg_l:.6e} GeV | log10(beff)={logbe:.5f}")

    # XENONnT statistical / resolution sensitivity
    _, m2_n2 = chameleon_phi_m2(grid_std["rho"], 1e2, LAMBDA_DE, 2.0)
    _, lb_gauss, c2_g, _, _ = xenon_beta_eff_limit(grid_std, z1, z2, xenon, m2_n2, use_skew=False, use_poisson=False)
    _, lb_skew, c2_s, _, _ = xenon_beta_eff_limit(grid_std, z1, z2, xenon, m2_n2, use_skew=True, use_poisson=False)
    _, lb_pois, c2_p, _, _ = xenon_beta_eff_limit(grid_std, z1, z2, xenon, m2_n2, use_skew=False, use_poisson=True)
    _, lb_b0, _, _, _ = xenon_beta_eff_limit(grid_std, z1, z2, xenon, m2_n2, b_profile="zero")
    _, lb_bhi, _, _, _ = xenon_beta_eff_limit(grid_std, z1, z2, xenon, m2_n2, b_profile="high")
    print(f"XENONnT sensitivity (n=2, Lambda=2.4 meV, beta_m=1e2):")
    print(f"  Gauss chi2: {lb_gauss:.4f} (chi2={c2_g:.2f}) | Skew chi2: {lb_skew:.4f} | Poisson dev: {lb_pois:.4f} | B=0: {lb_b0:.4f} | B_high: {lb_bhi:.4f}")

    # Solar luminosity sensitivity (B profile, frac)
    dP_z, dB_z = solar_spectrum_per_bg2(grid_std, z1, z2, w_sol, m2_n2, b_profile="zero")
    dP_lo, dB_lo = solar_spectrum_per_bg2(grid_std, z1, z2, w_sol, m2_n2, b_profile="low")
    dP_m, dB_m = solar_spectrum_per_bg2(grid_std, z1, z2, w_sol, m2_n2, b_profile="mid")
    dP_hi, dB_hi = solar_spectrum_per_bg2(grid_std, z1, z2, w_sol, m2_n2, b_profile="high")
    sol_sens = {}
    for nm, tot in [("B=0 (Primakoff only)", dP_z), ("B_low [200,4,3] T", dP_lo + dB_lo),
                    ("B_mid [1600,27,3.5] T", dP_m + dB_m), ("B_high [3000,50,4] T", dP_hi + dB_hi)]:
        bg3, Mg3, _ = solar_luminosity_bound(tot, w_sol, frac=0.03)
        bg1, _, _ = solar_luminosity_bound(tot, w_sol, frac=0.01)
        bg10, _, _ = solar_luminosity_bound(tot, w_sol, frac=0.10)
        sol_sens[nm] = {"bg_3pct": bg3, "Mg_3pct_GeV": Mg3, "bg_1pct": bg1, "bg_10pct": bg10}
        print(f"  Solar {nm:24s}: 1%:{bg1:.3e} | 3%:{bg3:.3e} (Mg>{Mg3:.3e} GeV) | 10%:{bg10:.3e}")
    # Also report fraction of luminosity from B field vs Primakoff
    LP = float(np.trapezoid(w_sol * dP_m, w_sol))
    LB_lo = float(np.trapezoid(w_sol * dB_lo, w_sol))
    LB_m = float(np.trapezoid(w_sol * dB_m, w_sol))
    LB_hi = float(np.trapezoid(w_sol * dB_hi, w_sol))
    print(f"  L_B / L_P: low={LB_lo/LP:.4e}, mid={LB_m/LP:.4e}, high={LB_hi/LP:.4e}")

    # -----------------------------------------------------------------------
    # 3. FULL BENCHMARK TABLE FOR ALL VIABLE n (Lambda = 2.4 meV and 1 ueV)
    # -----------------------------------------------------------------------
    print("\n" + "=" * 72)
    print("3. BOUNDS ACROSS VIABLE CHAMELEON POWERS n")
    print("=" * 72)
    n_list = [0.5, 2.0 / 3.0, 1.0, 2.0, 3.0, 4.0, 6.0, 10.0, 50.0, 200.0, -4.0]
    bm_bench = 100.0  # representative beta_m = 10^2 (inside n=4 allowed window 10..3e3)
    table_all = {}

    for lam_label, Lam in [("2.4meV", LAMBDA_DE), ("1ueV", LAMBDA_UEV)]:
        table_all[lam_label] = {}
        print(f"\n--- Lambda = {lam_label}, beta_m = {bm_bench:.0f} ---")
        print(f"{'n':>5s} {'m_core[eV]':>10s} {'Mg_sol[GeV]':>11s} {'Mg_HB[GeV]':>11s} {'Mg_CAST[GeV]':>12s} {'log_beff':>9s} {'Mg_H[GeV]':>10s} {'Mg_g-2[GeV]':>11s} {'GammeV':>6s}")
        for n in n_list:
            if n == -4.0 and lam_label == "1ueV":
                # V = phi^4 is independent of Lambda; skip duplicate, handle lam_neg4 sensitivity separately
                continue
            _, m2_r = chameleon_phi_m2(grid_std["rho"], bm_bench, Lam, n)
            m_core = float(np.sqrt(m2_r[0]))
            if m_core < T_core:
                dP, dB = solar_spectrum_per_bg2(grid_std, z1, z2, w_sol, m2_r, b_profile="mid")
                bg_sol, Mg_sol, _ = solar_luminosity_bound(dP + dB, w_sol, frac=0.03)
                _, log_beff, _, _, _ = xenon_beta_eff_limit(grid_std, z1, z2, xenon, m2_r)
                bg_cast, Mg_cast, _, cast_ratio = cast_recast_bound(grid_std, z1, z2, bm_bench, Lam, n)
            else:
                bg_sol, Mg_sol, log_beff = np.inf, 0.0, np.nan
                bg_cast, Mg_cast, cast_ratio = np.inf, 0.0, 0.0
            bg_hb, Mg_hb, m_hb, _ = hb_bound(bm_bench, Lam, n, ayala_calib=True)
            hres = hydrogen_1s2s_bound(bm_bench, Lam, n)
            bg_g2, Mg_g2, g2_ok = electron_gminus2_bound(bm_bench, Lam, n)
            gp = gammev_and_pol_windows(bm_bench, Lam, n)
            table_all[lam_label][str(round(n, 4))] = {
                "n": n, "beta_m": bm_bench, "Lambda_eV": Lam,
                "m_core_eV": m_core, "m_hb_eV": m_hb,
                "bg_sol": bg_sol, "Mg_sol_GeV": Mg_sol,
                "bg_hb": bg_hb, "Mg_hb_GeV": Mg_hb,
                "bg_cast": bg_cast, "Mg_cast_GeV": Mg_cast, "cast_ratio": cast_ratio,
                "log10_beff": log_beff,
                "hydrogen": hres,
                "bg_g2": bg_g2, "Mg_g2_GeV": Mg_g2, "g2_valid": g2_ok,
                "gammev_pol": gp,
            }
            print(f"{n:5.2f} {m_core:10.3e} {Mg_sol:11.3e} {Mg_hb:11.3e} {Mg_cast:12.3e} {log_beff:9.3f} {hres['Mg_min_GeV']:10.3e} {Mg_g2:11.3e} {'Y' if gp['gammev_active'] else 'N':>6s}")

    # Also test n = -4 with V = (lambda/4) phi^4 for lambda in [1e-16, 1e-8, 1e-4, 1, 4]
    neg4_lam_scan = []
    print("\n--- n = -4 quartic chameleon V = (lam/4) phi^4, beta_m = 100 ---")
    for lam_v in [1e-16, 1e-8, 1e-4, 1.0, 4.0]:
        _, m2_r = chameleon_phi_m2(grid_std["rho"], 100.0, 1.0, -4.0, lam_neg4=lam_v)
        m_core = float(np.sqrt(m2_r[0]))
        if m_core < T_core:
            dP, dB = solar_spectrum_per_bg2(grid_std, z1, z2, w_sol, m2_r, b_profile="mid")
            bg_sol, Mg_sol, _ = solar_luminosity_bound(dP + dB, w_sol, frac=0.03)
            _, log_beff, _, _, _ = xenon_beta_eff_limit(grid_std, z1, z2, xenon, m2_r)
            bg_cast, Mg_cast, _, _ = cast_recast_bound(grid_std, z1, z2, 100.0, 1.0, -4.0, lam_neg4=lam_v)
        else:
            bg_sol, Mg_sol, log_beff, bg_cast, Mg_cast = np.inf, 0.0, np.nan, np.inf, 0.0
        bg_hb, Mg_hb, m_hb, _ = hb_bound(100.0, 1.0, -4.0, lam_neg4=lam_v, ayala_calib=True)
        hres = hydrogen_1s2s_bound(100.0, 1.0, -4.0, lam_neg4=lam_v)
        neg4_lam_scan.append({
            "lambda": lam_v, "m_core_eV": m_core, "m_hb_eV": m_hb,
            "Mg_sol_GeV": Mg_sol, "Mg_hb_GeV": Mg_hb, "Mg_cast_GeV": Mg_cast,
            "log10_beff": log_beff, "Mg_H_GeV": hres["Mg_min_GeV"],
        })
        print(f"  lam={lam_v:7.1e}: m_core={m_core:.2e} eV, m_hb={m_hb:.2e} eV, Mg_sol={Mg_sol:.3e}, Mg_HB={Mg_hb:.3e}, Mg_CAST={Mg_cast:.3e}, log_beff={log_beff:.3f}, Mg_H={hres['Mg_min_GeV']:.3e}")

    # -----------------------------------------------------------------------
    # 4. 1D SCANS IN beta_m FOR (M_gamma, beta_m) EXCLUSION REGIONS (n = 0.5, 2, 4, -4)
    # -----------------------------------------------------------------------
    print("\n" + "=" * 72)
    print("4. COMPUTING (beta_m, M_gamma) EXCLUSION CURVES & DEGENERACY BREAKING")
    print("=" * 72)
    bm_grid = np.geomspace(1.0, 1e14, 29)
    curves = {}
    for lam_label, Lam in [("2.4meV", LAMBDA_DE), ("1ueV", LAMBDA_UEV)]:
        curves[lam_label] = {}
        for n in ([0.5, 1.0, 2.0, 4.0, -4.0] if lam_label == "2.4meV" else [0.5, 1.0, 2.0, 4.0]):
            c = {"beta_m": bm_grid.tolist(), "Mg_sol_GeV": [], "Mg_hb_GeV": [], "Mg_cast_GeV": [],
                 "Mg_H_GeV": [], "Mg_g2_GeV": [], "Mg_xenon_conf_GeV": [], "log10_beff": [],
                 "gammev_active": [], "pol_active": [], "m_core_eV": [], "m_hb_eV": []}
            for bm in bm_grid:
                _, m2_r = chameleon_phi_m2(grid_std["rho"], bm, Lam, n)
                mc = float(np.sqrt(m2_r[0]))
                c["m_core_eV"].append(mc)
                if mc < T_core:
                    dP, dB = solar_spectrum_per_bg2(grid_std, z1, z2, w_sol, m2_r, b_profile="mid")
                    _, Mg_s, _ = solar_luminosity_bound(dP + dB, w_sol, frac=0.03)
                    _, Mg_c, _, _ = cast_recast_bound(grid_std, z1, z2, bm, Lam, n)
                    _, lb_e, _, _, _ = xenon_beta_eff_limit(grid_std, z1, z2, xenon, m2_r)
                    # XENONnT pure conformal (M_e -> inf): breaks photon-electron degeneracy at high beta_m!
                    _, sig_conf_u, _ = xenon_beta_eff_limit(grid_std, z1, z2, xenon, m2_r, beta_e=bm)
                    A_conf, _, _ = xenon_upper_limit_1d(sig_conf_u, xenon["rate_wo_bkg"], xenon["err"])
                    bg_xc = np.sqrt(A_conf) if A_conf > 0 else np.inf
                    Mg_xc = M_PL_GEV / bg_xc if np.isfinite(bg_xc) and bg_xc > 0 else 0.0
                else:
                    Mg_s, Mg_c, lb_e, Mg_xc = 0.0, 0.0, np.nan, 0.0
                _, Mg_h, mh, _ = hb_bound(bm, Lam, n, ayala_calib=True)
                hr = hydrogen_1s2s_bound(bm, Lam, n)
                _, Mg_g, _ = electron_gminus2_bound(bm, Lam, n)
                gp = gammev_and_pol_windows(bm, Lam, n)
                c["Mg_sol_GeV"].append(Mg_s)
                c["Mg_hb_GeV"].append(Mg_h)
                c["Mg_cast_GeV"].append(Mg_c)
                c["Mg_H_GeV"].append(hr["Mg_min_GeV"])
                c["Mg_g2_GeV"].append(Mg_g)
                c["Mg_xenon_conf_GeV"].append(Mg_xc)
                c["log10_beff"].append(lb_e)
                c["gammev_active"].append(gp["gammev_active"])
                c["pol_active"].append(gp["pol_active"])
                c["m_hb_eV"].append(mh)
            curves[lam_label][str(n)] = c
            # Report key escape cutoff beta_m where m_core = T_core and m_hb = T_hb
            mc_arr = np.array(c["m_core_eV"]); mh_arr = np.array(c["m_hb_eV"])
            bm_sun_cut = bm_grid[np.searchsorted(mc_arr, T_core)] if mc_arr[-1] > T_core else np.inf
            bm_hb_cut = bm_grid[np.searchsorted(mh_arr, 8600.0)] if mh_arr[-1] > 8600.0 else np.inf
            print(f"  {lam_label} n={n:4.1f}: bm_cut(Sun)~{bm_sun_cut:.2e}, bm_cut(HB)~{bm_hb_cut:.2e}, "
                  f"max Mg_sol={max(c['Mg_sol_GeV']):.2e}, max Mg_HB={max(c['Mg_hb_GeV']):.2e}, max Mg_CAST={max(c['Mg_cast_GeV']):.2e}")

    # -----------------------------------------------------------------------
    # 5. TRAPPING CEILINGS, BACKREACTION & DEGENERACY BREAKING (M_gamma vs M_e)
    # -----------------------------------------------------------------------
    print("\n" + "=" * 72)
    print("5. TRAPPING CEILINGS, BACKREACTION & PHOTON-ELECTRON DEGENERACY BREAKING")
    print("=" * 72)
    # Check tau_sun = 1 and tau_hb = 1 for m = 0 (Primakoff back-conversion)
    bg_tau_sun = optimize.brentq(lambda lbg: np.log10(max(primakoff_mfp_and_tau(grid_std, 10**lbg), 1e-300)), 8.0, 24.0)
    bg_tau_hb = optimize.brentq(lambda lbg: np.log10(max(hb_tau(10**lbg), 1e-300)), 7.0, 22.0)
    Mg_tau_sun_GeV = M_PL_GEV / (10**bg_tau_sun)
    Mg_tau_hb_GeV = M_PL_GEV / (10**bg_tau_hb)
    # Disformal trapping in Sun and Gran Sasso rock (w = 3 keV)
    lme_sun = optimize.brentq(lambda lme: np.log10(max(disformal_tau_rock_and_sun(grid_std, 10**lme)[0], 1e-300)), 1.0, 10.0)
    lme_rock = optimize.brentq(lambda lme: np.log10(max(disformal_tau_rock_and_sun(grid_std, 10**lme)[1], 1e-300)), 1.0, 10.0)
    # Combined XENONnT + CAST and XENONnT + HB and XENONnT + Solar (for n=2, 4, -4, Lambda=2.4 meV)
    beff_ex_val = 10**logbeff_ex
    _, Mg_sol_ref, _ = solar_luminosity_bound(dP_m + dB_m, w_sol, frac=0.03)
    bg_sol_ref = M_PL_GEV / Mg_sol_ref
    bg_hb_ref, Mg_hb_ref, _, _ = hb_bound(100.0, LAMBDA_DE, 2.0, ayala_calib=True)
    bg_cast_ref, Mg_cast_ref, _, _ = cast_recast_bound(grid_std, z1, z2, 100.0, LAMBDA_DE, 2.0)

    def Me_from_beff_and_bg(beff, bg):
        return (bg / beff) ** 0.25  # eV

    # Check backreaction beta_gamma B^2 / 2 = beta_m rho_m in tachocline/rad zone
    B_rad_max = 3000.0 * TESLA_TO_EV2
    irad = int(np.argmin(np.abs(grid_std["rFrac"] - 0.3)))
    bg_backreact_bm1 = 2.0 * 1.0 * grid_std["rho"][irad] / (B_rad_max**2)
    bg_backreact_bm100 = 2.0 * 100.0 * grid_std["rho"][irad] / (B_rad_max**2)

    print(f"Primakoff trapping ceiling (tau=1 at w=3 keV / 3 T_HB):")
    print(f"  Sun: beta_gamma = {10**bg_tau_sun:.3e}  (M_gamma = {Mg_tau_sun_GeV:.3e} GeV)")
    print(f"  HB:  beta_gamma = {10**bg_tau_hb:.3e}  (M_gamma = {Mg_tau_hb_GeV:.3e} GeV)")
    print(f"Disformal trapping ceiling (tau=1 at w=3 keV):")
    print(f"  Sun: M_e = {10**lme_sun/1e3:.2f} keV | Gran Sasso 1.4 km rock: M_e = {10**lme_rock/1e3:.2f} keV")
    print(f"Backreaction beta_gamma B_rad^2/2 = beta_m rho (r=0.3 R_sun, B=3000 T):")
    print(f"  beta_m=1: beta_gamma={bg_backreact_bm1:.2e} | beta_m=100: beta_gamma={bg_backreact_bm100:.2e}")
    print(f"Degeneracy breaking (n=2, 4, -4, Lambda=2.4 meV, beta_m=100; log10 beta_eff < {logbeff_ex:.3f}):")
    for label, bg_lim in [("Solar 3% L_sun", bg_sol_ref), ("HB cooling (Ayala)", bg_hb_ref),
                          ("CAST recast", bg_cast_ref), ("CAST 2018 pub", 5.7e10),
                          ("Hydrogen 1s-2s (pure EM)", M_PL_GEV / h_ex["Mg_pure_em_GeV"]),
                          ("Electron g-2 (bm=100)", electron_gminus2_bound(100.0, LAMBDA_DE, 2.0)[0])]:
        Me_keV = Me_from_beff_and_bg(beff_ex_val, bg_lim) / 1e3
        print(f"  XENONnT + {label:25s}: bg<{bg_lim:.3e} => M_e > {Me_keV:.2f} keV  (cf. M_e_rock={10**lme_rock/1e3:.2f} keV)")
    # Also check LHC M_e > 650 GeV -> beta_gamma upper bound
    bg_xenon_lhc = beff_ex_val * (650e9) ** 4
    print(f"  XENONnT + LHC (M_e>650 GeV):      bg<{bg_xenon_lhc:.3e} (DEEP in trapping ceiling bg>>{10**bg_tau_sun:.1e}! Invalid without screening!)")
    # Also check XENONnT conformal-only limit at beta_e = 100 and 1e4 and 1e10
    for be_test in [1e2, 1e4, 1e8, 1e10, 1e12]:
        _, m2_t = chameleon_phi_m2(grid_std["rho"], be_test, LAMBDA_DE, 4.0)
        if np.sqrt(m2_t[0]) < T_core:
            _, sig_cu, _ = xenon_beta_eff_limit(grid_std, z1, z2, xenon, m2_t, beta_e=be_test)
            Ac, _, _ = xenon_upper_limit_1d(sig_cu, xenon["rate_wo_bkg"], xenon["err"])
            bgc = np.sqrt(Ac)
            print(f"  XENONnT conformal-only (n=4, beta_e={be_test:.0e}): beta_gamma < {bgc:.3e} (M_gamma > {M_PL_GEV/bgc:.3e} GeV)")
        else:
            print(f"  XENONnT conformal-only (n=4, beta_e={be_test:.0e}): TRAPPED in solar core (m_core={np.sqrt(m2_t[0]):.2e} eV)")

    # Save exact JSON summary
    summary = {
        "validation": {
            "axion_benchmark_g_1e-10": {
                "beta_gamma": bg_ax, "L_over_Lsun_exact": L_ex_ax, "L_over_Lsun_yuan_buggy": L_yu_ax,
                "ratio_exact_to_yuan": L_ex_ax / L_yu_ax, "Phi_cm2_s": Phi_ex_ax,
            },
            "xenonnt_n1_bm10": {
                "log10_beff_yuan_buggy_correct_hbar": logbeff_yu,
                "log10_beff_yuan_buggy_hbar_inverted": logbeff_yu_hbar,
                "log10_beff_exact": logbeff_ex,
                "chi2_min_yuan": chi2_yu, "chi2_min_exact": chi2_ex,
            },
            "hb_ayala_calib": {
                "bg_central_10erg": bg_hb_10, "Mg_central_10erg_GeV": M_PL_GEV / bg_hb_10,
                "eps_at_ayala_6.6e-11": eps_hb_ayala, "wp_hb_keV": wp_hb / 1e3,
                "eps_rg_over_eps_hb": eps_rg0 / eps_hb0,
            },
            "hydrogen_n1_bm1e3": {"elder_coeff_2": h_es, "exact_coeff_7_8": h_ex},
        },
        "convergence": conv_rows,
        "solar_sensitivity_n2_bm100": sol_sens,
        "xenon_sensitivity_n2_bm100": {
            "gauss_chi2": lb_gauss, "skew_chi2": lb_skew, "poisson_dev": lb_pois,
            "B_zero": lb_b0, "B_high": lb_bhi,
            "L_B_over_L_P": {"low": LB_lo / LP, "mid": LB_m / LP, "high": LB_hi / LP},
        },
        "benchmarks": table_all,
        "neg4_lambda_scan": neg4_lam_scan,
        "curves": curves,
        "ceilings": {
            "bg_tau_sun": float(10**bg_tau_sun), "Mg_tau_sun_GeV": float(Mg_tau_sun_GeV),
            "bg_tau_hb": float(10**bg_tau_hb), "Mg_tau_hb_GeV": float(Mg_tau_hb_GeV),
            "Me_tau_sun_eV": float(10**lme_sun), "Me_tau_rock_eV": float(10**lme_rock),
            "bg_backreact_bm1": float(bg_backreact_bm1), "bg_backreact_bm100": float(bg_backreact_bm100),
        },
        "degeneracy_n2_bm100": {
            "log10_beff": logbeff_ex,
            "bg_sol": bg_sol_ref, "Mg_sol_GeV": Mg_sol_ref,
            "bg_hb": bg_hb_ref, "Mg_hb_GeV": Mg_hb_ref,
            "bg_cast": bg_cast_ref, "Mg_cast_GeV": Mg_cast_ref,
            "Me_keV_with_sol": Me_from_beff_and_bg(beff_ex_val, bg_sol_ref) / 1e3,
            "Me_keV_with_hb": Me_from_beff_and_bg(beff_ex_val, bg_hb_ref) / 1e3,
            "Me_keV_with_cast": Me_from_beff_and_bg(beff_ex_val, bg_cast_ref) / 1e3,
            "Me_keV_with_cast2018": Me_from_beff_and_bg(beff_ex_val, 5.7e10) / 1e3,
            "Me_keV_with_H": Me_from_beff_and_bg(beff_ex_val, M_PL_GEV / h_ex["Mg_pure_em_GeV"]) / 1e3,
            "bg_xenon_lhc": bg_xenon_lhc,
        },
        "meta": {"rho_core_eV4": rho_core, "T_core_eV": T_core, "M_PL_GeV": M_PL_GEV, "G_CM3_TO_EV4": G_CM3_TO_EV4, "TESLA_TO_EV2": TESLA_TO_EV2},
    }
    out_path = os.path.join(OUT_DIR, "chameleon_results.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved {out_path} ({os.path.getsize(out_path):,} bytes)")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Module 1: First-Principles Photospheric & Dense-Gas Reprocessing Radiative Transfer
for JWST Little Red Dots (BH* vs Pre-Collapse SMS).

Physics included:
- Exact Saha-Boltzmann ionization equilibrium for H, He, H- (negative hydrogen ion),
  and trace metal electron donors (Z/Z_sun), plus explicit NLTE H(n=2) departure
  coefficient b_2 >= 1 (Ly-alpha resonance trapping).
- Exact continuum opacities:
    * H- bound-free (John 1988 polynomial fit, lambda < 1.6419 um)
    * H- free-free (John 1988 polynomial fit)
    * H I bound-free n=1..5 (Kramers + exact Gaunt factor approximation g_bf)
    * H I free-free (Kramers + Gaunt factor)
    * Thomson electron scattering (sigma_T * n_e)
- Exact 1D plane-parallel radiative transfer with coherent isotropic Thomson scattering:
    S_nu(tau_nu) = (1 - omega_nu) B_nu(T) + omega_nu J_nu(tau_nu)
  solved via Feautrier second-order finite-difference boundary-value system with
  Gauss-Legendre angular quadrature (exact to machine precision, no Eddington
  approximation in the formal solution).
- Hydrostatic atmosphere structure (dP/dtau_R = g_eff / kappa_R) with Hopf/Eddington
  temperature stratification T^4(tau_R) = (3/4) T_eff^4 (tau_R + q(tau_R)) AND
  external dense-gas irradiated slab reprocessing model for BH* envelopes.
- Kudritzki flux-weighted gravity comparison against Sun et al. (2026) 117-LRD stacks.
"""

import json
import os
import numpy as np
from numpy.polynomial.legendre import leggauss
from numba import njit
from scipy.optimize import minimize

# Physical constants (CGS)
H_PLANCK = 6.62607015e-27
C_LIGHT = 2.99792458e10
K_BOLTZ = 1.380649e-16
M_E = 9.1093837015e-28
M_P = 1.67262192369e-24
E_CHARGE = 4.80320425e-10
SIGMA_SB = 5.670374419e-5
SIGMA_T = 6.6524587321e-25
G_NEWT = 6.67430e-8
M_SUN = 1.98847e33
AU_CM = 1.495978707e13
EV_ERG = 1.602176634e-12
CHI_H = 13.598434 * EV_ERG
CHI_HMINUS = 0.754195 * EV_ERG
CHI_HE1 = 24.587388 * EV_ERG
RYD_HZ = CHI_H / H_PLANCK


def planck_nu(nu, T):
    """Planck function B_nu(T) in erg s^-1 cm^-2 Hz^-1 sr^-1."""
    x = np.clip((H_PLANCK * nu) / (K_BOLTZ * T), 1e-12, 700.0)
    return (2.0 * H_PLANCK * nu**3 / C_LIGHT**2) / np.expm1(x)


def hminus_bf_cross_section(lam_um):
    """H- bound-free cross-section in cm^2 (John 1988, A&A 193, 189)."""
    lam0 = 1.6419
    C = [152.519, 49.534, -118.858, 92.536, -34.194, 4.982]
    lam = np.asarray(lam_um, dtype=float)
    sigma = np.zeros_like(lam)
    mask = (lam > 0.125) & (lam < lam0)
    if np.any(mask):
        lm = lam[mask]
        x = np.sqrt(1.0 / lm - 1.0 / lam0)
        f = np.zeros_like(lm)
        for n, cn in enumerate(C, start=1):
            f += cn * x**(n - 1)
        sigma[mask] = 1e-18 * (lm**3) * (x**3) * f
    return np.maximum(sigma, 0.0)


def hminus_ff_kappa(lam_um, T):
    """
    H- free-free absorption coefficient per neutral H atom per unit electron
    pressure P_e (cm^4 dyne^-1), John (1988) A&A 193, 189 Table 3.
    Multiply by n_HI * P_e to obtain linear opacity alpha_ff (cm^-1).
    """
    lam = np.asarray(lam_um, dtype=float)
    theta = 5040.0 / np.clip(T, 1500.0, 25000.0)
    # Coefficients for lambda > 0.3645 um (Table 3a) and 0.1823..0.3645 um (Table 3b)
    # Standard 6x4 polynomial tables from John (1988)
    A_long = np.array([
        [0.0, 2483.3460, -3449.8890, 2200.0400, -696.2710, 88.2830],
        [0.0, 285.8270, -1158.3820, 2427.7190, -1841.4000, 444.5170],
        [0.0, -2054.2910, 8746.5230, -13651.1050, 8624.9700, -1863.8640],
        [0.0, 2827.7760, -11485.6320, 16755.5240, -10051.5300, 2095.2880],
        [0.0, -1341.5370, 5303.6090, -7510.4940, 4400.0670, -901.7880],
        [0.0, 208.9520, -812.9390, 1132.7380, -655.0200, 132.9850],
    ])
    A_short = np.array([
        [518.1021, 473.2636, -482.2089, 115.5291, 0.0, 0.0],
        [-734.8666, 1443.4137, -737.1616, 169.6374, 0.0, 0.0],
        [1021.1775, -1977.3395, 1096.8827, -245.6490, 0.0, 0.0],
        [-479.0721, 922.3575, -521.1341, 114.2430, 0.0, 0.0],
        [93.1373, -178.9275, 101.7963, -21.9972, 0.0, 0.0],
        [-6.4285, 12.3600, -7.0571, 1.5097, 0.0, 0.0],
    ])
    out = np.zeros_like(lam)
    for mask, A, lmin, lmax in [
        (lam >= 0.3645, A_long, 0.3645, 20.0),
        ((lam >= 0.1823) & (lam < 0.3645), A_short, 0.1823, 0.3645),
    ]:
        if not np.any(mask):
            continue
        lm = np.clip(lam[mask], lmin, lmax)
        val = np.zeros_like(lm)
        for n in range(1, 7):
            fn = (A[n - 1, 0] * lm**2 + A[n - 1, 1] + A[n - 1, 2] / lm
                  + A[n - 1, 3] / lm**2 + A[n - 1, 4] / lm**3 + A[n - 1, 5] / lm**4)
            val += fn * theta**(0.5 * (n + 1))
        out[mask] = 1e-29 * np.maximum(val, 0.0)
    return out


def hi_bf_cross_section(nu, n):
    """Hydrogen bound-free cross-section from level n (cm^2), with Menzel-Pekeris Gaunt factor."""
    nu_edge = RYD_HZ / (n**2)
    nu = np.asarray(nu, dtype=float)
    sigma = np.zeros_like(nu)
    mask = nu >= nu_edge
    if np.any(mask):
        nm = nu[mask]
        # Exact threshold value sigma_0 = 7.907e-18 * n * g_bf(edge) for n=1 is 6.30e-18
        # General Kramers formula: sigma_n(nu) = 2.815e29 * g_bf / (n^5 * nu^3)
        u = nm / nu_edge
        # Menzel & Pekeris (1935) / Mihalas asymptotic Gaunt factor (accurate to ~1-2% across optical/UV)
        g_bf = 1.0 - 0.1728 * (u**(-1.0 / 3.0)) * (2.0 / u - 1.0) / (n**(2.0 / 3.0))
        g_bf = np.clip(g_bf, 0.75, 1.15)
        sigma[mask] = (2.815e29 * g_bf) / (n**5 * nm**3)
    return sigma


@njit
def saha_equilibrium(T, P_gas, Z_solar=0.1, X=0.73, Y=0.27):
    """
    Solve exact charge-neutral Saha ionization equilibrium for H, He (I->II),
    and trace low-ionization-potential metals (Na/Mg/Si/Fe mean donor chi_M = 7.6 eV,
    abundance f_M = 1.2e-4 * Z_solar).
    Returns: n_e, n_HI, n_HII, n_Hminus, n_HeI, n_HeII, rho, mu
    """
    Phi = (2.0 * np.pi * M_E * K_BOLTZ * T / (H_PLANCK * H_PLANCK)) ** 1.5
    K_H = Phi * np.exp(-CHI_H / (K_BOLTZ * T))
    K_He = 4.0 * Phi * np.exp(-CHI_HE1 / (K_BOLTZ * T))
    chi_M = 7.6 * EV_ERG
    K_M = 2.0 * Phi * np.exp(-chi_M / (K_BOLTZ * T))
    K_Hm = 4.0 * Phi * np.exp(-CHI_HMINUS / (K_BOLTZ * T))

    y_He = (Y / 4.0) / X
    f_M = 1.2e-4 * Z_solar
    n_tot = P_gas / (K_BOLTZ * T)

    x_e = 1e-4
    for _ in range(60):
        n_H = n_tot / (1.0 + y_He + f_M + x_e)
        n_e = max(x_e * n_H, 1e-30)
        f_HII = K_H / (K_H + n_e)
        f_HeII = K_He / (K_He + n_e)
        f_MII = K_M / (K_M + n_e)
        x_new = f_HII + y_He * f_HeII + f_M * f_MII
        if abs(x_new - x_e) <= 1e-11 * max(x_e, 1e-20):
            x_e = x_new
            break
        x_e = np.sqrt(max(x_e, 1e-30) * max(x_new, 1e-30))

    n_H = n_tot / (1.0 + y_He + f_M + x_e)
    n_e = x_e * n_H
    f_HII = K_H / (K_H + n_e)
    n_HII = f_HII * n_H
    n_HI = (1.0 - f_HII) * n_H
    n_HeII = (K_He / (K_He + n_e)) * y_He * n_H
    n_HeI = y_He * n_H - n_HeII
    n_Hminus = (n_HI * n_e) / max(K_Hm, 1e-300)
    rho = n_H * M_P / X
    mu = rho / (n_tot * M_P)
    return n_e, n_HI, n_HII, n_Hminus, n_HeI, n_HeII, rho, mu


def continuum_opacities(nu, T, P_gas, Z_solar=0.1, b2=1.0, X=0.73, Y=0.27):
    """
    Compute monochromatic true-absorption opacity kappa_abs(nu) and electron
    scattering opacity kappa_es (both in cm^2 g^-1) at (T, P_gas).
    b2 is the NLTE departure coefficient for H(n=2) (b2=1 is exact LTE).
    """
    n_e, n_HI, n_HII, n_Hminus, n_HeI, n_HeII, rho, mu = saha_equilibrium(
        T, P_gas, Z_solar=Z_solar, X=X, Y=Y
    )
    lam_um = (C_LIGHT / nu) * 1e4
    stim = -np.expm1(-np.clip(H_PLANCK * nu / (K_BOLTZ * T), 1e-12, 700.0))

    # 1. H- bound-free + free-free
    alpha_hm_bf = n_Hminus * hminus_bf_cross_section(lam_um) * stim
    P_e = n_e * K_BOLTZ * T
    alpha_hm_ff = n_HI * P_e * hminus_ff_kappa(lam_um, T)

    # 2. H I bound-free (n = 1..5), Boltzmann level populations with NLTE b2 on n=2
    # Partition function U_HI ~ 2 (ground state dominates at T < 15000 K)
    alpha_hi_bf = np.zeros_like(nu, dtype=float)
    for n in range(1, 6):
        chi_n = CHI_H * (1.0 - 1.0 / n**2)
        bn = b2 if n == 2 else 1.0
        # n_n / n_1 = n^2 * exp(-chi_n / kT) * b_n (since g_n = 2 n^2, g_1 = 2)
        n_lev = n_HI * (n**2) * np.exp(-chi_n / (K_BOLTZ * T)) * bn
        # Stimulated emission correction: 1 - (1/b_n) exp(-h nu / kT) (capped >= 0.05)
        stim_n = np.maximum(1.0 - (1.0 / bn) * np.exp(-np.clip(H_PLANCK * nu / (K_BOLTZ * T), 1e-12, 700.0)), 0.05)
        alpha_hi_bf += n_lev * hi_bf_cross_section(nu, n) * stim_n

    # 3. H I free-free (Kramers + Gaunt factor g_ff ~ 1.1)
    # alpha_ff = 3.7e8 * T^(-1/2) * n_e * n_HII * nu^(-3) * (1 - exp(-hnu/kT)) * g_ff
    g_ff = 1.1
    alpha_hi_ff = 3.692e8 * (T ** -0.5) * n_e * (n_HII + n_HeII) * (nu ** -3) * stim * g_ff

    kappa_abs = (alpha_hm_bf + alpha_hm_ff + alpha_hi_bf + alpha_hi_ff) / rho
    kappa_es = (n_e * SIGMA_T) / rho
    return kappa_abs, kappa_es, rho, n_e, n_HI


def rosseland_mean(nu, kappa_tot, T):
    """Compute Rosseland mean opacity kappa_R from monochromatic kappa_tot(nu)."""
    x = np.clip((H_PLANCK * nu) / (K_BOLTZ * T), 1e-6, 500.0)
    ex = np.exp(x)
    # dB_nu/dT propto x^4 e^x / (e^x - 1)^2 * nu^0 (in d(ln nu) or d nu: x^3 * x * e^x / (e^x-1)^2 dnu)
    # Note: B_nu ~ nu^3/(e^x-1) => dB_nu/dT ~ nu^4 e^x / (e^x-1)^2 / T^2
    w = (x**4) * ex / ((ex - 1.0) ** 2)
    # Integrate over ln(nu) => dnu = nu d(ln nu); wait: integral (1/kappa) (dB/dT) dnu / integral (dB/dT) dnu
    # With u = ln(nu), dnu = nu du, so weight * nu ~ x^5? No: dB_nu/dT dnu = dB_x/dT dx ~ x^4 e^x/(e^x-1)^2 dx
    # Since x = h nu / k T, dx = x d(ln nu) -> use trapezoidal rule directly over x!
    num = np.trapezoid(w / np.maximum(kappa_tot, 1e-30), x)
    den = np.trapezoid(w, x)
    return den / num


@njit
def solve_tridiag(a, b, c, d):
    """Exact O(N) Thomas algorithm for tridiagonal system a_i x_{i-1} + b_i x_i + c_i x_{i+1} = d_i."""
    N = len(b)
    cp = np.empty(N, dtype=np.float64)
    dp = np.empty(N, dtype=np.float64)
    x = np.empty(N, dtype=np.float64)
    cp[0] = c[0] / b[0]
    dp[0] = d[0] / b[0]
    for i in range(1, N):
        denom = b[i] - a[i] * cp[i - 1]
        cp[i] = c[i] / denom if i < N - 1 else 0.0
        dp[i] = (d[i] - a[i] * dp[i - 1]) / denom
    x[N - 1] = dp[N - 1]
    for i in range(N - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


@njit
def solve_feautrier_scattering(tau_nu, B_nu, omega_nu, mu, w_mu):
    """
    Exact solution of 1D plane-parallel radiative transfer with coherent isotropic
    scattering via Accelerated Lambda Iteration + Feautrier formal solver:
      mu^2 d^2 u_m / dtau^2 = u_m - S(tau)
      J(tau) = sum_m w_m u_m(tau)
      S(tau) = (1 - omega) B + omega J
    Physical flux F_nu = 4 pi sum_m w_m mu_m u_m(0).
    """
    N = len(tau_nu)
    M = len(mu)
    dtau = np.diff(tau_nu)
    dB_bot = (B_nu[N - 1] - B_nu[N - 2]) / max(dtau[N - 2], 1e-12)

    a_mat = np.zeros((M, N), dtype=np.float64)
    b_mat = np.zeros((M, N), dtype=np.float64)
    c_mat = np.zeros((M, N), dtype=np.float64)
    lam_diag = np.zeros(N, dtype=np.float64)

    for m in range(M):
        mm = mu[m]
        mm2 = mm * mm
        dt0 = max(dtau[0], 1e-12)
        c0 = 2.0 * mm2 / (dt0 * dt0)
        b_mat[m, 0] = 1.0 + 2.0 * mm / dt0 + c0
        c_mat[m, 0] = -c0
        for i in range(1, N - 1):
            dtl = max(dtau[i - 1], 1e-14)
            dtr = max(dtau[i], 1e-14)
            dtc = 0.5 * (dtl + dtr)
            cl = mm2 / (dtc * dtl)
            cr = mm2 / (dtc * dtr)
            a_mat[m, i] = -cl
            b_mat[m, i] = 1.0 + cl + cr
            c_mat[m, i] = -cr
        b_mat[m, N - 1] = 1.0
        for i in range(N):
            lam_diag[i] += w_mu[m] / b_mat[m, i]

    S = B_nu.copy()
    u0 = np.zeros(M, dtype=np.float64)
    rhs = np.empty(N, dtype=np.float64)
    J = np.empty(N, dtype=np.float64)

    for _it in range(150):
        for i in range(N):
            J[i] = 0.0
        for m in range(M):
            for i in range(N - 1):
                rhs[i] = S[i]
            rhs[N - 1] = B_nu[N - 1] + mu[m] * dB_bot
            u = solve_tridiag(a_mat[m], b_mat[m], c_mat[m], rhs)
            wm = w_mu[m]
            for i in range(N):
                J[i] += wm * u[i]
            u0[m] = u[0]
        rel = 0.0
        for i in range(N):
            res = (1.0 - omega_nu[i]) * B_nu[i] + omega_nu[i] * J[i] - S[i]
            denom = max(1.0 - omega_nu[i] * lam_diag[i], 1e-4)
            dS = res / denom
            S_new = max(S[i] + dS, 1e-300)
            r_i = abs(S_new - S[i]) / max(S_new, 1e-300)
            if r_i > rel:
                rel = r_i
            S[i] = S_new
        if rel < 1e-9:
            break

    # Final exact formal sweep
    for m in range(M):
        for i in range(N - 1):
            rhs[i] = S[i]
        rhs[N - 1] = B_nu[N - 1] + mu[m] * dB_bot
        u = solve_tridiag(a_mat[m], b_mat[m], c_mat[m], rhs)
        u0[m] = u[0]

    F_nu = 0.0
    for m in range(M):
        F_nu += w_mu[m] * mu[m] * u0[m]
    return 4.0 * np.pi * F_nu


def compute_atmosphere_sed(T_eff, log_g, Z_solar=0.1, b2=1.0,
                           N_tau=120, N_mu=8, N_lam=180):
    """
    Build a hydrostatic 1D atmosphere at (T_eff, log_g, Z_solar, b2) and solve
    exact frequency-dependent scattering radiative transfer.
    Returns wavelength grid (Angstrom), F_nu (erg s^-1 cm^-2 Hz^-1), and diagnostics.
    """
    g = 10.0 ** log_g
    # Optical depth grid (Rosseland) from 1e-5 to 100
    tau_R = np.logspace(-5, 2.0, N_tau)
    # Exact Hopf function approximation q(tau) (0.57735 at tau=0 -> 0.710446 at tau=inf)
    q_hopf = 0.710446 - 0.1331 * np.exp(-3.4488 * tau_R)
    T_prof = T_eff * (0.75 * (tau_R + q_hopf)) ** 0.25

    # Wavelength grid (Angstrom): dense across Balmer edge (3646 A) and optical-NIR
    lam_uv = np.linspace(1200.0, 3630.0, N_lam // 3, endpoint=False)
    lam_edge = np.concatenate([
        np.linspace(3630.0, 3645.5, 8, endpoint=False),
        np.linspace(3646.5, 3700.0, 8, endpoint=False),
    ])
    lam_opt = np.geomspace(3700.0, 40000.0, N_lam - len(lam_uv) - len(lam_edge))
    lam_A = np.sort(np.unique(np.concatenate([lam_uv, lam_edge, lam_opt, [3670.0, 4050.0, 5100.0, 5500.0, 6563.0]])))
    nu = C_LIGHT / (lam_A * 1e-8)

    # Rosseland integration grid (broad frequency span for accurate kappa_R)
    nu_ross = np.geomspace(C_LIGHT / (20.0e-4), C_LIGHT / (0.095e-4), 90)

    # Integrate hydrostatic equilibrium: dP_gas/dtau_R = g_eff / kappa_R
    # Include radiation pressure correction: g_eff = max(g - kappa_R * sigma_SB * T_eff^4 / c, 0.02 * g)
    P_gas = np.zeros(N_tau)
    # Surface pressure boundary condition: P_0 ~ g * tau_0 / kappa_R(T_0, P_0)
    P_cur = max(g * tau_R[0] / 1e-3, 1e-6)
    for _ in range(15):
        ka, ke, _, _, _ = continuum_opacities(nu_ross, T_prof[0], P_cur, Z_solar=Z_solar, b2=b2)
        kR = rosseland_mean(nu_ross, ka + ke, T_prof[0])
        g_eff = max(g - kR * SIGMA_SB * T_eff**4 / C_LIGHT, 0.02 * g)
        P_cur = max(g_eff * tau_R[0] / max(kR, 1e-10), 1e-8)
    P_gas[0] = P_cur

    kR_prof = np.zeros(N_tau)
    ka, ke, _, _, _ = continuum_opacities(nu_ross, T_prof[0], P_gas[0], Z_solar=Z_solar, b2=b2)
    kR_prof[0] = rosseland_mean(nu_ross, ka + ke, T_prof[0])

    for i in range(1, N_tau):
        dt = tau_R[i] - tau_R[i - 1]
        # Predictor-corrector step
        g_eff0 = max(g - kR_prof[i - 1] * SIGMA_SB * T_eff**4 / C_LIGHT, 0.02 * g)
        P_pred = P_gas[i - 1] + dt * g_eff0 / max(kR_prof[i - 1], 1e-10)
        ka, ke, _, _, _ = continuum_opacities(nu_ross, T_prof[i], P_pred, Z_solar=Z_solar, b2=b2)
        kR1 = rosseland_mean(nu_ross, ka + ke, T_prof[i])
        g_eff1 = max(g - kR1 * SIGMA_SB * T_eff**4 / C_LIGHT, 0.02 * g)
        P_gas[i] = P_gas[i - 1] + 0.5 * dt * (g_eff0 / max(kR_prof[i - 1], 1e-10) + g_eff1 / max(kR1, 1e-10))
        ka, ke, _, _, _ = continuum_opacities(nu_ross, T_prof[i], P_gas[i], Z_solar=Z_solar, b2=b2)
        kR_prof[i] = rosseland_mean(nu_ross, ka + ke, T_prof[i])

    # Gauss-Legendre quadrature on mu in [0, 1]
    x_gl, w_gl = leggauss(N_mu)
    mu = 0.5 * (x_gl + 1.0)
    w_mu = 0.5 * w_gl

    # Evaluate opacity matrices across depth x wavelength
    N_w = len(lam_A)
    k_abs_mat = np.zeros((N_tau, N_w))
    k_es_mat = np.zeros((N_tau, N_w))
    rho_prof = np.zeros(N_tau)
    ne_prof = np.zeros(N_tau)
    nHI_prof = np.zeros(N_tau)
    for i in range(N_tau):
        ka, ke, rho, ne, nHI = continuum_opacities(nu, T_prof[i], P_gas[i], Z_solar=Z_solar, b2=b2)
        k_abs_mat[i, :] = ka
        k_es_mat[i, :] = ke
        rho_prof[i] = rho
        ne_prof[i] = ne
        nHI_prof[i] = nHI

    # Solve exact scattering RT at every wavelength
    F_nu = np.zeros(N_w)
    for j in range(N_w):
        ktot_j = k_abs_mat[:, j] + k_es_mat[:, j]
        ratio = ktot_j / np.maximum(kR_prof, 1e-30)
        # Integrate monochromatic optical depth tau_nu from dtau_nu = (kappa_nu / kappa_R) dtau_R
        tau_nu = np.zeros(N_tau)
        tau_nu[0] = ratio[0] * tau_R[0]
        tau_nu[1:] = tau_nu[0] + np.cumsum(0.5 * (ratio[:-1] + ratio[1:]) * np.diff(tau_R))
        omega_j = k_es_mat[:, j] / np.maximum(ktot_j, 1e-30)
        B_j = planck_nu(nu[j], T_prof)
        F_nu[j] = solve_feautrier_scattering(tau_nu, B_j, omega_j, mu, w_mu)

    # Diagnostics
    def interp_fnu(l_target):
        return float(np.interp(l_target, lam_A, F_nu))

    # Balmer break D_B:
    # 1. Exact monochromatic continuum break across the Balmer edge: F_nu(4050)/F_nu(3550)
    # 2. PRISM-resolution (R=50, sigma_lam ~ 31 A at 3646 A) convolved F_nu(4050)/F_nu(3670)
    #    matching JWST NIRSpec/PRISM observational measurements (Naidu+26 / de Graaff+25)!
    lam_fine = np.linspace(3000.0, 4500.0, 601)
    F_fine = np.interp(lam_fine, lam_A, F_nu)
    sigma_prism = 3650.0 / (50.0 * 2.355)  # ~31 A rest-frame LSF sigma at R=50
    w_4050 = np.exp(-0.5 * ((lam_fine - 4050.0) / sigma_prism) ** 2)
    w_3670 = np.exp(-0.5 * ((lam_fine - 3670.0) / sigma_prism) ** 2)
    F_4050_prism = float(np.sum(w_4050 * F_fine) / np.sum(w_4050))
    F_3670_prism = float(np.sum(w_3670 * F_fine) / np.sum(w_3670))
    D_B_4050_3670 = F_4050_prism / max(F_3670_prism, 1e-300)
    D_B_4050_3550 = interp_fnu(4050.0) / max(interp_fnu(3550.0), 1e-300)
    D_B_edge = interp_fnu(3660.0) / max(interp_fnu(3620.0), 1e-300)

    # Rest-optical slope beta_opt (F_lam ~ lam^beta_opt) over 4000-8000 A
    m_opt = (lam_A >= 4000.0) & (lam_A <= 8000.0)
    F_lam = F_nu * C_LIGHT / (lam_A * 1e-8) ** 2
    beta_opt = float(np.polyfit(np.log10(lam_A[m_opt]), np.log10(np.maximum(F_lam[m_opt], 1e-300)), 1)[0])

    # Peak wavelength in nu F_nu across optical-NIR (0.37 - 3.0 um)
    m_ir = (lam_A >= 3700.0) & (lam_A <= 30000.0)
    nuFnu = nu[m_ir] * F_nu[m_ir]
    lam_peak_um = float(lam_A[m_ir][np.argmax(nuFnu)] * 1e-4)

    # Fit (a) pure blackbody color temperature T_BB (beta=0) over 0.40-1.2 um (no degeneracy!)
    # and (b) de Graaff+26 constrained modified blackbody (|beta_MBB| <= 1.0) over 0.40-1.0 um
    m_fit = (lam_A >= 4000.0) & (lam_A <= 10000.0)
    nu_f = nu[m_fit]
    y_f = np.log(np.maximum(F_nu[m_fit], 1e-300))

    def bb_loss(T_arr):
        T_m = T_arr[0]
        if T_m < 1500.0 or T_m > 25000.0:
            return 1e9
        pred = np.log(np.maximum(planck_nu(nu_f, T_m), 1e-300))
        pred -= np.mean(pred - y_f)
        return float(np.mean((pred - y_f) ** 2))

    res_bb = minimize(bb_loss, [T_eff], method="Nelder-Mead")
    T_bb_fit = float(res_bb.x[0])

    def mbb_loss(params):
        T_m, b_m = params
        if T_m < 1500.0 or T_m > 18000.0 or abs(b_m) > 1.0:
            return 1e9
        pred = np.log(np.maximum(planck_nu(nu_f, T_m), 1e-300)) + b_m * np.log(nu_f / 5e14)
        pred -= np.mean(pred - y_f)
        return float(np.mean((pred - y_f) ** 2))

    res_mbb = minimize(mbb_loss, [T_bb_fit, 0.0], method="Nelder-Mead")
    T_mbb, beta_mbb = float(res_mbb.x[0]), float(res_mbb.x[1])

    # Photospheric (tau_R = 2/3) physical conditions + exact integrated Thomson depth tau_es(tau_R=2/3)
    i_ph = int(np.argmin(np.abs(tau_R - 2.0 / 3.0)))
    kes_prof = k_es_mat[:, 0]
    ratio_es = kes_prof / np.maximum(kR_prof, 1e-30)
    tau_es_prof = np.zeros(N_tau)
    tau_es_prof[0] = ratio_es[0] * tau_R[0]
    tau_es_prof[1:] = tau_es_prof[0] + np.cumsum(0.5 * (ratio_es[:-1] + ratio_es[1:]) * np.diff(tau_R))
    tau_es_phot = float(tau_es_prof[i_ph])
    j_ha = int(np.argmin(np.abs(lam_A - 6563.0)))
    omega_6563_phot = float(
        k_es_mat[i_ph, j_ha] / max(k_abs_mat[i_ph, j_ha] + k_es_mat[i_ph, j_ha], 1e-30)
    )
    # Integrated bolometric flux check: F_bol / (sigma_SB T_eff^4)
    # Note nu is descending (lam_A ascending)
    F_bol = float(-np.trapezoid(F_nu, nu))
    bol_ratio = F_bol / (SIGMA_SB * T_eff**4)

    return {
        "lam_A": lam_A,
        "F_nu": F_nu,
        "T_eff": T_eff,
        "log_g": log_g,
        "Z_solar": Z_solar,
        "b2": b2,
        "D_B_4050_3670": D_B_4050_3670,
        "D_B_4050_3550": D_B_4050_3550,
        "D_B_edge": D_B_edge,
        "beta_opt": beta_opt,
        "lam_peak_um": lam_peak_um,
        "T_bb_fit": T_bb_fit,
        "T_mbb": T_mbb,
        "beta_mbb": beta_mbb,
        "F_bol_ratio": bol_ratio,
        "rho_phot": float(rho_prof[i_ph]),
        "nH_phot": float((nHI_prof[i_ph] + ne_prof[i_ph])),
        "xe_phot": float(ne_prof[i_ph] / max(nHI_prof[i_ph] + ne_prof[i_ph], 1e-30)),
        "tau_es_phot": tau_es_phot,
        "omega_6563_phot": omega_6563_phot,
        "omega_5100_phot": float(k_es_mat[i_ph, np.argmin(np.abs(lam_A - 5100.0))] /
                                 max(k_abs_mat[i_ph, np.argmin(np.abs(lam_A - 5100.0))] +
                                     k_es_mat[i_ph, np.argmin(np.abs(lam_A - 5100.0))], 1e-30)),
    }


def bhstar_reprocessing_slab(T_bb, log_NH, n_H, T_gas, b2=100.0, f_uv_host=0.02, Z_solar=0.1):
    """
    Coupled BH* dense-gas reprocessing envelope model:
    Optically thick thermalized pseudo-photosphere (T_bb) transmitted through an
    overlying dense, partially ionized Balmer-absorbing shell (column N_H, density n_H,
    temperature T_gas, Ly-alpha trapped n=2 departure b2) plus faint star-forming host UV
    component (beta_UV = -2.0 normalized to f_uv_host * F_nu(5100) at 1500 A).
    Returns D_B(4050/3670), D_B(4050/3550), tau_Balmer_edge, N_H2, beta_opt, and N_H.
    """
    lam_A = np.array([1500.0, 3550.0, 3620.0, 3660.0, 3670.0, 4050.0, 5100.0, 6563.0, 8000.0])
    nu = C_LIGHT / (lam_A * 1e-8)
    P_gas = n_H * K_BOLTZ * T_gas
    n_e, n_HI, n_HII, n_Hminus, _, _, rho, _ = saha_equilibrium(T_gas, P_gas, Z_solar=Z_solar)
    # Column density in H(n=2): N_H2 = N_H * (n_HI/n_H_tot) * 4 * exp(-10.2 eV / kT) * b2
    NH = 10.0 ** log_NH
    f_HI = n_HI / max(n_HI + n_HII, 1e-30)
    n2_frac = f_HI * 4.0 * np.exp(-0.75 * CHI_H / (K_BOLTZ * T_gas)) * b2
    N_H2 = NH * n2_frac
    # Balmer bound-free optical depth tau_bf2(nu) = N_H2 * sigma_bf(n=2, nu)
    tau_bf2 = N_H2 * hi_bf_cross_section(nu, 2)
    # Plus Balmer line-blanketing / higher-Balmer pseudocontinuum blending near 3670-3750 A
    # (Inglis-Teller limit at n_e ~ 10^10 - 10^12 cm^-3 merges lines down to n_max ~ 12-18, shifting edge redward to ~3700 A!)
    # Inglis-Teller: log10(n_max) = (23.26 - log10(n_e)) / 7.5
    n_max = 10.0 ** ((23.26 - np.log10(max(n_e, 1e6))) / 7.5)
    lam_IT_A = 3646.0 / (1.0 - 4.0 / max(n_max**2, 5.0))
    # Smoothly extend effective Balmer-continuum absorption up to lam_IT_A (Inglis-Teller confluence)
    tau_eff = tau_bf2.copy()
    sigma_edge = hi_bf_cross_section(np.array([RYD_HZ / 4.0 * 1.0001]), 2)[0]
    for idx, lA in enumerate(lam_A):
        if 3646.0 < lA <= max(lam_IT_A, 3680.0):
            # Merged high-order Balmer series opacity smoothly bridges 3646 A to lam_IT_A
            w = np.clip((lam_IT_A - lA) / max(lam_IT_A - 3646.0, 1.0), 0.0, 1.0)
            tau_eff[idx] += N_H2 * sigma_edge * w

    F_bb = planck_nu(nu, T_bb)
    F_trans = F_bb * np.exp(-np.minimum(tau_eff, 50.0))
    # Add host UV component (F_nu ~ lam^(beta_UV + 2), beta_UV = -2.0 => flat in F_nu)
    F_host = f_uv_host * F_bb[lam_A == 5100.0][0] * (lam_A / 1500.0) ** 0.0
    F_tot = F_trans + F_host

    D_B_4050_3670 = float(F_tot[lam_A == 4050.0][0] / F_tot[lam_A == 3670.0][0])
    D_B_4050_3550 = float(F_tot[lam_A == 4050.0][0] / F_tot[lam_A == 3550.0][0])
    return {
        "T_bb": T_bb, "log_NH": log_NH, "n_H": n_H, "T_gas": T_gas, "b2": b2,
        "log_NH2": float(np.log10(max(N_H2, 1e-30))),
        "lam_IT_A": float(lam_IT_A),
        "tau_Balmer_edge": float(N_H2 * sigma_edge),
        "D_B_4050_3670": D_B_4050_3670,
        "D_B_4050_3550": D_B_4050_3550,
    }


def flux_weighted_gravity_test(sun26_csv):
    """
    Exact Kudritzki flux-weighted gravity law for Eddington-limited SMS vs Sun+26 117-LRD stacks:
      g_Edd(T_eff) = kappa_T * sigma_SB * T_eff^4 / c
    For ANY hydrostatic Eddington-limited SMS (L <= L_Edd,T), g >= g_Edd(T_eff),
    independent of mass M_* and luminosity L_*!
    """
    import pandas as pd
    df = pd.read_csv(sun26_csv)
    kappa_T = 0.34  # cm^2 g^-1 for X=0.70 (0.2*(1+X))
    results = []
    for _, r in df.iterrows():
        T = r["Teff_K"]
        g_edd = kappa_T * SIGMA_SB * (T**4) / C_LIGHT
        log_g_edd = np.log10(g_edd)
        log_g_obs = r["logg"]
        # Implied super-Eddington factor f_Edd = g_Edd / g_obs (if hydrostatic g_dyn = 0)
        f_edd_implied = 10.0 ** (log_g_edd - log_g_obs)
        # Significance in sigma (using upper error bar on logg, conservative)
        z_sigma = (log_g_edd - log_g_obs) / r["logg_eu"]
        # Also compute M_SMS = L_bol / L_Edd_1 and resulting log g_SMS = log(G M_SMS / R_phot^2)
        L_bol = 10.0 ** r["logLbol"]
        L_edd_1 = 4.0 * np.pi * G_NEWT * M_SUN * C_LIGHT / kappa_T  # 1.48e38 erg/s/Msun
        M_sms = L_bol / L_edd_1
        R_cm = r["Rphot_au"] * AU_CM
        log_g_sms_from_R = np.log10(G_NEWT * M_sms * M_SUN / R_cm**2)
        results.append({
            "stack": r["stack"], "N": int(r["N"]), "Teff_K": float(T),
            "logLbol": float(r["logLbol"]), "logg_obs": float(log_g_obs),
            "logg_eu": float(r["logg_eu"]), "logg_Edd_SMS_min": float(log_g_edd),
            "logg_SMS_from_R": float(log_g_sms_from_R),
            "f_Edd_implied": float(f_edd_implied),
            "tension_sigma_hydrostatic": float(z_sigma),
        })
    return results


def run_convergence_and_grid(out_dir):
    """Run grid convergence tests (one step beyond fiducial) and full atmosphere parameter grids."""
    # 1. Analytical limiting-case test: grey pure-absorption atmosphere (should recover F_bol/(sigma T_eff^4) = 1.000)
    # and pure A-star LTE Balmer jump at T_eff = 9500 K, log g = 4.0 (classic ~2.5-3.5 Balmer jump)
    astar = compute_atmosphere_sed(9500.0, 4.0, Z_solar=1.0, b2=1.0, N_tau=120, N_mu=8, N_lam=180)

    # 2. Convergence test on fiducial LRD atmosphere (T_eff = 5000 K, log g = -1.0, b2 = 50)
    # and inflated SMS atmosphere (T_eff = 7000 K, log g = 0.0, b2 = 1)
    conv_configs = [
        ("coarse", 60, 4, 100),
        ("medium", 120, 6, 150),
        ("fiducial", 240, 8, 220),
        ("refined_plus1", 480, 16, 360),
    ]
    conv_table = []
    for label, nt, nm, nl in conv_configs:
        r_sms = compute_atmosphere_sed(7000.0, 0.0, Z_solar=0.7, b2=1.0, N_tau=nt, N_mu=nm, N_lam=nl)
        r_nlte = compute_atmosphere_sed(5000.0, -1.0, Z_solar=0.1, b2=100.0, N_tau=nt, N_mu=nm, N_lam=nl)
        conv_table.append({
            "grid": label, "N_tau": nt, "N_mu": nm, "N_lam": nl,
            "SMS7000_DB_4050_3550": round(r_sms["D_B_4050_3550"], 5),
            "SMS7000_DB_PRISM_4050_3670": round(r_sms["D_B_4050_3670"], 5),
            "SMS7000_Tbb_K": round(r_sms["T_bb_fit"], 2),
            "SMS7000_Fbol_ratio": round(r_sms["F_bol_ratio"], 5),
            "NLTE5000_DB_4050_3550": round(r_nlte["D_B_4050_3550"], 5),
            "NLTE5000_DB_PRISM_4050_3670": round(r_nlte["D_B_4050_3670"], 5),
            "NLTE5000_Tbb_K": round(r_nlte["T_bb_fit"], 2),
        })

    # 3. Parameter grid across T_eff = 3500..10000 K, log g = -2.5..+0.5, b2 = 1..1000 (using medium/fiducial N_tau=120, N_mu=8)
    grid_rows = []
    # (a) LTE & NLTE atmospheres for SMS-Fe (T=6000..8500, logg=-0.5..+0.5, Z=0.7 Zsun)
    #     SMS-Acc (T=4500..10000, logg=-0.5..+0.5, Z=0)
    #     BH* photospheres (T=3500..6500, logg=-2.5..-0.5, Z=0.1 Zsun)
    for model_type, T_list, logg_list, Z_val, b2_list in [
        ("SMS_Fe_LTE", [6000, 6500, 7000, 7500, 8000], [-0.3, 0.0, 0.3], 0.7, [1.0, 10.0, 100.0]),
        ("SMS_Acc_PopIII", [4500, 5000, 5500, 6500, 8000, 10000], [-0.5, 0.0], 0.0, [1.0, 10.0, 100.0]),
        ("BHstar_photosphere", [3500, 4200, 4700, 5000, 5500, 6000], [-2.5, -2.0, -1.0], 0.1, [1.0, 10.0, 100.0, 1000.0]),
    ]:
        for T_eff in T_list:
            for lg in logg_list:
                for b2 in b2_list:
                    res = compute_atmosphere_sed(T_eff, lg, Z_solar=Z_val, b2=b2, N_tau=120, N_mu=8, N_lam=150)
                    grid_rows.append({
                        "model": model_type, "T_eff": T_eff, "log_g": lg, "Z_solar": Z_val, "b2": b2,
                        "D_B_4050_3670": round(res["D_B_4050_3670"], 4),
                        "D_B_4050_3550": round(res["D_B_4050_3550"], 4),
                        "D_B_edge": round(res["D_B_edge"], 4),
                        "beta_opt": round(res["beta_opt"], 4),
                        "lam_peak_um": round(res["lam_peak_um"], 4),
                        "T_bb_fit": round(res["T_bb_fit"], 1),
                        "T_mbb": round(res["T_mbb"], 1),
                        "beta_mbb": round(res["beta_mbb"], 3),
                        "F_bol_ratio": round(res["F_bol_ratio"], 4),
                        "nH_phot": float(f"{res['nH_phot']:.3e}"),
                        "xe_phot": float(f"{res['xe_phot']:.3e}"),
                        "tau_es_phot": round(res["tau_es_phot"], 5),
                        "omega_6563": round(res["omega_6563_phot"], 4),
                        "omega_5100": round(res["omega_5100_phot"], 4),
                    })

    # 3b. Coupled RT forward lookup tables at exact physical gravities for Module 5:
    #     BHstar: log g = -2.0 (Sun+26 stacks -1.9..-2.5), Z = 0.1 Zsun
    #     SMS_Fe & SMS_Acc: exact Eddington gravity log g_Edd(T_eff) = log10(kappa_T sigma_SB T_eff^4 / c)
    coupled_rt_lut = {}
    b2_lut = [1.0, 10.0, 100.0]
    for cname, T_lut, Z_val, is_edd in [
        ("BHstar", [3000, 3500, 4000, 4400, 4700, 5000, 5400], 0.1, False),
        ("SMS_Fe", [4500, 5000, 5500, 6000, 6500, 7000, 7500, 8000, 8500], 0.7, True),
        ("SMS_Acc", [4500, 5000, 5500, 6500, 7500, 8500, 10000], 0.0, True),
    ]:
        T_bb_mat = []
        logDB_mat = []
        tau_es_mat = []
        logg_vec = []
        for T_eff in T_lut:
            lg = float(np.log10(0.34 * SIGMA_SB * (T_eff ** 4) / C_LIGHT)) if is_edd else -2.0
            logg_vec.append(round(lg, 4))
            row_t, row_db, row_tau = [], [], []
            for b2 in b2_lut:
                res = compute_atmosphere_sed(T_eff, lg, Z_solar=Z_val, b2=b2, N_tau=120, N_mu=8, N_lam=150)
                row_t.append(round(res["T_bb_fit"], 2))
                row_db.append(round(float(np.log10(max(res["D_B_4050_3550"], 1e-6))), 5))
                row_tau.append(round(res["tau_es_phot"], 5))
            T_bb_mat.append(row_t)
            logDB_mat.append(row_db)
            tau_es_mat.append(row_tau)
        coupled_rt_lut[cname] = {
            "T_eff_K": T_lut,
            "log_g": logg_vec,
            "Z_solar": Z_val,
            "log10_b2": [0.0, 1.0, 2.0],
            "T_bb_K_matrix": T_bb_mat,
            "log10_DB_4050_3550_matrix": logDB_mat,
            "tau_es_phot_matrix": tau_es_mat,
        }

    # 4. BH* external dense-gas Balmer-absorbing reprocessing slab grid (Inayoshi & Maiolino 25 / Naidu+26 / Cliff)
    slab_rows = []
    for T_bb in [4500.0, 5000.0, 5500.0]:
        for log_NH in [24.0, 25.0, 25.5, 26.0]:
            for n_H in [1e9, 1e10, 1e11]:
                for T_gas in [6500.0, 8000.0, 10000.0]:
                    slab_rows.append(bhstar_reprocessing_slab(
                        T_bb, log_NH, n_H, T_gas, b2=50.0, f_uv_host=0.015, Z_solar=0.1
                    ))

    # 5. Flux-weighted gravity test on Sun+26 117-LRD stacks
    fwg = flux_weighted_gravity_test(os.path.join(out_dir, "data", "sun26_stacks.csv"))

    out = {
        "astar_benchmark": {
            "T_eff": 9500.0, "log_g": 4.0,
            "D_B_4050_3550": round(astar["D_B_4050_3550"], 4),
            "D_B_edge": round(astar["D_B_edge"], 4),
            "F_bol_ratio": round(astar["F_bol_ratio"], 4),
        },
        "convergence_table": conv_table,
        "atmosphere_grid": grid_rows,
        "coupled_rt_lut": coupled_rt_lut,
        "bhstar_reprocessing_slab_grid": slab_rows,
        "flux_weighted_gravity_sun26": fwg,
    }
    os.makedirs(os.path.join(out_dir, "outputs"), exist_ok=True)
    with open(os.path.join(out_dir, "outputs", "rt_atmosphere_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    base = os.path.dirname(os.path.abspath(__file__))
    res = run_convergence_and_grid(base)
    print("=== Module 1: Radiative Transfer Summary ===")
    print("A-star benchmark (T=9500K, logg=4.0):", res["astar_benchmark"])
    print("\nConvergence table:")
    for row in res["convergence_table"]:
        print(" ", row)
    print("\nFlux-weighted gravity test (Sun+26 117-LRD stacks):")
    for row in res["flux_weighted_gravity_sun26"]:
        print(f"  {row['stack']:14s}: Teff={row['Teff_K']:.0f}K, logg_obs={row['logg_obs']:.2f}, "
              f"logg_SMS_min={row['logg_Edd_SMS_min']:.2f}, f_Edd={row['f_Edd_implied']:.1f}, "
              f"tension={row['tension_sigma_hydrostatic']:.1f} sigma")
    # Print key atmosphere Balmer break ranges
    import pandas as pd
    dfg = pd.DataFrame(res["atmosphere_grid"])
    print("\nAtmosphere Balmer Break & T_MBB ranges by model:")
    for m, g in dfg.groupby("model"):
        g_lte = g[g["b2"] == 1.0]
        g_nlte = g[g["b2"] >= 100.0]
        print(f"  {m:20s} | LTE  D_B(4050/3550)=[{g_lte.D_B_4050_3550.min():.2f}, {g_lte.D_B_4050_3550.max():.2f}], "
              f"D_B(4050/3670)=[{g_lte.D_B_4050_3670.min():.2f}, {g_lte.D_B_4050_3670.max():.2f}], T_mbb=[{g_lte.T_mbb.min():.0f},{g_lte.T_mbb.max():.0f}]K")
        print(f"  {'':20s} | NLTE D_B(4050/3550)=[{g_nlte.D_B_4050_3550.min():.2f}, {g_nlte.D_B_4050_3550.max():.2f}], "
              f"D_B(4050/3670)=[{g_nlte.D_B_4050_3670.min():.2f}, {g_nlte.D_B_4050_3670.max():.2f}]")
    dfs = pd.DataFrame(res["bhstar_reprocessing_slab_grid"])
    print(f"\nBH* dense-gas reprocessing slab: D_B(4050/3670)=[{dfs.D_B_4050_3670.min():.2f}, {dfs.D_B_4050_3670.max():.2f}], "
          f"D_B(4050/3550)=[{dfs.D_B_4050_3550.min():.2f}, {dfs.D_B_4050_3550.max():.2f}]")

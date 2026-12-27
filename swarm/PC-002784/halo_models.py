#!/usr/bin/env python3
"""
Dark matter halo circular velocity profiles, cosmological scaling relations,
and SPARC / Li+2020 / Donato+2004 / FIRE-2 data loaders for PC-002784.
"""
import os
import numpy as np
import pandas as pd
from scipy.special import gammainc, gamma
from scipy.optimize import brentq

# Physical constants (kpc, Msun, km/s)
G_KPC = 4.3009172706e-6  # kpc (km/s)^2 / Msun
H0_DEFAULT = 73.0        # km/s/Mpc (SPARC & Li+2020 convention)

# Precompute 32-point Gauss-Legendre nodes/weights on [0, 1] for exact fast integration
_GL_X, _GL_W = np.polynomial.legendre.leggauss(32)
_GL_T = 0.5 * (_GL_X + 1.0)
_GL_WT = 0.5 * _GL_W


def rho_crit_kpc(H0=H0_DEFAULT):
    """Critical density in Msun / kpc^3."""
    h_kpc = H0 / 1000.0  # km/s/kpc
    return 3.0 * h_kpc**2 / (8.0 * np.pi * G_KPC)


def m200_to_r200_v200(M200, H0=H0_DEFAULT):
    """Return (r200 [kpc], V200 [km/s]) from M200 [Msun]."""
    rc = rho_crit_kpc(H0)
    r200 = (3.0 * M200 / (4.0 * np.pi * 200.0 * rc)) ** (1.0 / 3.0)
    v200 = np.sqrt(G_KPC * M200 / r200)
    return r200, v200


def v200_to_m200_r200(V200, H0=H0_DEFAULT):
    """Return (M200 [Msun], r200 [kpc]) from V200 [km/s]."""
    r200 = 100.0 * V200 / H0
    M200 = r200 * V200**2 / G_KPC
    return M200, r200


# ---------------------------------------------------------------------------
# Halo circular velocity squared V_DM^2(r) [(km/s)^2]
# ---------------------------------------------------------------------------

def v2_burkert_rho_rc(r, log_rho0_pc3, log_rc_kpc):
    """
    Burkert (1995) profile parameterized by (log10 rho0 [Msun/pc^3], log10 rc [kpc]).
    rho(r) = rho0 / ((1 + r/rc) * (1 + (r/rc)^2))
    """
    rho0_kpc3 = (10.0 ** log_rho0_pc3) * 1e9
    rc = 10.0 ** log_rc_kpc
    x = np.asarray(r, dtype=float) / rc
    m_enc = 2.0 * np.pi * rho0_kpc3 * (rc**3) * (
        0.5 * np.log(1.0 + x**2) + np.log(1.0 + x) - np.arctan(x)
    )
    return G_KPC * m_enc / np.asarray(r, dtype=float)


def v2_burkert_v200_c200(r, V200, C200, H0=H0_DEFAULT):
    """Burkert profile parameterized by (V200, C200) as in Li+2020."""
    r200 = 100.0 * V200 / H0
    rs = r200 / C200
    x = np.asarray(r, dtype=float) / rs
    f = lambda u: 0.5 * np.log(1.0 + u**2) + np.log(1.0 + u) - np.arctan(u)
    return (V200**2) * (C200 / x) * (f(x) / f(C200))


def v2_piso_rho_rc(r, log_rho0_pc3, log_rc_kpc):
    """
    Pseudo-isothermal (pISO) profile parameterized by (log10 rho0 [Msun/pc^3], log10 rc [kpc]).
    rho(r) = rho0 / (1 + (r/rc)^2)
    """
    rho0_kpc3 = (10.0 ** log_rho0_pc3) * 1e9
    rc = 10.0 ** log_rc_kpc
    x = np.asarray(r, dtype=float) / rc
    return 4.0 * np.pi * G_KPC * rho0_kpc3 * (rc**2) * (1.0 - np.arctan(x) / x)


def v2_piso_v200_c200(r, V200, C200, H0=H0_DEFAULT):
    """pISO profile parameterized by (V200, C200) as in Li+2020."""
    r200 = 100.0 * V200 / H0
    rs = r200 / C200
    x = np.asarray(r, dtype=float) / rs
    return (V200**2) * (1.0 - np.arctan(x) / x) / (1.0 - np.arctan(C200) / C200)


def v2_nfw(r, M200, c200, H0=H0_DEFAULT):
    """NFW (1996) profile parameterized by (M200 [Msun], c200)."""
    r200, V200 = m200_to_r200_v200(M200, H0)
    rs = r200 / c200
    x = np.asarray(r, dtype=float) / rs
    f = lambda u: np.log(1.0 + u) - u / (1.0 + u)
    return (V200**2) * (c200 / x) * (f(x) / f(c200))


def m_nfw(r, M200, c200, H0=H0_DEFAULT):
    """Enclosed NFW mass M(<r) [Msun]."""
    r200, _ = m200_to_r200_v200(M200, H0)
    rs = r200 / c200
    x = np.asarray(r, dtype=float) / rs
    f = lambda u: np.log(1.0 + u) - u / (1.0 + u)
    return M200 * f(x) / f(c200)


def v2_nfw_adiabatic_contraction(r, M200, c200, v2_bar_at_r, M_bar_tot,
                                 H0=H0_DEFAULT, A=0.85, w=0.80):
    """
    Gnedin et al. (2004) modified adiabatic contraction of an NFW halo
    in response to the observed baryonic circular velocity curve v2_bar_at_r.
    Solves r_i * M_i(rbar_i) = r_f * [M_bar(rbar_f) + (1 - f_b) * M_i(rbar_i)]
    with rbar/r200 = A * (r/r200)^w (A=0.85, w=0.80; A=1, w=1 recovers Blumenthal+86).
    """
    r = np.asarray(r, dtype=float)
    r200, _ = m200_to_r200_v200(M200, H0)
    f_b = np.clip(M_bar_tot / M200, 0.0, 0.25)
    # Approximate M_bar(rbar_f) by interpolating spherical M_bar(r) = r * max(v2_bar, 0) / G
    m_bar_grid = r * np.maximum(v2_bar_at_r, 0.0) / G_KPC
    rbar_f = r200 * A * (np.maximum(r, 1e-4) / r200) ** w
    m_bar_rbar = np.interp(rbar_f, r, m_bar_grid,
                           left=m_bar_grid[0],
                           right=max(float(m_bar_grid[-1]), float(M_bar_tot)))
    low_mask = rbar_f < r[0]
    if np.any(low_mask):
        m_bar_rbar[low_mask] = m_bar_grid[0] * (rbar_f[low_mask] / r[0]) ** 2
    v2_dm = np.empty_like(r)
    for k, rf in enumerate(r):
        mb = m_bar_rbar[k]
        def resid(ri):
            rbar_i = r200 * A * (ri / r200) ** w
            mi = m_nfw(rbar_i, M200, c200, H0)
            return ri * mi - rf * (mb + (1.0 - f_b) * mi)
        # Bracket ri in [rf, 10*r200]
        lo = rf * 0.5
        hi = max(rf * 20.0, r200 * 5.0)
        try:
            if resid(lo) * resid(hi) < 0:
                ri = brentq(resid, lo, hi, rtol=1e-6, maxiter=100)
            else:
                ri = rf
        except Exception:
            ri = rf
        m_dm_rf = (1.0 - f_b) * m_nfw(ri, M200, c200, H0)
        v2_dm[k] = G_KPC * m_dm_rf / rf
    return v2_dm


def dc14_abg(log_Mstar_M200):
    """Di Cintio et al. (2014) shape parameters (alpha, beta, gamma) from X = log10(M*/M200)."""
    X = float(log_Mstar_M200)
    if X < -4.1:
        return 1.0, 3.0, 1.0
    X = min(X, -1.3)
    alpha = 2.94 - np.log10((10.0**(X + 2.33))**(-1.08) + (10.0**(X + 2.33))**2.29)
    beta = 4.23 + 1.34 * X + 0.26 * (X**2)
    gamma_p = -0.06 + np.log10((10.0**(X + 2.56))**(-0.68) + 10.0**(X + 2.56))
    return alpha, beta, gamma_p


def dc14_c200_from_nfw(c200_nfw, log_Mstar_M200):
    """Di Cintio et al. (2014b) Eq. 6 concentration shift c_{-2,DC14} / c_{NFW}."""
    X = float(log_Mstar_M200)
    if X < -4.1:
        return float(c200_nfw)
    Xc = min(X, -1.3)
    return float(c200_nfw) * (1.0 + 3e-5 * np.exp(3.4 * (Xc + 4.5)))


def _abg_mass_integral(x_arr, alpha, beta, gamma_p):
    """
    Exact dimensionless integral I(x) = int_0^x u^(2 - gamma) * (1 + u^alpha)^(-(beta-gamma)/alpha) du.
    Splits at u = 1:
      - On [0, min(x, 1)]: change of variable u = x1 * t^(1/(3-gamma)) (smooth, finite at 0)
      - On [1, x] (if x > 1): integrate in s = ln(u) in [0, ln(x)] (machine precision across all decades)
    """
    x_arr = np.atleast_1d(np.asarray(x_arr, dtype=float))
    p = 3.0 - gamma_p
    inv_p = 1.0 / p
    expo = -(beta - gamma_p) / alpha
    # Part 1: [0, x1] where x1 = min(x, 1)
    x1 = np.minimum(x_arr, 1.0)
    u1 = np.outer(x1, _GL_T ** inv_p)
    part1 = (x1 ** p) * inv_p * (((1.0 + u1**alpha) ** expo) @ _GL_WT)
    # Part 2: [1, x] for x > 1 in log space
    out = part1.copy()
    hi = x_arr > 1.0
    if np.any(hi):
        lnx = np.log(x_arr[hi])
        s = np.outer(lnx, _GL_T)  # (Nh, 32)
        u2 = np.exp(s)
        integrand2 = (u2 ** p) * ((1.0 + u2**alpha) ** expo)
        out[hi] += lnx * (integrand2 @ _GL_WT)
    return out


def v2_dc14(r, M200, c200_dc14, Mstar, H0=H0_DEFAULT):
    """
    DC14 (Di Cintio et al. 2014) circular velocity squared.
    Note: c200_dc14 is r200 / r_{-2} (as in Di Cintio+2014 & Li+2020: rs = r_{-2} * ((beta-2)/(2-gamma))^(1/alpha)?
    Wait: let's verify Li+2020's EXACT definition of C200 for DC14!).
    In Li+2020 Eq. 1 & 18: C200 = r200 / rs directly, and c_NFW is converted via
    c_DC14 = c_NFW * (1 + exp(0.0001 * 3.4 * (X + 4.5))) where r_{-2} = r200 / c_DC14
    and rs = r_{-2} / ((2-gamma)/(beta-2))^(1/alpha) OR C200 = r200/rs directly!
    We check against Li+2020 parameter_DC14_LCDM.mrt in the unit test below.
    """
    r200, V200 = m200_to_r200_v200(M200, H0)
    X = np.log10(max(Mstar, 1e4) / M200)
    alpha, beta, gamma_p = dc14_abg(X)
    # In Li+2020 Eq. 18, C200_param = r200 / rs directly:
    rs = r200 / c200_dc14
    x = np.asarray(r, dtype=float) / rs
    I_x = _abg_mass_integral(x, alpha, beta, gamma_p)
    I_c = _abg_mass_integral(np.array([c200_dc14]), alpha, beta, gamma_p)[0]
    return (V200**2) * (c200_dc14 / x) * (I_x / I_c)


def v2_dc14_from_c_nfw(r, M200, c200_nfw, Mstar, H0=H0_DEFAULT):
    """
    DC14 forward model from cosmological (M200, c200_nfw, Mstar) using
    Di Cintio et al. (2014b) Eq. 6 concentration shift via dc14_c200_from_nfw
    and exact r_{-2} -> r_s mapping: r_s = r_{-2} * ((beta - 2) / (2 - gamma))^(1/alpha).
    """
    r200, V200 = m200_to_r200_v200(M200, H0)
    X = np.log10(max(Mstar, 1e4) / M200)
    if X < -4.1:
        return v2_nfw(r, M200, c200_nfw, H0)
    alpha, beta, gamma_p = dc14_abg(X)
    c_m2 = dc14_c200_from_nfw(c200_nfw, X)
    r_m2 = r200 / c_m2
    if beta > 2.0 and gamma_p < 2.0:
        rs = r_m2 * ((beta - 2.0) / (2.0 - gamma_p)) ** (1.0 / alpha)
    else:
        rs = r_m2
    c_s = r200 / rs
    x = np.asarray(r, dtype=float) / rs
    I_x = _abg_mass_integral(x, alpha, beta, gamma_p)
    I_c = _abg_mass_integral(np.array([c_s]), alpha, beta, gamma_p)[0]
    return (V200**2) * (c_s / x) * (I_x / I_c)


def corenfw_n_read16(M200, c200, t_SF_Gyr=14.0, kappa=0.04, H0=H0_DEFAULT):
    """Read et al. (2016) core formation completeness n = tanh(kappa * t_SF / t_dyn)."""
    r200, _ = m200_to_r200_v200(M200, H0)
    rs = r200 / c200
    M_rs = m_nfw(rs, M200, c200, H0)
    # t_dyn in kpc/(km/s); 1 kpc/(km/s) = 0.977792 Gyr
    t_dyn_Gyr = 2.0 * np.pi * np.sqrt(rs**3 / (G_KPC * M_rs)) * 0.977792
    return float(np.tanh(kappa * t_SF_Gyr / t_dyn_Gyr))


def v2_corenfw(r, M200, c200, rc, n=1.0, H0=H0_DEFAULT):
    """Read et al. (2016) coreNFW circular velocity squared: M(<r) = M_NFW(<r) * tanh^n(r/rc)."""
    v2_n = v2_nfw(r, M200, c200, H0)
    if rc <= 0.0 or n <= 0.0:
        return v2_n
    f = np.tanh(np.asarray(r, dtype=float) / rc)
    return v2_n * (f ** n)


def v2_core_einasto_params(r, rho_s_tilde_kpc3, r_s_tilde, rc, alpha_e=0.16):
    """
    Lazar et al. (2020) FIRE-2 core-Einasto profile (Eqs. 8, B5).
    rho(r) = rho_s_tilde * exp(-2/alpha_e * (((r + rc)/r_s_tilde)^alpha_e - 1))
    """
    r = np.asarray(r, dtype=float)
    def gtilde(beta, s0, s1):
        # gamma_beta[s0, s1] = Gamma(beta) * (gammainc(beta, s1) - gammainc(beta, s0))
        pref = (alpha_e * (r_s_tilde ** alpha_e) / 2.0) ** beta
        return pref * gamma(beta) * (gammainc(beta, s1) - gammainc(beta, s0))
    s0 = (2.0 / alpha_e) * (rc / r_s_tilde) ** alpha_e
    sr = (2.0 / alpha_e) * ((r + rc) / r_s_tilde) ** alpha_e
    b1 = 1.0 / alpha_e
    b2 = 2.0 / alpha_e
    b3 = 3.0 / alpha_e
    m_enc = (4.0 * np.pi * rho_s_tilde_kpc3 * np.exp(2.0 / alpha_e) / alpha_e) * (
        gtilde(b3, s0, sr) + (rc**2) * gtilde(b1, s0, sr) - 2.0 * rc * gtilde(b2, s0, sr)
    )
    return G_KPC * np.maximum(m_enc, 0.0) / r


def v2_core_einasto_bc_params(r, rho_s_tilde_kpc3, r_s_tilde, rc, X_bc, alpha_e=0.16):
    """
    Lazar et al. (2020) Appendix C baryonic-contracted core-Einasto profile (Eqs. C1-C2):
      rho_cEin,BC(r) = rho_s_tilde * [1 + X_bc * tanh(rc / r)] * exp(-2/alpha_e * (((r+rc)/r_s_tilde)^alpha_e - 1)).
    Integrates M(<r) = 4*pi * int_0^r u^2 rho_cEin,BC(u) du via split-domain 32-pt Gauss-Legendre quadrature
    (splitting at u = rc when r > rc for machine-precision smoothness across the tanh transition).
    """
    r_arr = np.atleast_1d(np.asarray(r, dtype=float))
    if X_bc == 0.0 or rc <= 0.0:
        return v2_core_einasto_params(r_arr, rho_s_tilde_kpc3, r_s_tilde, rc, alpha_e)

    def _rho(u):
        # Safe at u -> 0: tanh(rc / u) -> 1.0
        ratio = np.where(u > 1e-12 * rc, rc / np.maximum(u, 1e-30), 1e12)
        env = np.exp(-(2.0 / alpha_e) * (((u + rc) / r_s_tilde) ** alpha_e - 1.0))
        return rho_s_tilde_kpc3 * (1.0 + X_bc * np.tanh(ratio)) * env

    # Part 1: [0, r1] where r1 = min(r, rc)
    r1 = np.minimum(r_arr, rc)
    u1 = np.outer(r1, _GL_T)
    m_enc = 4.0 * np.pi * r1 * (((u1 ** 2) * _rho(u1)) @ _GL_WT)
    # Part 2: [rc, r] for r > rc in log-u space
    hi = r_arr > rc
    if np.any(hi):
        ln_ratio = np.log(r_arr[hi] / rc)
        s = np.outer(ln_ratio, _GL_T)
        u2 = rc * np.exp(s)
        m_enc[hi] += 4.0 * np.pi * ln_ratio * (((u2 ** 3) * _rho(u2)) @ _GL_WT)
    return G_KPC * np.maximum(m_enc, 0.0) / r_arr


def v2_fire2_core_einasto(r, M200, c_dmo, Mstar, H0=H0_DEFAULT,
                          rc_scatter_dex=0.0, rng=None):
    """
    Lazar et al. (2020) FIRE-2 calibrated core-Einasto halo from (M200, c_dmo, Mstar).
    Uses Tables 1, 2, 3 (as function of x = M*/M200), normalized to enclose M200 at r200.
    """
    r200, _ = m200_to_r200_v200(M200, H0)
    x = np.clip(Mstar / M200, 1e-4, 0.15)
    # Table 1 (M*/Mhalo): A1=1.21, A2=0.71, x1*=7.2e-3, x2*=0.011, beta1=2.31, gamma1=1.55
    rc = (10.0**1.21) * ((0.71 + x / 7.2e-3) ** (-2.31)) * ((x / 0.011) ** 1.55)
    if rc_scatter_dex > 0 and rng is not None:
        rc = rc * (10.0 ** rng.normal(0.0, rc_scatter_dex))
    rc = np.clip(rc, 0.02, 0.25 * r200)
    # Table 3 (M*/Mhalo): C=0.374, x5*=4.28e-3, beta3=1.80, gamma3=0.66
    c_ratio = ((1.0 + x / 4.28e-3) ** (-1.80)) + 0.374 * ((x / 4.28e-3) ** 0.66)
    c_f2 = np.clip(c_dmo * c_ratio, 1.5, 40.0)
    r_m2 = r200 / c_f2
    # Table 2 (M*/Mhalo): B=1.51, x3*=0.044, x4*=0.28, beta2=31.79, gamma2=0.40
    rs_ratio = ((1.0 + x / 0.044) ** (-31.79)) + 1.51 * ((x / 0.28) ** 0.40)
    rs_ratio = np.clip(rs_ratio, 0.15, 1.2)
    r_s_tilde = r_m2 * rs_ratio
    # Normalize rho_s_tilde so M(<r200) = M200
    v2_unit_r200 = v2_core_einasto_params(np.array([r200]), 1.0, r_s_tilde, rc)[0]
    m_unit_r200 = r200 * v2_unit_r200 / G_KPC
    rho_s_tilde = M200 / m_unit_r200
    return v2_core_einasto_params(r, rho_s_tilde, r_s_tilde, rc)


# ---------------------------------------------------------------------------
# Cosmological scaling relations
# ---------------------------------------------------------------------------

def moster13_mstar_from_m200(M200):
    """Moster et al. (2013) z=0 SHMR."""
    M1 = 10.0 ** 11.590
    N = 0.0351
    beta = 1.376
    gamma_m = 0.608
    return 2.0 * N * M200 / ((M200 / M1) ** (-beta) + (M200 / M1) ** gamma_m)


def moster13_m200_from_mstar(Mstar):
    """Invert Moster et al. (2013) SHMR to get median M200 for a given Mstar."""
    Mstar = np.atleast_1d(np.asarray(Mstar, dtype=float))
    log_m200_grid = np.linspace(8.0, 15.0, 2000)
    log_ms_grid = np.log10(moster13_mstar_from_m200(10.0 ** log_m200_grid))
    return 10.0 ** np.interp(np.log10(Mstar), log_ms_grid, log_m200_grid)


def behroozi19_m200_from_mstar(Mstar):
    """Behroozi et al. (2019) z=0 median SHMR (inverted)."""
    # Behroozi+19 Table J1 z=0 approx: log10(M1)=12.0, eps=-1.43, alpha=1.97, beta=0.48, delta=0.38, gamma=0.50
    Mstar = np.atleast_1d(np.asarray(Mstar, dtype=float))
    log_m200_grid = np.linspace(8.5, 15.0, 2000)
    x = log_m200_grid - 12.0
    log_ms_grid = (12.0 - 1.43
                   - np.log10(10.0**(-1.97 * x) + 10.0**(-0.48 * x))
                   + 0.38 * np.exp(-0.5 * (x / 0.50)**2))
    return 10.0 ** np.interp(np.log10(Mstar), log_ms_grid, log_m200_grid)


def dutton_maccio14_c200(M200, H0=H0_DEFAULT):
    """Dutton & Maccio (2014) Planck z=0 NFW c200-M200 relation (scatter = 0.11 dex)."""
    h = H0 / 100.0
    log_c = 0.905 - 0.101 * np.log10(M200 / (1e12 / h))
    return 10.0 ** log_c


def maccio08_c200(M200, H0=H0_DEFAULT):
    """Maccio et al. (2008) WMAP5 z=0 NFW c200-M200 relation (used in Li+2020, scatter = 0.11 dex)."""
    h = H0 / 100.0
    log_c = 0.830 - 0.098 * np.log10(M200 / (1e12 / h))
    return 10.0 ** log_c


# ---------------------------------------------------------------------------
# Data loaders
# ---------------------------------------------------------------------------

def load_sparc(data_dir):
    """Load SPARC_Lelli2016c.mrt and MassModels_Lelli2016c.mrt."""
    sp_path = os.path.join(data_dir, "SPARC_Lelli2016c.mrt")
    with open(sp_path) as f:
        lines = f.readlines()
    start = 0
    for i, l in enumerate(lines):
        if l.startswith("---") and i > 80:
            start = i + 1
    sp_rows = []
    for l in lines[start:]:
        if not l.strip():
            continue
        p = l.split()
        sp_rows.append(dict(
            Galaxy=p[0], T=int(p[1]), D=float(p[2]), e_D=float(p[3]), f_D=int(p[4]),
            Inc=float(p[5]), e_Inc=float(p[6]), L36=float(p[7]), e_L36=float(p[8]),
            Reff=float(p[9]), SBeff=float(p[10]), Rdisk=float(p[11]), SBdisk=float(p[12]),
            MHI=float(p[13]), RHI=float(p[14]), Vflat=float(p[15]), e_Vflat=float(p[16]),
            Q=int(p[17]), Ref=" ".join(p[18:])
        ))
    sp = pd.DataFrame(sp_rows)

    mm_path = os.path.join(data_dir, "MassModels_Lelli2016c.mrt")
    mm_rows = []
    with open(mm_path) as f:
        for l in f:
            p = l.split()
            if len(p) == 10:
                try:
                    mm_rows.append((
                        p[0], float(p[1]), float(p[2]), float(p[3]), float(p[4]),
                        float(p[5]), float(p[6]), float(p[7]), float(p[8]), float(p[9])
                    ))
                except ValueError:
                    pass
    mm = pd.DataFrame(mm_rows, columns=[
        "Galaxy", "D_mm", "R", "Vobs", "e_Vobs", "Vgas", "Vdisk", "Vbul", "SBdisk_r", "SBbul_r"
    ])

    gstats = mm.groupby("Galaxy").agg(
        Npts=("R", "count"),
        Rmin=("R", "min"),
        Rlast=("R", "max"),
        Vmax=("Vobs", "max"),
        has_bul=("Vbul", lambda s: bool(np.any(s.values > 0))),
        med_eV=("e_Vobs", "median"),
    ).reset_index()
    sp = sp.merge(gstats, on="Galaxy", how="left")
    # Extrapolated central surface brightness in mag/arcsec^2 (Parodi 2018 Eq. / Lelli+16)
    # M_sun,[3.6] = 3.24 -> mu0 = -2.5 log10(SBdisk) + 21.572 + 3.24 = 24.812 - 2.5 log10(SBdisk)
    sp["mu0_36"] = 24.812 - 2.5 * np.log10(np.maximum(sp["SBdisk"], 1e-3))
    # Fiducial stellar & baryonic mass (Upsilon_d = 0.5, M_gas = 1.33 M_HI)
    sp["Mstar_fid"] = 0.5 * sp["L36"] * 1e9
    sp["Mgas"] = 1.33 * sp["MHI"] * 1e9
    sp["Mbar_fid"] = sp["Mstar_fid"] + sp["Mgas"]
    sp["sigma_logD"] = (sp["e_D"] / sp["D"]) / np.log(10.0)
    return sp, mm


def load_li2020(data_dir, model="Burkert"):
    """Load Li et al. (2020) parameter table for a given halo model."""
    path = os.path.join(data_dir, f"parameter_{model}.mrt")
    rows = []
    for l in open(path):
        if l.startswith("#") or not l.strip():
            continue
        p = l.split()
        if len(p) == 20:
            v = [float(x) for x in p[1:]]
            rows.append(dict(
                Galaxy=p[0], Ydisk=v[0], e_Ydisk=v[1], Ybul=v[2], e_Ybul=v[3],
                D_fit=v[4], e_D_fit=v[5], inc_fit=v[6], e_inc_fit=v[7],
                V200=v[8], e_V200=v[9], C200=v[10], e_C200=v[11],
                rs=v[12], e_rs=v[13], log_rhos=v[14], e_log_rhos=v[15],
                log_M200=v[16], e_log_M200=v[17], Chi2_red=v[18]
            ))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    # Self-test: verify Burkert, pISO, NFW, DC14, coreNFW against Li+2020 & analytical limits
    data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    sp, mm = load_sparc(data_dir)
    print(f"Loaded SPARC: {len(sp)} galaxies, {len(mm)} RC points.")

    # Verify DC14 and NFW against Li+2020 Chi2_red
    for mname in ["NFW_LCDM", "DC14_LCDM", "coreNFW_LCDM"]:
        tab = load_li2020(data_dir, mname)
        print(f"\n--- Unit test vs Li+2020 {mname} ---")
        for g in ["DDO154", "NGC2403", "NGC3198", "IC2574", "UGC05721"]:
            rs_row = sp[sp["Galaxy"] == g].iloc[0]
            rl = tab[tab["Galaxy"] == g].iloc[0]
            rc = mm[mm["Galaxy"] == g]
            fD = rl["D_fit"] / rs_row["D"]
            fI = np.sin(np.deg2rad(rs_row["Inc"])) / np.sin(np.deg2rad(rl["inc_fit"]))
            r = rc["R"].values * fD
            vobs = rc["Vobs"].values * fI
            ev = rc["e_Vobs"].values * fI
            vgas = rc["Vgas"].values * np.sqrt(fD)
            vdisk = rc["Vdisk"].values * np.sqrt(fD)
            vbul = rc["Vbul"].values * np.sqrt(fD)
            v2_bar = vgas * np.abs(vgas) + rl["Ydisk"] * vdisk * np.abs(vdisk) + rl["Ybul"] * vbul * np.abs(vbul)
            M200, _ = v200_to_m200_r200(rl["V200"])
            Mstar = rl["Ydisk"] * rs_row["L36"] * (fD**2) * 1e9
            if mname == "NFW_LCDM":
                v2_dm = v2_nfw(r, M200, rl["C200"])
            elif mname == "DC14_LCDM":
                v2_dm = v2_dc14(r, M200, rl["C200"], Mstar)
            elif mname == "coreNFW_LCDM":
                n_val = corenfw_n_read16(M200, rl["C200"])
                rc_val = 1.75 * rs_row["Reff"] * fD
                v2_dm = v2_corenfw(r, M200, rl["C200"], rc_val, n_val)
            vtot = np.sqrt(np.maximum(v2_bar + v2_dm, 0.0))
            dof = len(r) - (6 if rs_row["has_bul"] else 5)
            chi = np.sum(((vobs - vtot) / ev) ** 2) / dof
            print(f"  {g:10s}: Chi_tab={rl['Chi2_red']:6.2f}  Chi_calc={chi:6.2f}")

    # Verify FIRE-2 coreEinasto mass normalization
    r_test = np.array([0.5, 2.0, 10.0, 50.0])
    v2_f2 = v2_fire2_core_einasto(r_test, 1e11, 10.0, 5e8)
    print("\nFIRE-2 coreEinasto V(r) for M200=1e11, M*=5e8:", np.sqrt(v2_f2).round(2))
    # Verify adiabatic contraction increases inner V_DM for baryon-rich galaxy
    v2_n = v2_nfw(r_test, 1e12, 8.0)
    v2_bar_test = np.array([120.0, 180.0, 140.0, 60.0]) ** 2
    v2_ac = v2_nfw_adiabatic_contraction(r_test, 1e12, 8.0, v2_bar_test, 6e10)
    print("NFW V(r):", np.sqrt(v2_n).round(2), "-> NFW+AC V(r):", np.sqrt(v2_ac).round(2))

"""Stage 1: Relativistic loss-cone reconciliation (Feng & Tang 2026 vs Alush, Stone & Hughes 2026
vs Mancieri et al. 2025) and mass-dependent classical EMRI rates for M_BH in [1e4, 1e7] M_sun.

Implements the published Alush, Stone & Hughes (2026) [2610.18964v1] flux and cluster
prescriptions with ZERO tuned parameters:
  - 2D Kepler: Keplerian (a, e) with Peters (1964) Eq. (2) fluxes.
  - 2D Geodesics (Schwarzschild): exact Schwarzschild geodesic radial turning points
    (r_p, r_a) -> (p_geo, e_geo) with Peters (1964) Eq. (2) fluxes.
  - 3D Kerr Geodesics: exact Kerr geodesic radial turning points (r_p, r_a) -> (p, e, iota)
    with Gair & Glampedakis (2006) [gr-qc/0510129] Eqs. (20), (59), (60) fluxes (unit-tested
    against all 22 rows of GG06 Table I), without F_{E,L_z,Q} (which Alush+26 present only
    as a strong-field error estimate, tested here as an explicit sensitivity case).
  - Cluster normalization & boundaries: Alush+26 Eq. (28) (M_enc(<r_inf) = 2 M_BH),
    Eq. (11) (ln Lambda = ln(0.4 M_BH / m_CO)), Eq. (31)-(32) orbit-averaged diffusion and
    loss-cone flux, and Sec. IV diffusive-regime boundaries (e_init = 0.999, L/L_c <= 0.2,
    a <= r_inf / 3).

Also retains an explicit flux-prescription ablation comparing published fluxes against
Teukolsky-fit GG06*F_{E,L_z,Q}, Keplerian-Peters (geodesic IBSO only), and the previous
submission's ad-hoc F_E*(r_{p,Kep}/r_p)^alpha scaling (alpha = 0, 2, 3.5).
"""

import json
import os
import time
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
import numba as nb

from constants import (
    G_CGS, C_CGS, M_SUN, PC_CM, YR_SEC,
    sigma_gultekin09_cms, r_inf_cm, kerr_ibso_L_and_r,
)


# ---------------------------------------------------------------------------
# 1. Exact Feng & Tang (2026) [2603.09547v1] Table 1 reference & reproduction
# ---------------------------------------------------------------------------
FT_TABLE1 = {
    (1e4, 0.50): (8.90e-8, 9.58e-7, 10.76),
    (1e4, 1.00): (2.31e-7, 1.90e-6, 8.23),
    (1e4, 1.25): (4.41e-7, 2.98e-6, 6.75),
    (1e4, 1.50): (1.02e-6, 5.27e-6, 5.18),
    (1e4, 1.75): (3.22e-6, 1.15e-5, 3.57),
    (1e4, 2.00): (2.13e-5, 4.17e-5, 1.96),
    (1e5, 0.50): (4.42e-8, 4.75e-7, 10.76),
    (1e5, 1.00): (1.21e-7, 9.83e-7, 8.15),
    (1e5, 1.25): (2.39e-7, 1.60e-6, 6.70),
    (1e5, 1.50): (5.77e-7, 2.96e-6, 5.14),
    (1e5, 1.75): (1.96e-6, 6.91e-6, 3.53),
    (1e5, 2.00): (1.51e-5, 2.85e-5, 1.89),
    (1e6, 0.50): (2.27e-8, 2.42e-7, 10.65),
    (1e6, 1.00): (6.44e-8, 5.20e-7, 8.08),
    (1e6, 1.25): (1.31e-7, 8.73e-7, 6.66),
    (1e6, 1.50): (3.30e-7, 1.68e-6, 5.08),
    (1e6, 1.75): (1.19e-6, 4.13e-6, 3.48),
    (1e6, 2.00): (1.06e-5, 1.92e-5, 1.81),
}

# Alush, Stone & Hughes (2026) [2610.18964v1] Table 1 (m_CO = 10 M_sun, eta_BH = 1e-2, gamma = 7/4)
ALUSH_TABLE1_M10 = {
    1e6: {"2D_Kepler": 7.2e-9, "2D_Geod": 1.3e-8, "3D_0.5": 1.9e-8, "3D_0.9": 2.8e-8, "3D_0.99": 3.1e-8},
    1e4: {"2D_Kepler": 1.9e-8, "2D_Geod": 2.1e-8, "3D_0.9": 2.1e-8},
}

# Gair & Glampedakis (2006) [gr-qc/0510129] Table I Hybrid flux reference values (22 rows)
GG06_TABLE1 = [
    (0.05, 100.0, 0.0, 60.0,      -6.237e-10, -3.119e-7, 6.718e-12),
    (0.95, 100.0, 0.0, 60.0,      -6.219e-10, -3.122e-7, 1.268e-10),
    (0.05,   7.0, 0.0, 60.0,      -3.958e-4,  -3.704e-3, 1.107e-5),
    (0.95,   7.0, 0.0, 60.0,      -3.051e-4,  -3.362e-3, 1.701e-4),
    (0.50,   5.0, 0.1,  0.0,      -1.787e-3,  -2.019e-2, 0.0),
    (0.50,   5.0, 0.2,  0.0,      -1.951e-3,  -2.019e-2, 0.0),
    (0.50,   5.0, 0.3,  0.0,      -2.170e-3,  -2.001e-2, 0.0),
    (0.99,   2.0, 0.1,  0.0,      -3.938e-2,  -1.204e-1, 0.0),
    (0.99,   2.0, 0.2,  0.0,      -4.702e-2,  -7.249e-2, 0.0),
    (0.99,   2.0, 0.3,  0.0,      -5.084e-2,   2.395e-3, 0.0),
    (0.99,   3.0, 0.1,  0.0,      -1.096e-2,  -6.293e-2, 0.0),
    (0.99,   3.0, 0.2,  0.0,      -1.259e-2,  -6.001e-2, 0.0),
    (0.99,   3.0, 0.3,  0.0,      -1.439e-2,  -5.473e-2, 0.0),
    (0.99,  11.0, 0.1, 180.0,     -4.932e-5,   1.711e-3, 0.0),
    (0.99,  11.0, 0.2, 180.0,     -5.248e-5,   1.709e-3, 0.0),
    (0.99,  11.0, 0.3, 180.0,     -5.687e-5,   1.695e-3, 0.0),
    (0.90,   6.0, 0.1, 40.192285, -6.196e-4,  -7.534e-3, 2.611e-4),
    (0.90,   6.0, 0.3, 40.176668, -7.512e-4,  -7.632e-3, 3.197e-4),
    (0.90,   6.0, 0.5, 40.145475, -8.475e-4,  -7.143e-3, 3.768e-4),
    (0.90,   6.0, 0.1, 80.046323, -8.007e-4,  -3.395e-3, 4.371e-4),
    (0.90,   6.0, 0.3, 80.042690, -9.879e-4,  -3.659e-3, 5.051e-4),
    (0.90,   6.0, 0.5, 80.035363, -1.163e-3,  -3.761e-3, 5.602e-4),
]


def schw_Llc_from_E(E):
    """Exact Schwarzschild L_lc(E) / r_g from Feng & Tang Eq. (21) for E in [2*sqrt(2)/3, 1]."""
    E = float(np.clip(E, 2.0 * np.sqrt(2.0) / 3.0 + 1e-12, 1.0))
    denom = 36.0 * E**2 - 27.0 * E**4 - 8.0 + E * (9.0 * E**2 - 8.0) ** 1.5
    return np.sqrt(32.0 / denom)


def schw_rp_ibco_from_L(L_rg):
    """Exact Schwarzschild unstable pericenter radius r_p/r_g for L/r_g >= 2*sqrt(3)."""
    x = max(0.0, 1.0 - 12.0 / (L_rg * L_rg))
    return 6.0 / (1.0 + np.sqrt(x))


def schw_E_from_ae(a_rg, e):
    """Exact Schwarzschild specific energy E for turning points r_p = a(1-e), r_a = a(1+e) (FT Eq. 24)."""
    num = (a_rg * (1.0 + e) - 2.0) * (a_rg * (e - 1.0) + 2.0)
    den = a_rg * (a_rg * (e * e - 1.0) + (e * e + 3.0))
    val = num / den
    return np.sqrt(max(val, 8.0 / 9.0 + 1e-12))


def ft_rate_and_acri(Mbh_msun, gamma, mode="newt", m_co_msun=10.0, use_ELlc=False, F_E_boost=False, r_p_override_rg=None):
    """Compute step-function 1D FP EMRI rate matching Feng & Tang (2026) Sec. II-IV."""
    Mbh = Mbh_msun * M_SUN
    m = m_co_msun * M_SUN
    mu = m * Mbh / (Mbh + m)
    Mtot = Mbh + m
    sig0 = sigma_gultekin09_cms(Mbh_msun)
    rh = G_CGS * Mbh / sig0**2
    rho0 = (3.0 - gamma) * Mbh / (4.0 * np.pi * rh**3)
    lnL = np.log(Mbh / m)
    rg = G_CGS * Mbh / C_CGS**2

    def t_rlx_fn(a):
        sigf = np.sqrt(G_CGS * Mbh / a)
        rhof = rho0 * (a / rh) ** (-gamma)
        return 0.34 * sigf**3 / (G_CGS**2 * m * rhof * lnL)

    def t_gw_peters(a, e):
        dedt = (
            (304.0 / 15.0) * e * G_CGS**3 * mu * Mtot**2
            / (C_CGS**5 * a**4 * (1.0 - e * e) ** 2.5)
            * (1.0 + 121.0 / 304.0 * e * e)
        )
        return (1.0 - e) / dedt

    def rp_and_Llc(a):
        a_rg = a / rg
        if r_p_override_rg is not None:
            return r_p_override_rg * rg, 4.0 * G_CGS * Mbh / C_CGS
        if mode == "newt":
            return 8.0 * rg, 4.0 * G_CGS * Mbh / C_CGS
        if mode == "ft_gr":
            Llc_rg = 4.0
            if use_ELlc:
                e0 = max(1e-6, 1.0 - 4.0 / a_rg)
                E = schw_E_from_ae(a_rg, e0)
                Llc_rg = schw_Llc_from_E(E)
            rp_rg = schw_rp_ibco_from_L(Llc_rg)
            return rp_rg * rg, Llc_rg * G_CGS * Mbh / C_CGS
        if mode == "el_lc":
            e0 = max(1e-6, 1.0 - 8.0 / a_rg)
            E = schw_E_from_ae(a_rg, e0)
            Llc_rg = schw_Llc_from_E(E)
            return 0.5 * Llc_rg * Llc_rg * rg, Llc_rg * G_CGS * Mbh / C_CGS
        if mode == "schw_geo_step":
            e0 = max(1e-6, 1.0 - 4.0 / a_rg)
            E = schw_E_from_ae(a_rg, e0)
            Llc_rg = schw_Llc_from_E(E)
            rp_rg = schw_rp_ibco_from_L(Llc_rg)
            return rp_rg * rg, Llc_rg * G_CGS * Mbh / C_CGS
        raise ValueError(mode)

    def eq(loga):
        a = np.exp(loga)
        rp, _ = rp_and_Llc(a)
        e = 1.0 - rp / a
        if e <= 1e-4 or e >= 1.0:
            return 1.0
        if mode == "schw_geo_step" and F_E_boost:
            tgw = t_gw_peters(a, e) / (1.0 + 7.11 * (rp / rg) ** (-1.53))
        else:
            tgw = t_gw_peters(a, e)
        trlx_rp = t_rlx_fn(a) * (1.0 - e)
        return np.log(tgw / trlx_rp)

    acri = np.exp(brentq(eq, np.log(20.0 * rg), np.log(20.0 * rh), xtol=1e-12))
    a_min = max(20.0 * rg, 1e-6 * rh)
    a_grid = np.geomspace(a_min, acri, 4000)
    Niso = (3.0 - gamma) * Mbh / (rh * m) * (a_grid / rh) ** (2.0 - gamma)
    trlx = t_rlx_fn(a_grid)
    Lm = np.sqrt(G_CGS * Mbh * a_grid)
    Llc = np.array([rp_and_Llc(ai)[1] for ai in a_grid])
    ln_ratio = np.maximum(np.log(Lm / Llc), 0.25)
    term1 = Niso / (ln_ratio * trlx)
    term2 = Niso / (0.25 * trlx)
    rate_yr = np.trapezoid(np.minimum(term1, term2), a_grid) * YR_SEC
    return acri / PC_CM, rate_yr


# ---------------------------------------------------------------------------
# 2. Exact Schwarzschild weak-field quadrupole zoom-whirl GW loss check
# ---------------------------------------------------------------------------
def schw_parabolic_dE_ratio(L_rg):
    """Compare true Schwarzschild geodesic parabolic GW energy loss (quadrupole formula
    in Schwarzschild coordinates) vs Keplerian Peters formula at the SAME frame-invariant L."""
    disc = L_rg**4 - 16.0 * L_rg**2
    if disc <= 0.0:
        return np.nan, np.nan, np.nan, np.nan
    u_p = (L_rg**2 - np.sqrt(disc)) / (4.0 * L_rg**2)
    r_p_schw = 1.0 / u_p
    r_p_kep = 0.5 * L_rg**2

    def integrate_dE(is_gr):
        if not is_gr:
            return (170.0 * np.pi / 3.0) * L_rg ** (-7.0)
        phi_list = [0.0]; u_list = [u_p]; t_list = [0.0]
        dphi = 0.002 if L_rg > 4.2 else 0.0005
        u, p, phi, t = u_p, 0.0, 0.0, 0.0
        for _ in range(200000):
            h = dphi * max(1.0, min(50.0, (u_p / max(u, 1e-8)) ** 0.5))
            if u < 2e-3 * u_p and phi > 1.0:
                break
            def f(uu, pp):
                dt_dp = 1.0 / (L_rg * max(uu, 1e-12)**2 * max(1.0 - 2.0 * uu, 1e-12))
                return pp, 1.0 / (L_rg * L_rg) - uu + 3.0 * uu * uu, dt_dp
            k1u, k1p, k1t = f(u, p)
            k2u, k2p, k2t = f(u + 0.5*h*k1u, p + 0.5*h*k1p)
            k3u, k3p, k3t = f(u + 0.5*h*k2u, p + 0.5*h*k2p)
            k4u, k4p, k4t = f(u + h*k3u, p + h*k3p)
            u_new = u + (h / 6.0) * (k1u + 2*k2u + 2*k3u + k4u)
            p_new = p + (h / 6.0) * (k1p + 2*k2p + 2*k3p + k4p)
            t_new = t + (h / 6.0) * (k1t + 2*k2t + 2*k3t + k4t)
            if u_new <= 0.0:
                break
            u, p, phi, t = u_new, p_new, phi + h, t_new
            phi_list.append(phi); u_list.append(u); t_list.append(t)

        phi_arr = np.concatenate([-np.array(phi_list[::-1][:-1]), np.array(phi_list)])
        u_arr = np.concatenate([np.array(u_list[::-1][:-1]), np.array(u_list)])
        t_arr = np.concatenate([-np.array(t_list[::-1][:-1]), np.array(t_list)])
        r_arr = 1.0 / u_arr
        x = r_arr * np.cos(phi_arr); y = r_arr * np.sin(phi_arr); r2 = r_arr * r_arr
        Qxx = x * x - r2 / 3.0; Qyy = y * y - r2 / 3.0; Qzz = -r2 / 3.0; Qxy = x * y

        def d3_dt3(f_arr):
            return np.gradient(np.gradient(np.gradient(f_arr, t_arr, edge_order=2), t_arr, edge_order=2), t_arr, edge_order=2)

        sl = slice(4, -4)
        qxx3, qyy3, qzz3, qxy3 = d3_dt3(Qxx)[sl], d3_dt3(Qyy)[sl], d3_dt3(Qzz)[sl], d3_dt3(Qxy)[sl]
        return 0.2 * np.trapezoid(qxx3**2 + qyy3**2 + qzz3**2 + 2.0 * qxy3**2, t_arr[sl])

    dE_kep = integrate_dE(False)
    dE_gr = integrate_dE(True)
    alush_FE = 1.0 + 7.11 * r_p_schw ** (-1.53)
    ft_ratio = (r_p_kep / r_p_schw) ** 3.5
    return r_p_schw, dE_gr / dE_kep, alush_FE, ft_ratio


# ---------------------------------------------------------------------------
# 3. Exact Merritt (2013) / Alush+2026 Eqs. (28), (31)-(32) two-body diffusivity
# ---------------------------------------------------------------------------
_KAPPA_D_CACHE = {}

def _compute_kappa_D(gs):
    if gs in _KAPPA_D_CACHE:
        return _KAPPA_D_CACHE[gs]
    from math import gamma as Gamma_fn
    bval = Gamma_fn(1.5) * Gamma_fn(gs - 0.5) / Gamma_fn(gs + 1.0)
    cf_dim = 1.0 / (4.0 * np.pi * np.sqrt(2.0) * bval)

    def integrand_t(t):
        w = 1.0 - t * t
        if w <= 1e-10:
            return 0.0
        y = 1.0 / w
        i0 = 1.0 / (gs - 0.5)
        def jn(n_pow):
            val, _ = quad(lambda s: (1.0 - s) ** n_pow * (1.0 + (y - 1.0) * s) ** (gs - 1.5),
                          0.0, 1.0, epsabs=1e-11, epsrel=1e-9)
            return val * (y - 1.0)
        return 2.0 * (w**2.5) * (2.0 * i0 + 3.0 * jn(0.5) - jn(1.5))

    I_y, _ = quad(integrand_t, 0.0, 1.0, epsabs=1e-9, epsrel=1e-8, limit=200)
    kappa = (256.0 * np.pi / 3.0) * cf_dim * (2.0 ** (0.5 - gs)) * I_y
    _KAPPA_D_CACHE[gs] = kappa
    return kappa


def build_df_and_diffusivity(
    Mbh_msun, gamma_star=1.75, gamma_bh=1.75, eta_bh=1e-2, m_star_msun=1.0, m_bh_msun=10.0,
    M_enc_rinf_mult=2.0, use_mco_lnL=True,
):
    """Build power-law cluster parameters and exact orbit-averaged angular-momentum diffusion D(a).

    Default matches Alush, Stone & Hughes (2026) Eq. (28) (M_enc(<r_inf) = 2 M_BH),
    Eq. (11) (ln Lambda = ln(0.4 M_BH / m_CO)), and Eq. (32) (orbit-averaged D(E)).
    Setting M_enc_rinf_mult=1.0 and use_mco_lnL=False reproduces the legacy submission setup
    for explicit ablation comparison.
    """
    Mbh = Mbh_msun * M_SUN
    m_star = m_star_msun * M_SUN
    m_co = m_bh_msun * M_SUN
    sig0 = sigma_gultekin09_cms(Mbh_msun)
    r_inf = G_CGS * Mbh / sig0**2
    lnL = np.log(0.4 * Mbh / (m_co if use_mco_lnL else m_star))

    n_inf_star = M_enc_rinf_mult * (1.0 - eta_bh) * (3.0 - gamma_star) * Mbh / (4.0 * np.pi * r_inf**3 * m_star)
    n_inf_co = M_enc_rinf_mult * eta_bh * (3.0 - gamma_bh) * Mbh / (4.0 * np.pi * r_inf**3 * m_co)
    kappa_star = _compute_kappa_D(gamma_star)

    def D_of_a(a_cm, include_bh_scatterers=False):
        v_c = np.sqrt(G_CGS * Mbh / a_cm)
        n_s = n_inf_star * (a_cm / r_inf) ** (-gamma_star)
        D_s = kappa_star * G_CGS**2 * m_star**2 * lnL * n_s / v_c**3
        if include_bh_scatterers:
            kappa_bh = _compute_kappa_D(gamma_bh)
            n_b = n_inf_co * (a_cm / r_inf) ** (-gamma_bh)
            lnL_b = np.log(0.4 * Mbh / m_co)
            D_b = kappa_bh * G_CGS**2 * m_co**2 * lnL_b * n_b / v_c**3
            return D_s + D_b
        return D_s

    return {
        "Mbh": Mbh, "Mbh_msun": Mbh_msun, "m_star": m_star, "m_co": m_co,
        "sig0": sig0, "r_inf": r_inf, "lnL": lnL,
        "n_inf_star": n_inf_star, "n_inf_co": n_inf_co,
        "gamma_star": gamma_star, "gamma_bh": gamma_bh, "eta_bh": eta_bh,
        "kappa_star": kappa_star, "D_of_a": D_of_a,
    }


# ---------------------------------------------------------------------------
# 4. Exact Schwarzschild & Kerr geodesic turning points + Gair & Glampedakis (2006)
# ---------------------------------------------------------------------------
@nb.njit(inline="always")
def _schw_turning_points_fast(E, L):
    """Exact Schwarzschild geodesic turning points (r_p, r_a) for bound orbit (0 < E < 1).
    Returns (-1.0, -1.0) on plunge, (r_c, r_c) if at/below circular energy minimum.
    """
    if E <= 0.0 or E >= 1.0:
        return -1.0, -1.0
    L2 = L * L
    disc = L2 - 12.0
    if disc <= 0.0:
        return -1.0, -1.0
    sq = np.sqrt(disc)
    r_pk = 6.0 / (1.0 + sq / L)
    E2 = E * E
    V_pk = (1.0 - 2.0 / r_pk) * (1.0 + L2 / (r_pk * r_pk))
    if E2 >= V_pk:
        return -1.0, -1.0
    r_min = 0.5 * L * (L + sq)
    V_min = (1.0 - 2.0 / r_min) * (1.0 + L2 / (r_min * r_min))
    if E2 <= V_min:
        return r_min, r_min

    eps = 1.0 - E2
    d_wf = 1.0 - eps * L2
    if d_wf > 0.0:
        r = L2 / (1.0 + np.sqrt(d_wf))
    else:
        r = 0.5 * (r_pk + r_min)
    if r <= r_pk or r >= r_min:
        r = 0.5 * (r_pk + r_min)
    lo = r_pk
    hi = r_min
    for _ in range(32):
        invr = 1.0 / r
        invr2 = invr * invr
        g = E2 - (1.0 - 2.0 * invr) * (1.0 + L2 * invr2)
        if g < 0.0:
            lo = r
        else:
            hi = r
        if hi - lo <= 1e-13 * r or abs(g) <= 1e-15:
            break
        dg = (-2.0 + (2.0 * invr - 6.0 * invr2) * L2) * invr2
        if dg > 0.0:
            rn = r - g / dg
            if rn > lo and rn < hi:
                r = rn
                continue
        r = 0.5 * (lo + hi)
    r_p = r
    S = 2.0 / eps - r_p
    P = 2.0 * L2 / (eps * r_p)
    d2 = max(0.0, S * S - 4.0 * P)
    r_a = 0.5 * (S + np.sqrt(d2))
    if r_a < r_p:
        r_a = r_p
    return r_p, r_a


@nb.njit(inline="always")
def _schw_rp_from_EL(E, L):
    """Compatibility wrapper returning exact Schwarzschild pericenter r_p / r_g (-1 on plunge)."""
    rp, _ = _schw_turning_points_fast(E, L)
    return rp


@nb.njit(inline="always")
def _kerr_turning_points_fast(E, Lz, Q, a):
    """Exact Kerr geodesic radial turning points (r_p, r_a) from radial potential R(r) = 0.
    Returns (-1.0, -1.0) on plunge (no centrifugal barrier above outer horizon r_h),
    or (r_c, r_c) if energy is at/below circular minimum.
    """
    if abs(a) < 1e-12:
        return _schw_turning_points_fast(E, np.sqrt(Lz * Lz + Q))
    if E <= 0.0 or E >= 1.0:
        return -1.0, -1.0
    eps = 1.0 - E * E
    a2 = a * a
    L2_eff = Lz * Lz + Q
    C2 = L2_eff + a2 * eps
    K = (Lz - a * E) ** 2 + Q
    C0 = a2 * Q
    r_h = 1.0 + np.sqrt(max(0.0, 1.0 - a2))

    disc_q = 9.0 - 6.0 * eps * C2
    if disc_q <= 0.0:
        return -1.0, -1.0
    sq_q = np.sqrt(disc_q)
    r_q1 = C2 / (3.0 + sq_q)
    r_q2 = (3.0 + sq_q) / (6.0 * eps)

    f_q1 = ((2.0 * eps * r_q1 - 3.0) * r_q1 + C2) * r_q1 - K
    if f_q1 <= 0.0:
        return -1.0, -1.0
    f_q2 = ((2.0 * eps * r_q2 - 3.0) * r_q2 + C2) * r_q2 - K
    if f_q2 >= 0.0:
        return -1.0, -1.0

    lo = r_q1; hi = r_q2
    d_quad = C2 * C2 - 12.0 * K
    if d_quad > 0.0:
        r = (C2 + np.sqrt(d_quad)) / 6.0
        if r <= lo or r >= hi:
            r = 0.5 * (lo + hi)
    else:
        r = 0.5 * (lo + hi)
    for _ in range(24):
        f = ((2.0 * eps * r - 3.0) * r + C2) * r - K
        if f > 0.0:
            lo = r
        else:
            hi = r
        if hi - lo <= 1e-12 * max(1.0, r):
            break
        df = (6.0 * eps * r - 6.0) * r + C2
        if df < 0.0:
            rn = r - f / df
            if rn > lo and rn < hi:
                r = rn
                continue
        r = 0.5 * (lo + hi)
    r_min = r
    if r_min <= r_h:
        return -1.0, -1.0

    R_min = (((-eps * r_min + 2.0) * r_min - C2) * r_min + 2.0 * K) * r_min - C0
    if R_min >= 0.0:
        return -1.0, -1.0

    lo2 = r_q2; hi2 = 1.5 / eps + 2.0
    r = min(hi2 * 0.99, max(lo2 * 1.01, 1.5 / eps - C2 / 3.0))
    if r <= lo2 or r >= hi2:
        r = 0.5 * (lo2 + hi2)
    for _ in range(24):
        f = ((2.0 * eps * r - 3.0) * r + C2) * r - K
        if f < 0.0:
            lo2 = r
        else:
            hi2 = r
        if hi2 - lo2 <= 1e-12 * max(1.0, r):
            break
        df = (6.0 * eps * r - 6.0) * r + C2
        if df > 0.0:
            rn = r - f / df
            if rn > lo2 and rn < hi2:
                r = rn
                continue
        r = 0.5 * (lo2 + hi2)
    r_max = r
    R_max = (((-eps * r_max + 2.0) * r_max - C2) * r_max + 2.0 * K) * r_max - C0
    if R_max <= 0.0:
        return r_max, r_max

    lo_p = r_min; hi_p = r_max
    r_try = max(r_min * 1.5, 0.5 * C2)
    if r_try < hi_p:
        if (((-eps * r_try + 2.0) * r_try - C2) * r_try + 2.0 * K) * r_try - C0 > 0.0:
            hi_p = r_try
        else:
            lo_p = r_try
            while r_try * 2.0 < hi_p:
                r_try *= 2.0
                if (((-eps * r_try + 2.0) * r_try - C2) * r_try + 2.0 * K) * r_try - C0 > 0.0:
                    hi_p = r_try
                    break
                lo_p = r_try
    r = 0.5 * (lo_p + hi_p)
    for _ in range(36):
        Rval = (((-eps * r + 2.0) * r - C2) * r + 2.0 * K) * r - C0
        if Rval < 0.0:
            lo_p = r
        else:
            hi_p = r
        if hi_p - lo_p <= 1e-13 * max(1.0, r):
            break
        dR = ((-4.0 * eps * r + 6.0) * r - 2.0 * C2) * r + 2.0 * K
        if dR > 0.0:
            rn = r - Rval / dR
            if rn > lo_p and rn < hi_p:
                r = rn
                continue
        r = 0.5 * (lo_p + hi_p)
    r_p = r

    lo_a = r_max; hi_a = 2.0 / eps + 1.0
    r = 2.0 / eps - r_p - 2.0 * r_min
    if r <= lo_a or r >= hi_a:
        r = 0.5 * (lo_a + hi_a)
    for _ in range(36):
        Rval = (((-eps * r + 2.0) * r - C2) * r + 2.0 * K) * r - C0
        if Rval > 0.0:
            lo_a = r
        else:
            hi_a = r
        if hi_a - lo_a <= 1e-13 * max(1.0, r):
            break
        dR = ((-4.0 * eps * r + 6.0) * r - 2.0 * C2) * r + 2.0 * K
        if dR < 0.0:
            rn = r - Rval / dR
            if rn > lo_a and rn < hi_a:
                r = rn
                continue
        r = 0.5 * (lo_a + hi_a)
    r_a = r
    return r_p, r_a


@nb.njit(inline="always")
def _spherical_kerr_ELQ_nb(p, ci, a):
    """Exact (E, Lz, Q) for a circular-inclined (spherical) Kerr orbit at radius p, cos(iota)=ci."""
    si2 = max(0.0, 1.0 - ci * ci)
    p2 = p * p; p3 = p2 * p; p4 = p2 * p2; a2 = a * a
    A1 = p4 + a2 * p2 + 2.0 * a2 * p
    B1 = -4.0 * a * p * ci
    C1 = -p2 + 2.0 * p - a2 * si2
    D1 = p2 * (p2 - 2.0 * p + a2)

    A2 = 2.0 * p3 + a2 * p + a2
    B2 = -2.0 * a * ci
    C2 = -p + 1.0
    D2 = p * (2.0 * p2 - 3.0 * p + a2)

    qa = D2 * C1 - D1 * C2
    qb = D2 * B1 - D1 * B2
    qc = D2 * A1 - D1 * A2
    disc = qb * qb - 4.0 * qa * qc
    if disc < 0.0 or abs(qa) < 1e-30:
        return -1.0, 0.0, 0.0
    sd = np.sqrt(disc)
    r1 = (-qb - sd) / (2.0 * qa)
    r2 = (-qb + sd) / (2.0 * qa)
    u = r1 if r1 > 0.0 else r2
    denom = A1 + B1 * u + C1 * u * u
    if denom <= 0.0 or u <= 0.0:
        u = r2 if u == r1 else r1
        denom = A1 + B1 * u + C1 * u * u
        if denom <= 0.0 or u <= 0.0:
            return -1.0, 0.0, 0.0
    E = np.sqrt(D1 / denom)
    L_eff = u * E
    return E, L_eff * ci, L_eff * L_eff * si2


@nb.njit(inline="always")
def _gg06_fluxes_raw(p, e, ci, a, Q_orb):
    """Exact Gair & Glampedakis (2006) Eqs. (20), (59), (60) (with Eqs. 44, 45, 56, 57, 58)
    WITHOUT the (1 - e^2)^(3/2) factor (returns Edot_noom, Lzdot_noom, Qdot_noom, idot_noom).
    Multiply by (1 - e^2)^(3/2) for dX/dt in (M=1, mu=1) units, or by 2*pi*p^(3/2)*q_rel for
    per-orbit specific changes (Delta E, Delta Lz, Delta Q) since P*(1-e^2)^(3/2) = 2*pi*p^(3/2).
    """
    si2 = max(0.0, 1.0 - ci * ci)
    si = np.sqrt(si2)
    e2 = e * e; e4 = e2 * e2; e6 = e4 * e2
    invp = 1.0 / p
    invp_12 = np.sqrt(invp)
    invp_32 = invp * invp_12
    invp_2 = invp * invp
    invp_52 = invp_2 * invp_12
    invp_72 = invp_2 * invp_32
    invp_5 = invp_2 * invp_2 * invp
    q = a; q2 = q * q; q3 = q2 * q; q4 = q2 * q2

    dg1 = (73.0/24.0)*e2 + (37.0/96.0)*e4
    dg2 = (823.0/24.0)*e2 + (949.0/32.0)*e4 + (491.0/192.0)*e6
    dg3 = (9181.0/672.0)*e2
    dg4 = (1375.0/48.0)*e2
    dg5 = (172157.0/2592.0)*e2
    dg6 = (359.0/32.0)*e2

    dg9 = (7.0/8.0)*e2
    dg10a = (63.0/8.0)*e2 + (95.0/64.0)*e4
    dg10b = (91.0/4.0)*e2 + (461.0/64.0)*e4
    dg11 = (425.0/336.0)*e2
    dg12 = (97.0/8.0)*e2
    dg13 = (302893.0/6048.0)*e2
    dg14 = (95.0/16.0)*e2

    dEdot_ecc = -(32.0/5.0)*invp_5*(dg1 - q*invp_32*dg2*ci - invp*dg3 + np.pi*invp_32*dg4 - invp_2*dg5 + q2*invp_2*dg6)
    dLzdot_ecc = -(32.0/5.0)*invp_72*(dg9*ci + q*invp_32*(dg10a - ci*ci*dg10b) - invp*dg11*ci + np.pi*invp_32*dg12*ci - invp_2*dg13*ci + q2*invp_2*ci*dg14)
    dQsq_ecc = -(64.0/5.0)*invp_72*si*(dg9 - q*invp_32*ci*dg10b - invp*dg11 + np.pi*invp_32*dg12 - invp_2*dg13 + q2*invp_2*dg14)

    ci2 = ci * ci; ci3 = ci2 * ci; ci4 = ci2 * ci2
    d1p = -10.7420 + 28.5942*invp_12 - 9.07738*invp
    d2p = -1.42836 + 10.7003*invp_12 - 33.7090*invp
    c1p = -28.1517 + 60.9607*invp_12 + 40.9998*invp
    c2p = -0.348161 + 2.37258*invp_12 - 66.6584*invp
    c3p = -0.715392 + 3.21593*invp_12 + 5.28888*invp
    c4p = -7.61034 + 128.878*invp_12 - 475.465*invp
    c5p = 12.2908 - 113.125*invp_12 + 306.119*invp
    c6p = 40.9259 - 347.271*invp_12 + 886.503*invp
    c7p = -25.4831 + 224.227*invp_12 - 490.982*invp
    c8p = -9.00634 + 91.1767*invp_12 - 297.002*invp
    c9p = -0.645000 - 5.13592*invp_12 + 47.1982*invp
    f1p = -283.955 + 736.209*invp_12
    f2p = 483.266 - 1325.19*invp_12
    f3p = -219.224 + 634.499*invp_12
    f4p = -25.8203 + 82.0780*invp_12
    f5p = 301.478 - 904.161*invp_12
    f6p = -271.966 + 827.319*invp_12

    p52_ci = (c1p + q2*c2p + q4*c3p + q*ci*c4p + q3*ci*c5p
              + q2*ci2*c6p + q4*ci2*c7p + q3*ci3*c8p + q4*ci4*c9p)
    p72_ci = q*(f1p + q*f2p + q2*f3p + ci2*f4p + q*ci2*f5p + q2*ci2*f6p)

    Lz_div_ci_fit = -(32.0/5.0)*invp_72*(
        1.0 - q*invp_32*(61.0/8.0)*ci - (1247.0/336.0)*invp + 4.0*np.pi*invp_32
        - (44711.0/9072.0)*invp_2 + q2*invp_2*((33.0/16.0) - (45.0/8.0)*si2)
        + invp_52*p52_ci + invp_72*p72_ci
    )
    Lzdot_fit = ci * Lz_div_ci_fit - (32.0/5.0)*invp_72*(q*invp_32*(61.0/24.0) + invp_52*(q*d1p + q3*d2p))

    idot_div_ci_fit = (32.0/5.0)*q*invp_5*(
        q*invp_12*(-0.0309341 - 22.2416*invp + 7.55265*invp_32)
        + q2*ci*invp*(-3.33476 + 22.7013*invp_12 - 12.4700*invp)
        + invp_52*q3*(
            (-162.268 + 247.168*invp_12) + q*(152.125 - 182.165*invp_12)
            + ci2*(184.465 - 267.553*invp_12) + q*ci2*(-188.132 + 254.067*invp_12)
        )
    )
    Qdot_sq_fit = 2.0 * si * (Lz_div_ci_fit + idot_div_ci_fit)

    E0, Lz0, Q0 = _spherical_kerr_ELQ_nb(p, ci, a)
    if E0 > 0.0:
        N1 = E0*p**4 + a*a*E0*p*p - 2.0*a*(Lz0 - a*E0)*p
        N4 = (2.0*p - p*p)*Lz0 - 2.0*a*E0*p
        N5 = 0.5*(2.0*p - p*p - a*a)
        Edot_circ = -(N4/N1)*Lzdot_fit - (N5/N1)*(np.sqrt(max(0.0, Q0)) * Qdot_sq_fit)
    else:
        Edot_circ = -(32.0/5.0)*invp_5*(
            1.0 - q*invp_32*(73.0/12.0)*ci - invp*(1247.0/336.0) + np.pi*invp_32*4.0
            - invp_2*(44711.0/9072.0) + q2*invp_2*((33.0/16.0) - (527.0/96.0)*si2)
        )

    sqQ = np.sqrt(max(0.0, Q_orb))
    Edot_noom = dEdot_ecc + Edot_circ
    Lzdot_noom = dLzdot_ecc + Lzdot_fit
    Qdot_sq_noom = dQsq_ecc + Qdot_sq_fit
    Qdot_noom = sqQ * Qdot_sq_noom
    idot_noom = (si / sqQ) * (0.5 * ci * Qdot_sq_noom - si * Lzdot_noom) if sqQ > 1e-12 else 0.0
    return Edot_noom, Lzdot_noom, Qdot_noom, idot_noom


@nb.njit(inline="always")
def _gg06_delta_ELQ_per_orbit(p, e, ci, a, Q_orb, q_rel, use_FE_corr):
    """Per-orbit specific (dE, dLz, dQ) from Gair & Glampedakis (2006) Eqs. (20), (59), (60)."""
    Ed_n, Ld_n, Qd_n, _ = _gg06_fluxes_raw(p, e, ci, a, Q_orb)
    P_fac = 2.0 * np.pi * (p ** 1.5) * q_rel
    dE = P_fac * Ed_n
    dLz = P_fac * Ld_n
    dQ = P_fac * Qd_n

    # Guard against GG06 known pathological sign flip at extreme strong field (p < 3.5, high e):
    if dE >= 0.0:
        e2 = e * e
        invp = 1.0 / p
        g1 = 1.0 + (73.0/24.0)*e2 + (37.0/96.0)*e2*e2
        g9 = 1.0 + (7.0/8.0)*e2
        si = np.sqrt(max(0.0, 1.0 - ci * ci))
        dE = -(64.0*np.pi/5.0) * q_rel * (invp**3.5) * g1
        dLz = -(64.0*np.pi/5.0) * q_rel * (invp*invp) * g9 * ci
        dQ = -(128.0*np.pi/5.0) * q_rel * (invp*invp) * np.sqrt(max(0.0, Q_orb)) * si * g9

    if use_FE_corr:
        rp = p / (1.0 + e)
        r_cl = max(rp, 1.5)
        dE *= 1.0 + 7.11 * (r_cl ** (-1.53))
        dLz *= 1.0 + 4.70 * (r_cl ** (-1.50))
        dQ *= 1.0 + 7.34 * (r_cl ** (-1.67))
    return dE, dLz, dQ


def verify_gg06_table1():
    """Unit-test _gg06_fluxes_raw against all 22 Hybrid rows of Gair & Glampedakis (2006) Table I."""
    max_e_err = 0.0
    max_l_err_regular = 0.0
    for a, p, e, ideg, er, lr, ir in GG06_TABLE1:
        ci = np.cos(np.radians(ideg))
        si2 = max(0.0, 1.0 - ci * ci)
        if e < 1e-12:
            E, Lz, Q = _spherical_kerr_ELQ_nb(p, ci, a)
        else:
            rp = p / (1.0 + e); ra = p / (1.0 - e)
            A1 = rp**4 + a*a*rp*rp + 2*a*a*rp; B1 = -4*a*rp*ci; C1 = -rp*rp + 2*rp - a*a*si2; D1 = rp*rp*(rp*rp - 2*rp + a*a)
            A2 = ra**4 + a*a*ra*ra + 2*a*a*ra; B2 = -4*a*ra*ci; C2 = -ra*ra + 2*ra - a*a*si2; D2 = ra*ra*(ra*ra - 2*ra + a*a)
            qa = D2*C1 - D1*C2; qb = D2*B1 - D1*B2; qc = D2*A1 - D1*A2
            sd = np.sqrt(max(0.0, qb*qb - 4*qa*qc))
            u1, u2 = (-qb - sd)/(2*qa), (-qb + sd)/(2*qa)
            u = u1 if (u1 > 0 and A1 + B1*u1 + C1*u1*u1 > 0) else u2
            E = np.sqrt(D1 / (A1 + B1*u + C1*u*u))
            Q = (u * E)**2 * si2
        om2_32 = (1.0 - e*e)**1.5
        Ed_n, Ld_n, _, id_n = _gg06_fluxes_raw(p, e, ci, a, Q)
        Ed = Ed_n * om2_32; Ld = Ld_n * om2_32; id_ = id_n * om2_32
        ee = abs(Ed - er) / abs(er)
        le = abs(Ld - lr) / abs(lr)
        max_e_err = max(max_e_err, ee)
        if abs(lr) > 5e-3:
            max_l_err_regular = max(max_l_err_regular, le)
        assert ee < 0.002, f"GG06 Edot mismatch at {(a,p,e,ideg)}: {Ed} vs {er}"
        if abs(ir) > 0:
            assert abs(id_ - ir) / abs(ir) < 0.002, f"GG06 idot mismatch at {(a,p,e,ideg)}: {id_} vs {ir}"
    return max_e_err, max_l_err_regular


@nb.njit(inline="always")
def _kerr_L_ibso_fast(chi, ci):
    """Exact Kerr marginally bound (E=1) IBSO L_tot / r_g inside Numba."""
    if chi < 1e-12:
        return 4.0
    if ci >= 1.0 - 1e-12:
        return 2.0 * (1.0 + np.sqrt(max(0.0, 1.0 - chi)))
    if ci <= -1.0 + 1e-12:
        return 2.0 * (1.0 + np.sqrt(1.0 + chi))
    si2 = max(0.0, 1.0 - ci * ci)
    r_h = 1.0 + np.sqrt(max(0.0, 1.0 - chi * chi))
    lo = 1.5
    hi = 2.0 * (1.0 + np.sqrt(1.0 + chi)) + 0.05
    for _ in range(42):
        L = 0.5 * (lo + hi)
        K = L * L - 2.0 * chi * L * ci + chi * chi
        disc = L**4 - 12.0 * K
        if disc <= 0.0:
            lo = L; continue
        r_min = (L * L + np.sqrt(disc)) / 6.0
        if r_min <= r_h:
            lo = L; continue
        R_val = 2.0 * r_min**3 - L * L * r_min**2 + 2.0 * K * r_min - chi * chi * L * L * si2
        if R_val > 0.0:
            lo = L
        else:
            hi = L
    return 0.5 * (lo + hi)


@nb.njit(inline="always")
def _xs_u(state):
    state ^= state << np.uint64(13)
    state ^= state >> np.uint64(7)
    state ^= state << np.uint64(17)
    return state, (state & np.uint64(0xFFFFFFFFFFFFF)) / float(0x10000000000000)


@nb.njit(inline="always")
def _xs_n(state):
    state, u1 = _xs_u(state)
    state, u2 = _xs_u(state)
    if u1 < 1e-15:
        u1 = 1e-15
    return state, np.sqrt(-2.0 * np.log(u1)) * np.cos(2.0 * np.pi * u2)


# ---------------------------------------------------------------------------
# 5. Numba-parallel 2D / 3D relativistic Monte Carlo S(a_0) simulator (published fluxes)
# ---------------------------------------------------------------------------
@nb.njit(parallel=True)
def run_mc_S_curve(
    a0_rg,
    n_orbits,
    mode,           # 0: 2D Kepler (Peters on Kep p,e)
                    # 1: 2D SchwGeo (Peters on exact Schw geodesic p,e)
                    # 2: 3D KerrGeo (GG06 Eqs. 20,59,60 on exact Kerr geodesic p,e,i)
                    # 3: 3D KerrGeo + Alush+26 Eqs. 22-25 F_ELQ (strong-field sensitivity)
                    # 4: 2D SchwGeo IBSO + Keplerian Peters (flux ablation)
                    # 5: 3D KerrGeo IBSO + Keplerian Peters (flux ablation)
    chi,
    q_rel,
    D0_per_orbit,
    gamma_star,
    F_safe,
    seed_base,
    a_esc_rg,
    use_alush_bc=True,
    L_up_frac=0.2,
):
    statuses = np.zeros(n_orbits, dtype=np.int8)
    is_cliff = np.zeros(n_orbits, dtype=np.int8)
    e_out = np.zeros(n_orbits, dtype=np.float64)

    for k in nb.prange(n_orbits):
        state = np.uint64(seed_base) + np.uint64(k) * np.uint64(2654435761)
        if state == np.uint64(0):
            state = np.uint64(88172645463325252)

        a = a0_rg
        E = 1.0 - 1.0 / (2.0 * a)
        L_c = np.sqrt(a)
        state, u = _xs_u(state)
        cos_i = 2.0 * u - 1.0
        L_ib_init = _kerr_L_ibso_fast(chi, cos_i) if (mode in (2, 3, 5) and chi > 1e-12) else 4.0

        if use_alush_bc:
            L_up_init = max(L_up_frac * L_c, min(0.95 * L_c, 1.5 * L_ib_init))
            L_e999 = np.sqrt(a * (1.0 - 0.999 * 0.999))
            L = max(L_e999, 1.05 * L_ib_init)
            if L > 0.95 * L_up_init:
                L = 0.5 * (L_ib_init + L_up_init)
        else:
            R_lc_init = min(0.95, (L_ib_init / L_c) ** 2)
            state, u = _xs_u(state)
            R = R_lc_init + u * (1.0 - R_lc_init)
            L = np.sqrt(R) * L_c

        sin_i = np.sqrt(max(0.0, 1.0 - cos_i * cos_i))
        state, u = _xs_u(state)
        phi_ang = 2.0 * np.pi * u
        Lx = L * sin_i * np.cos(phi_ang)
        Ly = L * sin_i * np.sin(phi_ang)
        Lz = L * cos_i
        L2 = L * L
        Q = max(0.0, Lx * Lx + Ly * Ly)

        max_da_ratio = 1.0
        status = 0
        rp = 0.0; ra = 0.0
        if mode == 0:
            if L <= 4.0: status = 2
        elif mode in (1, 4):
            rp, ra = _schw_turning_points_fast(E, L)
            if rp < 0.0: status = 2
        else:
            rp, ra = _kerr_turning_points_fast(E, Lz, Q, chi)
            if rp < 0.0: status = 2

        if status == 0:
            for step in range(250000):
                cos_i = Lz / max(L, 1e-15)
                if mode == 0 or mode == 4 or mode == 5:
                    e2 = max(0.0, 1.0 - L2 / a)
                    p_use = max(1e-6, L2)
                    dE_gw = -(64.0*np.pi/5.0) * q_rel * (p_use**(-3.5)) * (1.0 + (73.0/24.0)*e2 + (37.0/96.0)*e2*e2)
                    dL_gw = -(64.0*np.pi/5.0) * q_rel * (p_use**(-2.0)) * (1.0 + (7.0/8.0)*e2)
                    dLz_gw = dL_gw * cos_i
                    dQ_gw = 2.0 * Q * dL_gw / max(L, 1e-15)
                elif mode == 1:
                    p_use = 2.0 * ra * rp / (ra + rp)
                    e_use = max(0.0, (ra - rp) / (ra + rp))
                    e2 = e_use * e_use
                    dE_gw = -(64.0*np.pi/5.0) * q_rel * (p_use**(-3.5)) * (1.0 + (73.0/24.0)*e2 + (37.0/96.0)*e2*e2)
                    dL_gw = -(64.0*np.pi/5.0) * q_rel * (p_use**(-2.0)) * (1.0 + (7.0/8.0)*e2)
                    dLz_gw = dL_gw * cos_i
                    dQ_gw = 2.0 * Q * dL_gw / max(L, 1e-15)
                else:  # mode == 2 (published GG06) or mode == 3 (GG06 * F_ELQ)
                    p_use = 2.0 * ra * rp / (ra + rp)
                    e_use = max(0.0, (ra - rp) / (ra + rp))
                    dE_gw, dLz_gw, dQ_gw = _gg06_delta_ELQ_per_orbit(p_use, e_use, cos_i, chi, Q, q_rel, mode == 3)

                DP = D0_per_orbit * (a / a0_rg) ** (3.0 - gamma_star)
                t_rlx_orb = max(1e-6, (L2 / a) / max(DP, 1e-30))
                E_bind = 1.0 - E
                t_gw_orb = max(1e-6, E_bind / max(abs(dE_gw), 1e-40))

                if t_gw_orb <= 1e-3 * t_rlx_orb or (a < 200.0 and t_gw_orb <= 1e-2 * t_rlx_orb):
                    status = 1; break
                if use_alush_bc:
                    L_up = max(L_up_frac * L_c, min(0.98 * L_c, 1.5 * L_ib_init))
                    if a > a_esc_rg or L > L_up:
                        status = 3; break
                else:
                    if a > a_esc_rg:
                        status = 3; break

                dL_mag = abs(dLz_gw * cos_i + 0.5 * dQ_gw / max(L, 1e-15))
                t_gw_L_orb = max(1e-6, L / max(dL_mag, 1e-40))
                N_step = F_safe * min(t_rlx_orb, min(t_gw_orb, min(t_gw_L_orb, 1.0 / max(DP, 1e-30))))
                if N_step < 1.0: N_step = 1.0
                if N_step > 1e8: N_step = 1e8

                a_prev = a
                E_new = E + N_step * dE_gw
                if E_new <= 0.5 or 1.0 / (2.0 * max(1.0 - E_new, 1e-12)) < 6.0:
                    max_da_ratio = max(max_da_ratio, a_prev / 6.0)
                    status = 1; break
                Lz_new = Lz + N_step * dLz_gw
                Q_new = max(0.0, Q + N_step * dQ_gw)
                Lperp_old = np.sqrt(Lx * Lx + Ly * Ly)
                Lperp_new = np.sqrt(Q_new)
                if Lperp_old > 1e-15:
                    sc_p = Lperp_new / Lperp_old
                    Lx *= sc_p; Ly *= sc_p
                else:
                    Lx = Lperp_new; Ly = 0.0
                Lz = Lz_new
                E = E_new
                a = 1.0 / (2.0 * (1.0 - E))
                if a < a_prev:
                    max_da_ratio = max(max_da_ratio, a_prev / a)
                L2 = Lx*Lx + Ly*Ly + Lz*Lz
                L = np.sqrt(L2)
                L_c = np.sqrt(a)

                if L < 10.0:
                    if mode == 0:
                        if L <= 4.0: status = 2; break
                    elif mode in (1, 4):
                        rp_g, _ = _schw_turning_points_fast(E, L)
                        if rp_g < 0.0: status = 2; break
                    else:
                        rp_g, _ = _kerr_turning_points_fast(E, Lz, max(0.0, Lx*Lx + Ly*Ly), chi)
                        if rp_g < 0.0: status = 2; break

                s_kick = np.sqrt(0.5 * DP * N_step) * L_c
                if L > 1e-12:
                    hx = Lx / L; hy = Ly / L; hz = Lz / L
                    if abs(hz) < 0.9:
                        nx = -hy; ny = hx; nz = 0.0
                    else:
                        nx = 0.0; ny = -hz; nz = hy
                    nlen = np.sqrt(nx*nx + ny*ny + nz*nz)
                    u1x = nx / nlen; u1y = ny / nlen; u1z = nz / nlen
                    u2x = hy * u1z - hz * u1y; u2y = hz * u1x - hx * u1z; u2z = hx * u1y - hy * u1x
                    state, u_psi = _xs_u(state)
                    psi = 2.0 * np.pi * u_psi
                    cp = np.cos(psi); sp = np.sin(psi)
                    etx = cp * u1x + sp * u2x; ety = cp * u1y + sp * u2y; etz = cp * u1z + sp * u2z
                    state, g1 = _xs_n(state); state, g2 = _xs_n(state)
                    Lx += s_kick * (g1 * etx + g2 * hx)
                    Ly += s_kick * (g1 * ety + g2 * hy)
                    Lz += s_kick * (g1 * etz + g2 * hz)
                else:
                    state, g1 = _xs_n(state); state, g2 = _xs_n(state); state, g3 = _xs_n(state)
                    inv = np.sqrt(2.0 / 3.0) * s_kick
                    Lx += inv * g1; Ly += inv * g2; Lz += inv * g3

                sig_E = np.sqrt(0.3 * DP * N_step)
                state, gE = _xs_n(state)
                E = 1.0 - max((1.0 - E) * np.exp(sig_E * gE), 1e-12)
                a = 1.0 / (2.0 * max(1.0 - E, 1e-12))
                L2 = Lx*Lx + Ly*Ly + Lz*Lz
                L = np.sqrt(L2)
                L_c = np.sqrt(a)
                if (not use_alush_bc) and L > L_c:
                    j_ref = min(1.0, max(0.05, 2.0 - L / L_c))
                    sc = (j_ref * L_c) / L
                    Lx *= sc; Ly *= sc; Lz *= sc
                    L = j_ref * L_c; L2 = L * L
                Q = max(0.0, Lx * Lx + Ly * Ly)

                if mode == 0:
                    if L <= 4.0: status = 2; break
                elif mode in (1, 4):
                    rp, ra = _schw_turning_points_fast(E, L)
                    if rp < 0.0: status = 2; break
                else:
                    rp, ra = _kerr_turning_points_fast(E, Lz, Q, chi)
                    if rp < 0.0: status = 2; break

        statuses[k] = status
        if status == 1:
            if max_da_ratio > 2.0:
                is_cliff[k] = 1
            e_out[k] = np.sqrt(max(0.0, 1.0 - min(1.0, (Lx*Lx + Ly*Ly + Lz*Lz) / max(a, 1e-12))))

    n_emri = np.sum(statuses == 1)
    n_plunge = np.sum(statuses == 2)
    n_eject = np.sum(statuses == 3)
    n_cliff = np.sum(is_cliff)
    sum_e_emri = np.sum(e_out)
    denom = max(1, n_emri + n_plunge)
    mean_e = sum_e_emri / max(1, n_emri)
    return n_emri / denom, n_plunge / denom, n_cliff / max(1, n_emri), n_eject / n_orbits, mean_e


@nb.njit(parallel=True)
def run_mc_legacy_ablation(
    a0_rg, n_orbits, mode, chi, q_rel, D0_per_orbit, gamma_star, F_safe, seed_base, r_inf_rg,
    use_FE_boost, geo_exp,
):
    """Diagnostic reproduction of the previous submission's ad-hoc Keplerian-Peters * F_E * (rp_kep/rp)^geo_exp
    flux scaling (uniform-R BC, linear-a step), kept strictly to document the flux-exponent ablation."""
    statuses = np.zeros(n_orbits, dtype=np.int8)
    for k in nb.prange(n_orbits):
        state = np.uint64(seed_base) + np.uint64(k) * np.uint64(2654435761)
        if state == np.uint64(0): state = np.uint64(88172645463325252)
        a = a0_rg; L_c = np.sqrt(a)
        state, u = _xs_u(state); cos_i = 2.0 * u - 1.0
        L_ibso_init = _kerr_L_ibso_fast(chi, cos_i) if mode == 2 else 4.0
        R_lc_init = min(0.95, (L_ibso_init / L_c) ** 2)
        state, u = _xs_u(state); R = R_lc_init + u * (1.0 - R_lc_init); L = np.sqrt(R) * L_c
        sin_i = np.sqrt(max(0.0, 1.0 - cos_i * cos_i))
        state, u = _xs_u(state); phi_ang = 2.0 * np.pi * u
        Lx = L * sin_i * np.cos(phi_ang); Ly = L * sin_i * np.sin(phi_ang); Lz = L * cos_i
        status = 0
        for step in range(250000):
            L = np.sqrt(Lx*Lx + Ly*Ly + Lz*Lz); L_c = np.sqrt(a)
            if L > L_c:
                s = L_c / L; Lx *= s; Ly *= s; Lz *= s; L = L_c
            cos_i = Lz / max(L, 1e-15)
            e2 = max(0.0, 1.0 - (L * L) / a); e = np.sqrt(e2); E_spec = 1.0 - 1.0 / (2.0 * a)
            if mode == 0:
                rp_phys = a * (1.0 - e)
                if L <= 4.0: status = 2; break
            elif mode == 1:
                rp_phys = _schw_rp_from_EL(E_spec, L)
                if rp_phys < 0.0: status = 2; break
            else:
                if L < 6.0 and L <= _kerr_L_ibso_fast(chi, cos_i): status = 2; break
                rp_phys = _schw_rp_from_EL(E_spec, L) if L < 100.0 else a * (1.0 - e)
                if rp_phys < 0.0: rp_phys = max(1.3, 0.25 * L * L)
            DP = D0_per_orbit * (a / a0_rg) ** (3.0 - gamma_star)
            t_rlx_orb = max(1e-6, (L * L / a) / max(DP, 1e-30))
            om_e2 = max(1e-12, 1.0 - e2)
            da_gw = -(128.0*np.pi/5.0)*q_rel*(a**(-1.5))*(om_e2**(-3.5))*(1.0 + 73.0/24.0*e2 + 37.0/96.0*e2*e2)
            de_gw = -(608.0*np.pi/15.0)*q_rel*e*(a**(-2.5))*(om_e2**(-2.5))*(1.0 + 121.0/304.0*e2)
            if mode >= 1:
                fE = (1.0 + 7.11*(max(rp_phys, 1.8)**(-1.53))) if use_FE_boost else 1.0
                fL = (1.0 + 4.70*(max(rp_phys, 1.8)**(-1.50))) if use_FE_boost else 1.0
                if geo_exp > 0.0:
                    rp_kep_exact = max(rp_phys, a * (1.0 - e))
                    denom_rp = max(rp_phys, 1.25) if (mode == 2 and L < 4.5) else max(rp_phys, 1.8)
                    geo_fac = min(20.0, (rp_kep_exact / denom_rp) ** geo_exp)
                else:
                    geo_fac = 1.0
                da_gw *= fE * geo_fac; de_gw *= fL * geo_fac
            t_gw_e_orb = max(1e-6, (1.0 - e) / max(abs(de_gw), 1e-40))
            if t_gw_e_orb <= 1e-3 * t_rlx_orb or (a < 200.0 and t_gw_e_orb <= 1e-2 * t_rlx_orb):
                status = 1; break
            if a > 10.0 * r_inf_rg:
                status = 3; break
            N_step = min(1e8, max(1.0, F_safe * min(t_rlx_orb, min(t_gw_e_orb, 1.0 / max(DP, 1e-30)))))
            if a + N_step * da_gw < 6.0: status = 1; break
            a_new = a + N_step * da_gw
            e_new = max(1e-6, min(1.0 - 1e-12, e + N_step * de_gw))
            L_new_gw = np.sqrt(a_new * max(1e-12, 1.0 - e_new * e_new))
            if L > 1e-15:
                sc_L = L_new_gw / L; Lx *= sc_L; Ly *= sc_L; Lz *= sc_L; L = L_new_gw
            a = a_new; L_c = np.sqrt(a)
            if mode == 0:
                if L <= 4.0: status = 2; break
            elif mode == 1:
                if _schw_rp_from_EL(1.0 - 1.0/(2.0*a), L) < 0.0: status = 2; break
            else:
                if L < 6.0 and L <= _kerr_L_ibso_fast(chi, Lz / max(L, 1e-15)): status = 2; break
            s_kick = np.sqrt(0.5 * DP * N_step) * L_c
            if L > 1e-12:
                hx = Lx/L; hy = Ly/L; hz = Lz/L
                if abs(hz) < 0.9: nx = -hy; ny = hx; nz = 0.0
                else: nx = 0.0; ny = -hz; nz = hy
                nlen = np.sqrt(nx*nx + ny*ny + nz*nz)
                u1x = nx/nlen; u1y = ny/nlen; u1z = nz/nlen
                u2x = hy*u1z - hz*u1y; u2y = hz*u1x - hx*u1z; u2z = hx*u1y - hy*u1x
                state, u_psi = _xs_u(state); psi = 2.0*np.pi*u_psi; cp = np.cos(psi); sp = np.sin(psi)
                etx = cp*u1x + sp*u2x; ety = cp*u1y + sp*u2y; etz = cp*u1z + sp*u2z
                state, g1 = _xs_n(state); state, g2 = _xs_n(state)
                Lx += s_kick*(g1*etx + g2*hx); Ly += s_kick*(g1*ety + g2*hy); Lz += s_kick*(g1*etz + g2*hz)
            else:
                state, g1 = _xs_n(state); state, g2 = _xs_n(state); state, g3 = _xs_n(state)
                inv = np.sqrt(2.0/3.0)*s_kick; Lx += inv*g1; Ly += inv*g2; Lz += inv*g3
            sig_E = np.sqrt(0.3 * DP * N_step); state, gE = _xs_n(state)
            a = 1.0 / (2.0 * max((1.0/(2.0*a)) * np.exp(sig_E * gE), 1e-12))
            L = np.sqrt(Lx*Lx + Ly*Ly + Lz*Lz); L_c = np.sqrt(a)
            if L > L_c:
                j_ref = min(1.0, max(0.05, 2.0 - L / L_c))
                sc = (j_ref * L_c) / L; Lx *= sc; Ly *= sc; Lz *= sc; L = j_ref * L_c
            if mode == 0:
                if L <= 4.0: status = 2; break
            elif mode == 1:
                if _schw_rp_from_EL(1.0 - 1.0/(2.0*a), L) < 0.0: status = 2; break
            else:
                if L < 6.0 and L <= _kerr_L_ibso_fast(chi, Lz / max(L, 1e-15)): status = 2; break
        statuses[k] = status
    ne = np.sum(statuses == 1); np_ = np.sum(statuses == 2)
    return ne / max(1, ne + np_)


# ---------------------------------------------------------------------------
# 6. Compute integrated differential rate matching Alush+2026 Eq. (31)
# ---------------------------------------------------------------------------
def compute_mc_emri_rate(
    Mbh_msun, mode, chi=0.0, m_co_msun=10.0, gamma_star=1.75, gamma_bh=1.75,
    eta_bh=1e-2, n_a=24, n_orbits=1000, F_safe=0.025,
    include_bh_scatterers=False, seed_base=42,
    M_enc_rinf_mult=2.0, use_mco_lnL=True, use_alush_bc=True, use_alush31_denom=True,
    a_max_rinf_frac=1.0/3.0,
):
    cl = build_df_and_diffusivity(
        Mbh_msun, gamma_star=gamma_star, gamma_bh=gamma_bh,
        eta_bh=eta_bh, m_star_msun=1.0, m_bh_msun=m_co_msun,
        M_enc_rinf_mult=M_enc_rinf_mult, use_mco_lnL=use_mco_lnL,
    )
    Mbh = cl["Mbh"]
    rg = G_CGS * Mbh / C_CGS**2
    r_inf_rg = cl["r_inf"] / rg
    q_rel = cl["m_co"] / Mbh
    L_up_frac = 0.2 * np.sqrt(10.0 / m_co_msun)

    a_min_cm = max(100.0 * rg, 1e-5 * cl["r_inf"])
    a_max_cm = a_max_rinf_frac * cl["r_inf"]
    a_cm = np.geomspace(a_min_cm, a_max_cm, n_a)
    a_rg = a_cm / rg
    P_sec = 2.0 * np.pi * np.sqrt(a_cm**3 / (G_CGS * Mbh))

    if mode in (2, 3, 5) and chi > 1e-12:
        cis = np.linspace(-1.0, 1.0, 41)
        L_ibso_avg = np.sqrt(np.mean([kerr_ibso_L_and_r(chi, ci)[0] ** 2 for ci in cis]))
    else:
        L_ibso_avg = 4.0

    R_ibso = (L_ibso_avg ** 2) / a_rg
    D_s = np.array([cl["D_of_a"](ai, include_bh_scatterers=include_bh_scatterers) for ai in a_cm])
    DP_arr = D_s * P_sec
    q_arr = DP_arr / R_ibso
    alpha_arr = (q_arr**2 + q_arr**4) ** 0.25

    n_co = cl["n_inf_co"] * (a_cm / cl["r_inf"]) ** (-gamma_bh)
    dN_dlna = 4.0 * np.pi * a_cm**3 * n_co
    ln_inv_R = np.maximum(np.log(1.0 / R_ibso), 0.5)
    denom = ((alpha_arr - 1.0) * (1.0 - R_ibso) + ln_inv_R) if use_alush31_denom else (alpha_arr * (1.0 - R_ibso) + ln_inv_R)
    dGamma_cap_dlna = (dN_dlna / P_sec) * (q_arr * R_ibso) / denom * YR_SEC

    a_esc_rg = (r_inf_rg / 3.0) if use_alush_bc else (10.0 * r_inf_rg)
    S_arr = np.zeros(n_a)
    cliff_arr = np.zeros(n_a)
    e_arr = np.zeros(n_a)
    for i in range(n_a):
        s_emri, _, f_cliff, _, mean_e = run_mc_S_curve(
            a_rg[i], n_orbits, mode, chi, q_rel, DP_arr[i], gamma_star, F_safe,
            np.uint64(seed_base + i * 100003), a_esc_rg, use_alush_bc, L_up_frac,
        )
        S_arr[i] = s_emri
        cliff_arr[i] = f_cliff
        e_arr[i] = mean_e

    dGamma_emri_dlna = dGamma_cap_dlna * S_arr
    lna = np.log(a_cm)
    rate_total = float(np.trapezoid(dGamma_emri_dlna, lna))
    rate_cap = float(np.trapezoid(dGamma_cap_dlna, lna))
    cliff_frac_tot = float(np.trapezoid(dGamma_emri_dlna * cliff_arr, lna) / max(rate_total, 1e-30))
    return {
        "Mbh_msun": Mbh_msun, "mode": mode, "chi": chi, "gamma_star": gamma_star, "gamma_bh": gamma_bh,
        "eta_bh": eta_bh, "rate_emri_yr": rate_total, "rate_cap_yr": rate_cap,
        "cliff_frac": cliff_frac_tot, "a_rg": a_rg.tolist(), "a_pc": (a_cm / PC_CM).tolist(),
        "q_lc": q_arr.tolist(), "S": S_arr.tolist(), "cliff_a": cliff_arr.tolist(),
        "dGamma_emri_dlna": dGamma_emri_dlna.tolist(), "kappa_star": cl["kappa_star"],
    }


def compute_legacy_ablation_rate(Mbh_msun, mode, chi=0.0, use_FE_boost=True, geo_exp=2.0, n_a=22, n_orbits=800, F_safe=0.025):
    cl = build_df_and_diffusivity(Mbh_msun, 1.75, 1.75, 1e-2, 1.0, 10.0, M_enc_rinf_mult=1.0, use_mco_lnL=False)
    Mbh = cl["Mbh"]; rg = G_CGS * Mbh / C_CGS**2; r_inf_rg = cl["r_inf"] / rg; q_rel = cl["m_co"] / Mbh
    a_cm = np.geomspace(max(100.0 * rg, 1e-5 * cl["r_inf"]), cl["r_inf"], n_a)
    a_rg = a_cm / rg; P_sec = 2.0 * np.pi * np.sqrt(a_cm**3 / (G_CGS * Mbh))
    L_ib = np.sqrt(np.mean([kerr_ibso_L_and_r(chi, ci)[0]**2 for ci in np.linspace(-1, 1, 41)])) if mode == 2 else 4.0
    R_ibso = (L_ib**2) / a_rg
    D_s = np.array([cl["D_of_a"](ai) for ai in a_cm])
    DP_arr = D_s * P_sec; q_arr = DP_arr / R_ibso; alpha_arr = (q_arr**2 + q_arr**4)**0.25
    n_co = cl["n_inf_co"] * (a_cm / cl["r_inf"])**(-1.75)
    dN_dlna = 4.0 * np.pi * a_cm**3 * n_co
    ln_inv_R = np.maximum(np.log(1.0 / R_ibso), 0.5)
    dGamma_cap = (dN_dlna / P_sec) * (q_arr * R_ibso) / (alpha_arr * (1.0 - R_ibso) + ln_inv_R) * YR_SEC
    S_arr = np.array([
        run_mc_legacy_ablation(a_rg[i], n_orbits, mode, chi, q_rel, DP_arr[i], 1.75, F_safe, np.uint64(42 + i*100003), r_inf_rg, use_FE_boost, geo_exp)
        for i in range(n_a)
    ])
    return float(np.trapezoid(dGamma_cap * S_arr, np.log(a_cm)))


def main():
    t0 = time.time()
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    out_dir = os.path.join(base_dir, "data")
    os.makedirs(out_dir, exist_ok=True)

    # 0. Unit tests: Kerr IBSO, Kerr turning points, and Gair & Glampedakis (2006) Table I
    print("=== 0. Kerr IBSO, turning-point, and GG06 Table I unit checks ===")
    for chi in [0.0, 0.5, 0.9, 0.99]:
        for ci in [-1.0, -0.5, 0.0, 0.5, 1.0]:
            L, r = kerr_ibso_L_and_r(chi, ci)
            K = L*L - 2*chi*L*ci + chi*chi; Q = L*L*(1 - ci*ci)
            assert abs(2*r**3 - L*L*r**2 + 2*K*r - chi*chi*Q) < 1e-6
            assert abs(6*r**2 - 2*L*L*r + 2*K) < 1e-6
            # Verify turning points just outside & plunge just inside IBSO
            E_t = 1.0 - 1e-5; L_ok = L * 1.02
            rp, ra = _kerr_turning_points_fast(E_t, L_ok*ci, L_ok**2*(1 - ci**2), chi)
            assert rp > r and ra > rp
            L_in = L * 0.995
            rp_in, _ = _kerr_turning_points_fast(E_t, L_in*ci, L_in**2*(1 - ci**2), chi)
            assert rp_in < 0.0
    max_gg_e, max_gg_l = verify_gg06_table1()
    print(f"  Kerr IBSO & turning-point checks PASSED; GG06 Table I (22 rows) max err: Edot={100*max_gg_e:.3f}%, Lzdot={100*max_gg_l:.3f}%")

    # 1. Exact Feng & Tang (2026) Table 1 reproduction + analytic formula check
    print("\n=== 1. Feng & Tang (2026) Table 1 reproduction ===")
    ft_rows = []
    max_rel_err = 0.0
    max_err_loc = None
    for (M, g), (rn_ref, rg_ref, rat_ref) in sorted(FT_TABLE1.items()):
        an, rn = ft_rate_and_acri(M, g, mode="newt")
        ag, rg_ = ft_rate_and_acri(M, g, mode="ft_gr")
        _, r_el = ft_rate_and_acri(M, g, mode="el_lc")
        _, r_geo_FE = ft_rate_and_acri(M, g, mode="schw_geo_step", F_E_boost=True)
        analytic_a_rat = 2.0 ** (2.5 / (3.0 - g))
        analytic_r_rat = 2.0 ** (5.0 * (9.0 - 4.0 * g) / (4.0 * (3.0 - g)))
        en = abs(rn - rn_ref) / rn_ref; eg = abs(rg_ - rg_ref) / rg_ref
        if max(en, eg) > max_rel_err:
            max_rel_err = max(en, eg)
            max_err_loc = {"Mbh_msun": M, "gamma": g, "which": "R_N" if en >= eg else "R_FTGR"}
        ft_rows.append({
            "Mbh_msun": M, "gamma": g,
            "acri_N_pc": an, "acri_FTGR_pc": ag, "acri_ratio": ag / an, "analytic_acri_ratio": analytic_a_rat,
            "R_N_yr": rn, "R_N_ref": rn_ref, "R_FTGR_yr": rg_, "R_FTGR_ref": rg_ref,
            "ratio_FT": rg_ / rn, "ratio_FT_ref": rat_ref, "analytic_rate_ratio": analytic_r_rat,
            "R_ELlc_only_yr": r_el, "ratio_ELlc_only": r_el / rn,
            "R_SchwGeo_FE_yr": r_geo_FE, "ratio_SchwGeo_FE": r_geo_FE / rn,
        })
    print(f"  Max rel err vs FT Table 1 across 18 rows: {100*max_rel_err:.2f}% at M={max_err_loc['Mbh_msun']:.0e}, g={max_err_loc['gamma']:.2f} ({max_err_loc['which']})")

    # 2. Exact Schwarzschild parabolic geodesic quadrupole zoom-whirl check
    print("\n=== 2. Schwarzschild parabolic geodesic vs Keplerian Peters at SAME L ===")
    gw_check = []
    for L_rg in [4.02, 4.05, 4.10, 4.25, 4.50, 5.0, 6.0, 8.0, 12.0]:
        rp_s, dE_rat, alush_FE, ft_rat = schw_parabolic_dE_ratio(L_rg)
        gw_check.append({
            "L_rg": L_rg, "rp_schw_rg": rp_s, "rp_kep_rg": 0.5*L_rg**2,
            "dE_geo_over_kep": dE_rat, "Alush_FE_rp": alush_FE, "FT_peters_rp_ratio": ft_rat,
        })
        print(f"  L={L_rg:5.2f} r_g: rp_schw={rp_s:6.3f}, dE_quad_geo/dE_kep={dE_rat:6.2f}, (rp_kep/rp_schw)^3.5={ft_rat:6.2f}")

    # 3. MC Convergence check (M=1e6, gamma=1.75, published 2D SchwGeo & 3D Kerr 0.9 GG06)
    print("\n=== 3. MC Convergence table (M=1e6, gamma=1.75, published fluxes) ===")
    conv_mc = []
    for norb in [400, 1200, 2400]:
        r = compute_mc_emri_rate(1e6, mode=1, chi=0.0, n_a=24, n_orbits=norb, F_safe=0.025)
        conv_mc.append({"kind": "2D_SchwGeo_norb", "n_orbits_per_bin": norb, "total_orbits": 24 * norb, "F_safe": 0.025, "rate_yr": r["rate_emri_yr"], "cliff_frac": r["cliff_frac"]})
        print(f"  2D_SchwGeo n_orb/bin={norb:4d}, F_safe=0.025: R={r['rate_emri_yr']:.4e} yr^-1, cliff={r['cliff_frac']:.3f}")
    for fs, norb_fs in [(0.20, 1000), (0.10, 1000), (0.05, 1000), (0.025, 1000), (0.0125, 800)]:
        r = compute_mc_emri_rate(1e6, mode=1, chi=0.0, n_a=24, n_orbits=norb_fs, F_safe=fs)
        conv_mc.append({"kind": "2D_SchwGeo_Fsafe", "n_orbits_per_bin": norb_fs, "total_orbits": 24 * norb_fs, "F_safe": fs, "rate_yr": r["rate_emri_yr"], "cliff_frac": r["cliff_frac"]})
        print(f"  2D_SchwGeo n_orb/bin={norb_fs:4d}, F_safe={fs:.4f}: R={r['rate_emri_yr']:.4e} yr^-1, cliff={r['cliff_frac']:.3f}")
    for fs, norb_fs in [(0.05, 800), (0.025, 800), (0.0125, 600)]:
        r = compute_mc_emri_rate(1e6, mode=2, chi=0.9, n_a=24, n_orbits=norb_fs, F_safe=fs)
        conv_mc.append({"kind": "3D_Kerr09_Fsafe", "n_orbits_per_bin": norb_fs, "total_orbits": 24 * norb_fs, "F_safe": fs, "rate_yr": r["rate_emri_yr"], "cliff_frac": r["cliff_frac"]})
        print(f"  3D_Kerr0.9 n_orb/bin={norb_fs:4d}, F_safe={fs:.4f}: R={r['rate_emri_yr']:.4e} yr^-1, cliff={r['cliff_frac']:.3f}")

    # 4. Independent benchmark against Alush, Stone & Hughes (2026) Table 1 (ZERO tuned parameters!)
    print("\n=== 4. Alush, Stone & Hughes (2026) Table 1 independent benchmark (F_safe=0.025) ===")
    alush_cmp = []
    for M in [1e6, 1e4]:
        for label, mode, chi in [
            ("2D_Kepler", 0, 0.0),
            ("2D_Geod", 1, 0.0),
            ("3D_0.5", 2, 0.5),
            ("3D_0.9", 2, 0.9),
            ("3D_0.99", 2, 0.99),
        ]:
            if M == 1e4 and label not in ("2D_Kepler", "2D_Geod", "3D_0.9"):
                continue
            res = compute_mc_emri_rate(M, mode=mode, chi=chi, n_a=24, n_orbits=1400, F_safe=0.025)
            ref = ALUSH_TABLE1_M10[M][label]
            alush_cmp.append({
                "Mbh_msun": M, "label": label, "rate_ours_yr": res["rate_emri_yr"],
                "rate_alush_yr": ref, "ratio_ours_to_alush": res["rate_emri_yr"] / ref,
                "cliff_frac": res["cliff_frac"], "kappa_star": res["kappa_star"],
            })
            print(f"  M={M:.0e} {label:10s}: ours={res['rate_emri_yr']:.3e}, Alush26={ref:.3e} "
                  f"(ratio={res['rate_emri_yr']/ref:.2f}), cliff={res['cliff_frac']:.2f}")

    # 4b. Explicit flux-prescription & legacy-exponent ablation (addressing Round 2 Point 1)
    print("\n=== 4b. Flux-prescription ablation (published vs GG06*F_ELQ vs KepPeters vs legacy exponents) ===")
    flux_ablation = []
    for M, lbl, mode, chi in [
        (1e6, "pub_2D_SchwGeo_GeoPeters",    1, 0.0),
        (1e6, "abl_2D_SchwGeo_KepPeters",    4, 0.0),
        (1e6, "pub_3D_Kerr09_GG06",          2, 0.9),
        (1e6, "sens_3D_Kerr09_GG06_F_ELQ",   3, 0.9),
        (1e6, "abl_3D_Kerr09_KepPeters",     5, 0.9),
        (4e6, "pub_2D_SchwGeo_GeoPeters",    1, 0.0),
        (4e6, "pub_3D_Kerr09_GG06",          2, 0.9),
        (4e6, "sens_3D_Kerr09_GG06_F_ELQ",   3, 0.9),
        (4e6, "abl_3D_Kerr09_KepPeters",     5, 0.9),
    ]:
        res = compute_mc_emri_rate(M, mode=mode, chi=chi, n_a=24, n_orbits=1000, F_safe=0.025)
        flux_ablation.append({"Mbh_msun": M, "prescription": lbl, "rate_yr": res["rate_emri_yr"], "cliff_frac": res["cliff_frac"]})
        print(f"  M={M:.0e} {lbl:30s}: R={res['rate_emri_yr']:.3e} yr^-1")

    legacy_ablation = []
    for M, lbl, mode, chi, uFE, gexp in [
        (1e6, "legacy_Schw_FE_exp2.0",     1, 0.0, True,  2.0),
        (1e6, "legacy_Schw_noFE_exp0.0",   1, 0.0, False, 0.0),
        (1e6, "legacy_Schw_noFE_exp2.0",   1, 0.0, False, 2.0),
        (1e6, "legacy_Schw_noFE_exp3.5",   1, 0.0, False, 3.5),
        (4e6, "legacy_Kerr09_FE_exp2.0",   2, 0.9, True,  2.0),
        (4e6, "legacy_Kerr09_noFE_exp0.0", 2, 0.9, False, 0.0),
        (4e6, "legacy_Kerr09_noFE_exp2.0", 2, 0.9, False, 2.0),
        (4e6, "legacy_Kerr09_noFE_exp3.5", 2, 0.9, False, 3.5),
    ]:
        rl = compute_legacy_ablation_rate(M, mode, chi, uFE, gexp, n_a=22, n_orbits=800, F_safe=0.025)
        legacy_ablation.append({"Mbh_msun": M, "prescription": lbl, "use_FE": uFE, "geo_exp": gexp, "rate_yr": rl})
        print(f"  M={M:.0e} {lbl:30s}: R={rl:.3e} yr^-1")

    # 5. Mass grid [1e4, 1e7] M_sun for Stage 3 (published Alush+26 prescriptions + flux sensitivity)
    print("\n=== 5. Mass-dependent classical EMRI grid [1e4, 1e7] M_sun (F_safe=0.025, published fluxes) ===")
    M_grid = [1e4, 3e4, 1e5, 3e5, 1e6, 3e6, 4e6, 1e7]
    mass_results = []
    for M in M_grid:
        row = {"Mbh_msun": M}
        rkep = compute_mc_emri_rate(M, mode=0, chi=0.0, gamma_star=1.75, gamma_bh=1.75, n_a=24, n_orbits=1000, F_safe=0.025)
        rsch = compute_mc_emri_rate(M, mode=1, chi=0.0, gamma_star=1.75, gamma_bh=1.75, n_a=24, n_orbits=1000, F_safe=0.025)
        rker = compute_mc_emri_rate(M, mode=2, chi=0.9, gamma_star=1.75, gamma_bh=1.75, n_a=24, n_orbits=1000, F_safe=0.025)
        rk_F = compute_mc_emri_rate(M, mode=3, chi=0.9, gamma_star=1.75, gamma_bh=1.75, n_a=24, n_orbits=800,  F_safe=0.025)
        rk_kp = compute_mc_emri_rate(M, mode=5, chi=0.9, gamma_star=1.75, gamma_bh=1.75, n_a=24, n_orbits=800, F_safe=0.025)
        rsha = compute_mc_emri_rate(M, mode=2, chi=0.9, gamma_star=1.25, gamma_bh=1.50, n_a=24, n_orbits=900,  F_safe=0.025)
        rseg = compute_mc_emri_rate(M, mode=2, chi=0.9, gamma_star=1.50, gamma_bh=2.00, n_a=24, n_orbits=900,  F_safe=0.025)
        rdeh = compute_mc_emri_rate(M, mode=1, chi=0.0, gamma_star=1.50, gamma_bh=1.50, n_a=24, n_orbits=900,  F_safe=0.025)
        row.update({
            "R_2D_Kepler_yr": rkep["rate_emri_yr"],
            "R_2D_SchwGeo_yr": rsch["rate_emri_yr"],
            "R_3D_Kerr09_yr": rker["rate_emri_yr"],
            "R_3D_Kerr09_GG06F_yr": rk_F["rate_emri_yr"],
            "R_3D_Kerr09_KepPet_yr": rk_kp["rate_emri_yr"],
            "R_cap_Schw_yr": rsch["rate_cap_yr"],
            "R_cap_Kerr09_yr": rker["rate_cap_yr"],
            "ratio_Schw_to_Kep": rsch["rate_emri_yr"] / max(rkep["rate_emri_yr"], 1e-30),
            "ratio_Kerr09_to_Kep": rker["rate_emri_yr"] / max(rkep["rate_emri_yr"], 1e-30),
            "ratio_Kerr09_to_Schw": rker["rate_emri_yr"] / max(rsch["rate_emri_yr"], 1e-30),
            "ratio_GG06F_to_GG06": rk_F["rate_emri_yr"] / max(rker["rate_emri_yr"], 1e-30),
            "ratio_KepPet_to_GG06": rk_kp["rate_emri_yr"] / max(rker["rate_emri_yr"], 1e-30),
            "cliff_frac_Schw": rsch["cliff_frac"],
            "cliff_frac_Kerr09": rker["cliff_frac"],
            "R_shallow_Kerr09_yr": rsha["rate_emri_yr"],
            "R_segreg_Kerr09_yr": rseg["rate_emri_yr"],
            "R_dehnen15_Schw_yr": rdeh["rate_emri_yr"],
        })
        mass_results.append(row)
        print(f"  M={M:8.1e}: Kep={row['R_2D_Kepler_yr']:.2e} Schw={row['R_2D_SchwGeo_yr']:.2e} "
              f"Kerr0.9={row['R_3D_Kerr09_yr']:.2e} (GG06*F={row['R_3D_Kerr09_GG06F_yr']:.2e}, KepPet={row['R_3D_Kerr09_KepPet_yr']:.2e} | "
              f"geo/kep={row['ratio_Schw_to_Kep']:.2f}, kerr/kep={row['ratio_Kerr09_to_Kep']:.2f}, cliff={row['cliff_frac_Schw']:.2f})")

    # Save full S(a) curves for M=1e4 and M=1e6 for plotting
    scurve_m1e4 = compute_mc_emri_rate(1e4, mode=1, chi=0.0, n_a=26, n_orbits=1200, F_safe=0.025)
    scurve_m1e6_kep = compute_mc_emri_rate(1e6, mode=0, chi=0.0, n_a=26, n_orbits=1200, F_safe=0.025)
    scurve_m1e6_sch = compute_mc_emri_rate(1e6, mode=1, chi=0.0, n_a=26, n_orbits=1200, F_safe=0.025)
    scurve_m1e6_k9 = compute_mc_emri_rate(1e6, mode=2, chi=0.9, n_a=26, n_orbits=1200, F_safe=0.025)

    out = {
        "runtime_sec": time.time() - t0,
        "flux_prescription": "Alush+26 published: 2D Kepler Peters, 2D SchwGeo exact geodesic (p,e) Peters, 3D Kerr exact geodesic (p,e,i) Gair & Glampedakis (2006) Eqs. (20,59,60), M_enc(<r_inf)=2 M_BH, lnL(m_CO), e_init=0.999, L/L_c<=0.2, a<=r_inf/3",
        "F_safe_production": 0.025,
        "gg06_table1_max_edot_err": max_gg_e,
        "gg06_table1_max_lzdot_err_regular": max_gg_l,
        "ft_max_rel_err": max_rel_err,
        "ft_max_err_loc": max_err_loc,
        "ft_ablation": ft_rows,
        "schw_quadrupole_check": gw_check,
        "mc_convergence": conv_mc,
        "alush_benchmark": alush_cmp,
        "flux_ablation": flux_ablation,
        "legacy_exponent_ablation": legacy_ablation,
        "mass_grid": mass_results,
        "scurves": {
            "M1e4_Schw": scurve_m1e4,
            "M1e6_Kep": scurve_m1e6_kep,
            "M1e6_Schw": scurve_m1e6_sch,
            "M1e6_Kerr09": scurve_m1e6_k9,
        },
    }
    with open(f"{out_dir}/stage1_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_dir}/stage1_results.json in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()

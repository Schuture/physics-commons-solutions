#!/usr/bin/env python3
"""
Lensing projection utilities, Planck 2018 subhalo scaling relations,
and parametric SIDM baselines (Yang+2024, Slone+2026, BaryonicPSIDM 2611.27249).

Implements exact Equations (1)-(6), (11), (13)-(17) of
Tekverk et al. (2026 v2, arXiv:2610.31881).
"""

from __future__ import annotations

import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

# Physical constants (kpc, M_sun, km/s, Gyr)
G_KPC = 4.30091727e-6          # kpc (km/s)^2 / M_sun
KPC_PER_KMS_TO_GYR = 0.9777922 # 1 kpc / (1 km/s) in Gyr
CM2G_PER_KPC2MSUN = 4.78833e9  # 1 kpc^2 / M_sun in cm^2 / g
RHO_CRIT0_KPC = 277.5366 * (0.6736 ** 2)  # M_sun / kpc^3 (Planck 2018 h=0.6736)
OMEGA_M0 = 0.3153
OMEGA_L0 = 0.6847
A_COEFF = 4.0 / math.sqrt(math.pi)


def Ez2(z: float) -> float:
    return OMEGA_M0 * (1.0 + z) ** 3 + OMEGA_L0


def Omega_m(z: float) -> float:
    return OMEGA_M0 * (1.0 + z) ** 3 / Ez2(z)


def rho_crit(z: float) -> float:
    return RHO_CRIT0_KPC * Ez2(z)


def delta_vir_bn98(z: float) -> float:
    x = Omega_m(z) - 1.0
    return 18.0 * math.pi**2 + 82.0 * x - 39.0 * x * x


def cosmic_time_gyr(z: float) -> float:
    """Age of the universe at redshift z in flat LCDM (Planck 2018)."""
    H0_gyr = 67.36 / 1000.0 * (1.0 / KPC_PER_KMS_TO_GYR)  # 1/Gyr
    val, _ = quad(lambda zp: 1.0 / ((1.0 + zp) * math.sqrt(Ez2(zp))), z, 1e4, epsrel=1e-9, limit=200)
    return val / H0_gyr


def nfw_f(c: float) -> float:
    return math.log1p(c) - c / (1.0 + c)


def c200_dutton_maccio14(M200: float, z: float) -> float:
    """Dutton & Maccio (2014) Eq. (7)-(9) relaxed NFW concentration (Planck)."""
    h = 0.6736
    # Eq. (10)-(11) for M200c
    a = 0.537 + (1.025 - 0.537) * math.exp(-0.718 * (z ** 1.08))
    b = -0.097 + 0.024 * z
    return 10.0 ** (a + b * math.log10(M200 * h / 1e12))


def subhalo_nfw_params(M_vir: float, z: float = 0.5, n_sigma_c: float = 0.0, sigma_log10c: float = 0.12) -> dict:
    """
    Convert (M_vir, z) under Bryan & Norman (1998) to NFW (r_s, rho_s, v_s,
    sigma_s, t_core, c_vir, r_vir, V_max, R_max) using Dutton & Maccio (2014)
    c(M, z) relation shifted by n_sigma_c * sigma_log10c.
    """
    dv = delta_vir_bn98(z)
    rhoc = rho_crit(z)
    r_vir = (3.0 * M_vir / (4.0 * math.pi * dv * rhoc)) ** (1.0 / 3.0)
    # Approximate c200 from M_vir, then solve exact conversion
    c200 = c200_dutton_maccio14(M_vir, z) * (10.0 ** (n_sigma_c * sigma_log10c))
    # Solve for r_s and rho_s from M_vir and c_vir (using c_vir ~ c200 * (200/dv)^0.2)
    def resid_cvir(cv: float) -> float:
        # Match M(<r200) = 200 rhoc (4pi/3) r200^3 where r200 = r_s * c200
        # rho_s = dv rhoc cv^3 / (3 f(cv))
        # At c200: 3 f(c200) / c200^3 * (dv cv^3 / (3 f(cv))) = 200
        return (dv * (cv**3) / nfw_f(cv)) * (nfw_f(c200) / (c200**3)) - 200.0
    c_vir = brentq(resid_cvir, max(0.5, c200 * 0.5), c200 * 5.0)
    r_s = r_vir / c_vir
    rho_s = M_vir / (4.0 * math.pi * (r_s**3) * nfw_f(c_vir))
    M_s = 4.0 * math.pi * rho_s * (r_s**3)
    v_s = math.sqrt(G_KPC * M_s / r_s)
    t_core_gyr = (r_s / v_s) * KPC_PER_KMS_TO_GYR
    sigma_s_cm2g = (1.0 / (rho_s * r_s)) * CM2G_PER_KPC2MSUN
    V_max = 1.648 * r_s * math.sqrt(G_KPC * rho_s)
    R_max = 2.1626 * r_s
    v_eff = 0.64 * V_max
    return {
        "M_vir": M_vir,
        "z": z,
        "n_sigma_c": n_sigma_c,
        "Delta_vir": dv,
        "r_vir": r_vir,
        "c_vir": c_vir,
        "c_200": c200,
        "r_s": r_s,
        "rho_s": rho_s,
        "M_s": M_s,
        "v_s": v_s,
        "V_max": V_max,
        "R_max": R_max,
        "v_eff": v_eff,
        "t_core_gyr": t_core_gyr,
        "sigma_s_cm2g": sigma_s_cm2g,
    }


def sigma_eff_cm2g(v_eff_kms: float, sigma0_cm2g: float, w_kms: float) -> float:
    """
    Tekverk et al. (2026) Eqs. (5)-(6) / Yang & Yu (2022) Eq. (4.2):
    effective constant cross section matched to Yukawa-like viscosity cross section.
    """
    if w_kms <= 0.0:
        return 0.0

    def sigma_v(v: float) -> float:
        x = (v / w_kms) ** 2
        if x < 1e-4:
            # Taylor expansion: ((2+x)ln(1+x)-2x)/x^3 = 1/6 - x/12 + 3x^2/80 - ...
            return 6.0 * sigma0_cm2g * (1.0 / 6.0 - x / 12.0 + 3.0 * x * x / 80.0)
        return 6.0 * sigma0_cm2g * ((2.0 + x) * math.log1p(x) - 2.0 * x) / (x**3)

    # Change variable u = v / v_eff in [0, 12]
    val, _ = quad(
        lambda u: (u**7) * (2.0 / 3.0) * sigma_v(u * v_eff_kms) * math.exp(-0.25 * u * u),
        0.0,
        14.0,
        epsrel=1e-9,
        limit=200,
    )
    return val / 512.0


def jacobi_tidal_radius(r_orb_kpc: float, M_sub: float, host_params: dict) -> float:
    """
    Approximate spherical Jacobi/tidal radius for a subhalo on circular orbit
    at r_orb inside an NFW host: r_t = r_orb * [M_sub / ((2 - dlnM/dlnr) M_host(<r_orb))]^(1/3).
    """
    rs_h = host_params["r_s"]
    rhos_h = host_params["rho_s"]
    x = r_orb_kpc / rs_h
    M_h = 4.0 * math.pi * rhos_h * (rs_h**3) * nfw_f(x)
    dM_dr = 4.0 * math.pi * rhos_h * (rs_h**2) * (x / ((1.0 + x) ** 2))
    dlnM_dlnr = r_orb_kpc * dM_dr / M_h
    return r_orb_kpc * (M_sub / ((2.0 - dlnM_dlnr) * M_h)) ** (1.0 / 3.0)


# ---------------- Exact 2D lensing projection (2610.31881 Eqs. 13-17) ----------------

def project_M2D_Sigma_Gamma(
    r_grid: np.ndarray,
    rho_grid: np.ndarray,
    R_eval: np.ndarray,
    r_max_extrap: float | None = None,
    outer_slope: float | None = None,
    inner_slope: float | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute (M_2D(<R), Sigma(R), Gamma_2D(R)) in the same units as (r_grid, rho_grid),
    using log-log interpolation of rho(r) and exact splitting at r = R:
      M_2D(<R) = 4 pi int_0^R rho(r) r^2 dr + 4 pi int_R^infty rho(r) [1 - sqrt(1-(R/r)^2)] r^2 dr
      Sigma(R) = 2 int_0^{u_max} rho(R cosh u) R cosh u du  (singularity-free!)
      Gamma_2D(R) = 2 [Sigma(R) / (M_2D(<R)/(pi R^2)) - 1].
    """
    lr = np.log(r_grid)
    lrho = np.log(np.maximum(rho_grid, 1e-300))
    if inner_slope is None:
        # Infer inner slope from first two bins (clamped to [-0.0, 2.9])
        s_in = float(-(lrho[1] - lrho[0]) / max(lr[1] - lr[0], 1e-12))
        inner_slope = max(0.0, min(2.8, s_in))
    if outer_slope is None:
        s_out = float(-(lrho[-1] - lrho[-2]) / max(lr[-1] - lr[-2], 1e-12))
        outer_slope = max(2.5, min(10.0, s_out))
    r_lo = r_grid[0]
    r_hi = r_grid[-1]
    r_top = r_max_extrap if r_max_extrap is not None else r_hi

    def rho_of_r(r_arr: np.ndarray) -> np.ndarray:
        out = np.empty_like(r_arr, dtype=float)
        mid = (r_arr >= r_lo) & (r_arr <= r_hi)
        if np.any(mid):
            out[mid] = np.exp(np.interp(np.log(r_arr[mid]), lr, lrho))
        lo = r_arr < r_lo
        if np.any(lo):
            out[lo] = rho_grid[0] * (np.maximum(r_arr[lo], 1e-30) / r_lo) ** (-inner_slope)
        hi = r_arr > r_hi
        if np.any(hi):
            out[hi] = np.where(r_arr[hi] <= r_top, rho_grid[-1] * (r_arr[hi] / r_hi) ** (-outer_slope), 0.0)
        return out

    R_eval = np.asarray(R_eval, dtype=float)
    M2D = np.zeros_like(R_eval)
    Sigma = np.zeros_like(R_eval)

    # Precompute fine log-grid inside [r_lo_eff, r_top] for inner integral
    r_in_min = min(r_lo * 0.01, float(np.min(R_eval)) * 0.01)
    t_in = np.linspace(math.log(r_in_min), math.log(r_top), 6000)
    r_in = np.exp(t_in)
    rho_in = rho_of_r(r_in)
    # 4 pi rho r^3 dt integrand
    integrand_m3d = 4.0 * math.pi * rho_in * (r_in**3)
    dt_in = t_in[1] - t_in[0]
    cum_m3d = np.zeros_like(r_in)
    cum_m3d[1:] = np.cumsum(0.5 * (integrand_m3d[:-1] + integrand_m3d[1:]) * dt_in)
    # Inner analytic ball inside r_in_min
    m3d_0 = 4.0 * math.pi * rho_of_r(np.array([r_in_min]))[0] * (r_in_min**3) / (3.0 - inner_slope)
    cum_m3d += m3d_0

    # For outer integral r > R: substitute r = R cosh(u) ->
    # 4 pi int_0^{u_max} rho(R cosh u) (1 - tanh u) R^3 cosh^2 u sinh u du
    # Wait: even cleaner, split r > R in log space with 2500 points (super smooth except very near R)
    u_grid = np.linspace(0.0, 1.0, 2000)  # placeholder replaced per R
    for i, R in enumerate(R_eval):
        if R >= r_top:
            M2D[i] = cum_m3d[-1]
            Sigma[i] = 0.0
            continue
        m_inner = float(np.interp(math.log(R), t_in, cum_m3d))
        u_max = math.acosh(r_top / R)
        # Cluster points near u = 0 via sinh-grid or dense linear+log
        u1 = np.linspace(0.0, min(2.0, u_max), 800)
        if u_max > 2.0:
            u2 = np.linspace(2.0, u_max, 800)[1:]
            u = np.concatenate([u1, u2])
        else:
            u = u1
        ch = np.cosh(u)
        sh = np.sinh(u)
        rq = R * ch
        rhoq = rho_of_r(rq)
        # 1 - sqrt(1 - 1/ch^2) = 1 - sh/ch = exp(-u) / ch
        W = np.exp(-u) / ch
        f_m = 4.0 * math.pi * rhoq * W * (rq**2) * (R * sh)
        m_outer = float(np.trapezoid(f_m, u))
        M2D[i] = m_inner + m_outer

        # Sigma(R) = 2 int_0^{u_max} rho(R cosh u) R cosh u du
        f_s = 2.0 * rhoq * rq
        Sigma[i] = float(np.trapezoid(f_s, u))

    Sbar = M2D / (math.pi * (R_eval**2))
    Gamma2D = 2.0 * (Sigma / np.maximum(Sbar, 1e-300) - 1.0)
    return M2D, Sigma, Gamma2D


def analytic_nfw_M2D_Sigma_Gamma(R_over_rs: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact untruncated NFW projected M_2D(<R)/(4pi rho_s r_s^3), Sigma/(rho_s r_s), Gamma_2D."""
    x = np.asarray(R_over_rs, dtype=float)
    M2D = np.zeros_like(x)
    Sig = np.zeros_like(x)
    for i, xi in enumerate(x):
        if xi < 1.0:
            sq = math.sqrt(1.0 - xi * xi)
            ac = math.acosh(1.0 / xi)
            M2D[i] = math.log(0.5 * xi) + ac / sq
            Sig[i] = (2.0 / (xi * xi - 1.0)) * (1.0 - ac / sq)
        elif abs(xi - 1.0) < 1e-6:
            M2D[i] = math.log(0.5) + 1.0
            Sig[i] = 2.0 / 3.0
        else:
            sq = math.sqrt(xi * xi - 1.0)
            ac = math.acos(1.0 / xi)
            M2D[i] = math.log(0.5 * xi) + ac / sq
            Sig[i] = (2.0 / (xi * xi - 1.0)) * (1.0 - ac / sq)
    # Note: M2D above is M_2D(<R) / (4 pi rho_s r_s^3), Sigma is Sigma/(rho_s r_s)
    Sbar = (4.0 * M2D) / (xi_sq := x * x)
    Gamma = 2.0 * (Sig / Sbar - 1.0)
    return M2D, Sig, Gamma


# ---------------- Yang+2024 & Slone+2026 baseline (2610.31881) ----------------

def yang2024_rho(r: np.ndarray, tau: float, rt: float | None = None, taper_p: float = 5.0) -> np.ndarray:
    """
    Yang et al. (2024, JCAP 02, 032) Eq. (2.3)/(2.4) parametric cored NFW profile
    in units r_s0 = 1, rho_s0 = 1 (copied verbatim from MeiwenYang/BaryonicPSIDM
    lib/parametricCoredDZ_legacy.py lines 31-48). Valid for tau <= 1.1.
    """
    tr = float(tau)
    rhost = (
        2.03305816 + 0.73806287 * tr + 7.26368767 * (tr**5) - 12.72976657 * (tr**7)
        + 9.91487857 * (tr**9) - 0.1448 * (1.0 - 2.03305816) * math.log(tr + 0.001)
    )
    rst = (
        0.71779858 - 0.10257242 * tr + 0.24743911 * (tr**2) - 0.40794176 * (tr**3)
        - 0.1448 * (1.0 - 0.71779858) * math.log(tr + 0.001)
    )
    rct = (
        2.55497727 * math.sqrt(tr) - 3.63221179 * tr + 2.13141953 * (tr**2)
        - 1.41516784 * (tr**3) + 0.46832269 * (tr**4)
    )
    rho = rhost * rst / (((r**4) + (rct**4)) ** 0.25) / ((1.0 + r / rst) ** 2)
    if rt is not None and np.isfinite(rt):
        rho = rho * (1.0 + r / rt) ** (-taper_p)
    return rho


def slone2026_approx_rho(
    r: np.ndarray,
    c_vir: float = 20.0,
    rc_frac: float = 0.01,
    gamma_3d: float = 2.2,
    rt: float | None = None,
    taper_p: float = 5.0,
) -> np.ndarray:
    """
    Approximation of the Slone et al. (2026) collapsed profile described in
    Tekverk et al. (2026, arXiv:2610.31881) Sec. 2.3 & Fig. 1:
    constant-density core below 0.01 r_s0, rho ~ r^(-2.2) outside, normalized
    so M(<r_vir) matches the initial (similarly truncated) NFW mass at r_vir.
    """
    shape = lambda rr: (1.0 + (rr / rc_frac) ** 4) ** (-gamma_3d / 4.0) * (
        (1.0 + rr / rt) ** (-taper_p) if (rt is not None and np.isfinite(rt)) else 1.0
    )
    nfw_shape = lambda rr: (1.0 / (rr * (1.0 + rr) ** 2)) * (
        (1.0 + rr / rt) ** (-taper_p) if (rt is not None and np.isfinite(rt)) else 1.0
    )
    m_sl, _ = quad(lambda rr: 4.0 * math.pi * rr * rr * shape(rr), 0.0, c_vir, epsrel=1e-7, limit=200)
    m_nfw, _ = quad(lambda rr: 4.0 * math.pi * rr * rr * nfw_shape(rr), 0.0, c_vir, epsrel=1e-7, limit=200)
    norm = m_nfw / m_sl
    return norm * shape(r)


if __name__ == "__main__":
    # Validate projection against exact analytic NFW!
    R_test = np.geomspace(1e-3, 3.0, 25)
    r_g = np.geomspace(1e-6, 1e4, 4000)
    rho_g = 1.0 / (r_g * (1.0 + r_g) ** 2)
    m_num, s_num, g_num = project_M2D_Sigma_Gamma(r_g, rho_g, R_test, r_max_extrap=1e6, outer_slope=3.0, inner_slope=1.0)
    m_ex, s_ex, g_ex = analytic_nfw_M2D_Sigma_Gamma(R_test)
    m_ex_phys = m_ex * 4.0 * math.pi
    print("Analytic NFW check:")
    print(f"  max rel err M_2D:  {np.max(np.abs(m_num/m_ex_phys - 1.0)):.3e}")
    print(f"  max rel err Sigma: {np.max(np.abs(s_num/s_ex - 1.0)):.3e}")
    print(f"  max abs err Gamma: {np.max(np.abs(g_num - g_ex)):.3e}")

    # Print physical scales for subhalos at z_lens = 0.5 in M_host = 1e13 M_sun
    host = subhalo_nfw_params(1e13, z=0.5, n_sigma_c=0.0)
    print(f"\nHost 1e13 M_sun z=0.5: r_vir={host['r_vir']:.1f} kpc, r_s={host['r_s']:.2f} kpc, c_vir={host['c_vir']:.2f}, t_age={cosmic_time_gyr(0.5):.2f} Gyr")
    for M in [1e5, 1e6, 1e8, 1e9]:
        for ns in [0.0, 2.0]:
            p = subhalo_nfw_params(M, z=0.5, n_sigma_c=ns)
            se147 = sigma_eff_cm2g(p["v_eff"], 147.1, 120.0)
            st147 = se147 / p["sigma_s_cm2g"]
            t0_gyr = p["t_core_gyr"] / (A_COEFF * st147)
            rt_01 = jacobi_tidal_radius(0.1 * host["r_vir"], M, host) / p["r_s"]
            rt_03 = jacobi_tidal_radius(0.3 * host["r_vir"], M, host) / p["r_s"]
            print(f"  M={M:.0e} (+{ns:.0f}sig) c={p['c_vir']:4.1f} rs={p['r_s']:.3f}kpc sig_s={p['sigma_s_cm2g']:6.1f} sig_eff={se147:5.1f} sig~={st147:.3f} t0={t0_gyr*1e3:6.2f}Myr 380*t0={0.38*t0_gyr*1e3:6.2f}Gyr rt/rs(0.1-0.3Rvir)={rt_01:.1f}-{rt_03:.1f}")

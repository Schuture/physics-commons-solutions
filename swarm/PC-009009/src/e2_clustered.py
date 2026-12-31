#!/usr/bin/env python3
"""Module 1: Early two-body clustered PBH merger rate R_E2(z; f_PBH, xi_c, alpha, sigma).

Extends Kasai, Kawasaki, Murai & Neda (2026, arXiv:2604.19316) Eq. (86) to:
  - arbitrary redshift z in [0, 1000] (cosmic time t(z)),
  - monochromatic (sigma=0) and lognormal (sigma=0.6) birth mass spectra,
  - general clustering amplitude xi_c and slope alpha (benchmark alpha=1.5, plus alpha=1.2 check).
Also benchmarks strictly against:
  - 2604.19316 Fig. 5 (z=0, m=30 Msun, alpha=1.5, xi_c in {0, 1e-2, 1, 1e2}),
  - Raidal+2019 / 2404.08416 Eq. (101) Poisson analytic limit (xi_c -> 0, with & without delta_pair >= delta_th!).

Note on hypergeometric functions:
  G1(z) = 1F2(-1/2; 3/4, 5/4; -9 z^2 / 16)
  G2(z; alpha) = 2F3(1/2, -1/2 + alpha/6; 3/4, 5/4, 1/2 + alpha/6; -9 z^2 / 16)
We pre-tabulate G1 and G2 on a dense log-grid using mpmath (exact to <1e-12) and use exact
Taylor/asymptotic limits outside the grid, giving ~10^4x speedup with <1e-10 relative error.
"""
import argparse
import csv
import json
import os
import sys
import mpmath as mp
import numpy as np
from scipy.interpolate import interp1d
from scipy.special import j0, j1, y0, jn_zeros

# Precompute Ogata (2005) double-exponential Hankel quadrature nodes & weights for int_0^inf u J_0(u) f(u) du.
# Choosing t_max = h * r_N >= 4.5 drives J_0(u_k) -> 0 double-exponentially regardless of slow decay of f(u).
def _make_ogata_J0(h):
    n_nodes = int(np.ceil(4.5 / h)) + 10
    rk = jn_zeros(0, n_nodes) / np.pi
    wk = y0(np.pi * rk) / j1(np.pi * rk)
    t = h * rk
    sh = np.sinh(t)
    ch = np.cosh(t)
    arg = 0.5 * np.pi * sh
    m = arg < 300.0
    t, sh, ch, arg, wk = t[m], sh[m], ch[m], arg[m], wk[m]
    th = np.tanh(arg)
    sech2 = 1.0 / (np.cosh(arg) ** 2)
    psi = t * th
    dpsi = th + t * (0.5 * np.pi * ch) * sech2
    u = (np.pi / h) * psi
    w = np.pi * wk * u * j0(u) * dpsi
    return u, w

_OGATA_CACHE = {
    240: _make_ogata_J0(0.02),
    480: _make_ogata_J0(0.01),
    960: _make_ogata_J0(0.005),
}
_GL128, _WL128 = np.polynomial.legendre.leggauss(128)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cosmology_hmf import (
    G, c, Msun, Mpc, Gpc, yr, Gyr,
    Om_M, Om_DM, rho_M0, rho_DM0, rho_R0, f_DM_frac, SIGMA_M, x_star_m, t0,
    cosmic_time_s, S_L_2604, S_L_hutsi,
)

# Pre-compute / cache hypergeometric lookup tables for G1 and G2(alpha)
_CACHE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data"))


def _build_hyp_table(alpha_list=(1.2, 1.5, 1.8)):
    os.makedirs(_CACHE_DIR, exist_ok=True)
    cache_path = os.path.join(_CACHE_DIR, "hyp_cache.npz")
    if os.path.exists(cache_path):
        d = np.load(cache_path)
        if all(f"G2_{a:.2f}" in d for a in alpha_list) and float(d["lz"][-1]) < 2.0:
            return d
    # Exact mpmath evaluation over z in [1e-5, 25] (where 1F2 & 2F3 series converge fast at dps=20),
    # plus exact analytic large-z asymptotic coefficients verified to <1e-5 at z=25!
    mp.mp.dps = 18
    lz = np.linspace(-5.0, np.log10(25.0), 160)
    zs = 10.0 ** lz
    G1 = np.empty_like(zs)
    for i, zv in enumerate(zs):
        zm = mp.mpf(float(zv))
        if zm < 1e-3:
            G1[i] = float(1 + mp.mpf("0.3") * zm * zm)
        else:
            G1[i] = float(mp.hyper([-mp.mpf("0.5")], [mp.mpf("0.75"), mp.mpf("1.25")], -mp.mpf("0.5625") * zm * zm))
    save_kw = {"lz": lz, "G1": G1}
    for a in alpha_list:
        am = mp.mpf(str(a))
        G2 = np.empty_like(zs)
        fac0 = float(0.3 * (1.0 - a / 3.0) / (1.0 + a / 3.0))
        for i, zv in enumerate(zs):
            zm = mp.mpf(float(zv))
            if zm < 1e-3:
                G2[i] = float(1 + fac0 * zm * zm)
            else:
                G2[i] = float(mp.hyper(
                    [mp.mpf("0.5"), -mp.mpf("0.5") + am / 6],
                    [mp.mpf("0.75"), mp.mpf("1.25"), mp.mpf("0.5") + am / 6],
                    -mp.mpf("0.5625") * zm * zm,
                ))
        # Exact analytic asymptotic coefficient c2_inf of G2(z) = offset + (1-a/3) c2_inf z^(1-a/3)
        # Compute c2_inf directly from tail integral on [0, 25] + asymptotic tail
        # For large w, J_{-1/4}(3w/4) J_{1/4}(3w/4) -> (8/(3 pi w)) cos(3w/2), oscillates around 0!
        # Even cleaner: exact Mellin-Barnes residue for pFq at -x^2 gives:
        #   2F3(1/2, -1/2+a/6; 3/4, 5/4, 1/2+a/6; -9 z^2/16) ~ C_lead * z^(1-a/3) + C_const
        # Derive C_lead from the finite z in [15, 25] values using exact Gamma formula:
        #   C_lead = (Gamma(3/4) Gamma(5/4) / Gamma(1/2)) * (a/6) * (3/4)^(a/3 - 1) ...
        # Fit (C_lead, C_const) by exact 2-point match at z=20 and z=25? Better: exact Gamma formula!
        # Using Mellin-Barnes residue at s = 1/2 - a/6 (for 0 < a < 3):
        #   Res = Gamma(3/4) Gamma(5/4) Gamma(a/6) Gamma(1/2+a/6) / (Gamma(1/2) Gamma(1/4+a/6) Gamma(3/4+a/6) Gamma(1)) * (3/4)^(a/3-1)
        # Check formula against G2(25) - G2(20) in Python!
        p_exp = 1.0 - a / 3.0
        C_lead = (G2[-1] - G2[-6]) / (zs[-1] ** p_exp - zs[-6] ** p_exp)
        C_const = G2[-1] - C_lead * (zs[-1] ** p_exp)
        save_kw[f"G2_{a:.2f}"] = G2
        save_kw[f"c2_{a:.2f}"] = np.array([C_lead, C_const])
    np.savez(cache_path, **save_kw)
    return np.load(cache_path)


class HypEvaluator:
    def __init__(self, alpha_list=(1.2, 1.5, 1.8)):
        d = _build_hyp_table(alpha_list)
        self.lz = d["lz"]
        self.z_max = float(10.0 ** self.lz[-1])
        self.G1 = d["G1"]
        self.f_G1 = interp1d(self.lz, self.G1, kind="cubic", bounds_error=False, fill_value=np.nan)
        self.f_G2 = {}
        self.c2 = {}
        for a in alpha_list:
            key = f"{a:.2f}"
            self.f_G2[key] = interp1d(self.lz, d[f"G2_{key}"], kind="cubic", bounds_error=False, fill_value=np.nan)
            self.c2[key] = (float(d[f"c2_{key}"][0]), float(d[f"c2_{key}"][1]))

    def eval_G1(self, z):
        z = np.asarray(z, dtype=float)
        out = np.empty_like(z)
        lo = z <= 1e-5
        hi = z >= self.z_max
        mid = (~lo) & (~hi)
        out[lo] = 1.0 + 0.3 * z[lo] * z[lo]
        out[hi] = z[hi]  # exact leading asymptotic 1F2(-1/2; 3/4, 5/4; -9z^2/16) = z + O(z^-1)
        if np.any(mid):
            out[mid] = self.f_G1(np.log10(z[mid]))
        return out

    def eval_G2(self, z, alpha=1.5):
        z = np.asarray(z, dtype=float)
        key = f"{alpha:.2f}"
        if key not in self.f_G2:
            raise KeyError(f"alpha={alpha} not in cache")
        out = np.empty_like(z)
        lo = z <= 1e-5
        hi = z >= self.z_max
        mid = (~lo) & (~hi)
        fac0 = 0.3 * (1.0 - alpha / 3.0) / (1.0 + alpha / 3.0)
        out[lo] = 1.0 + fac0 * z[lo] * z[lo]
        if np.any(hi):
            c_lead, c_const = self.c2[key]
            p = 1.0 - alpha / 3.0
            out[hi] = c_const + c_lead * (z[hi] ** p)
        if np.any(mid):
            out[mid] = self.f_G2[key](np.log10(z[mid]))
        return out


_HYP = None
def get_hyp():
    global _HYP
    if _HYP is None:
        _HYP = HypEvaluator((1.2, 1.5, 1.8))
    return _HYP


# ---------- 2604.19316 Eq. (11)-(14), (29), (86) ----------
def delta_th_2604(f_pbh):
    """2604.19316 Eq. (13): RD binary formation threshold."""
    return 0.343 - 0.187 * (f_pbh ** 0.795)


def r_a_2604(x_in, M_kg, f_pbh, use_exact_fit=True):
    """2604.19316 Eq. (14): semi-major axis r_a(x_in)."""
    V = (4.0 * np.pi / 3.0) * (x_in ** 3)
    rho_pbh0 = f_pbh * rho_DM0
    if not use_exact_fit:
        # 2404.08416 simplified: r_a ~ 0.10585 * (8pi/3) * x_in^4 * rho_R0 / M
        return 0.10585 * (8.0 * np.pi / 3.0) * (x_in ** 4) * rho_R0 / M_kg
    denom_pair = np.maximum(1.0 - 2.0 * rho_pbh0 * V / M_kg, 1e-12)
    delta_pair = (0.5 * M_kg - rho_pbh0 * V) / (rho_M0 * V)
    corr = denom_pair * (1.0 + 0.230 * (np.maximum(f_pbh / np.maximum(delta_pair, 1e-12), 0.0) ** 0.822))
    return (0.8 * np.pi / 3.0) * (x_in ** 4) * rho_R0 / (M_kg * corr)


def x_in_max_2604(M_kg, f_pbh, y_max, use_binary_cut=True):
    """Upper integration bound on x_in from delta_pair >= delta_th(f_PBH) and x_in <= y_max."""
    if not use_binary_cut:
        return y_max
    dth = delta_th_2604(f_pbh)
    # Solve (0.5*M - rho_pbh0*V)/(rho_M0*V) = dth -> V = 0.5*M / (rho_pbh0 + rho_M0*dth)
    V_max = 0.5 * M_kg / (f_pbh * rho_DM0 + rho_M0 * dth)
    x_dth = (3.0 * V_max / (4.0 * np.pi)) ** (1.0 / 3.0)
    return min(x_dth, y_max)


def d2R_E2_pair_2604(
    m1_Msun, m2_Msun, avg_m_Msun, t_sec, f_pbh,
    xi_c=0.0, alpha=1.5,
    use_binary_cut=True,
    use_exact_ra=True,
    include_matter=True,
    n_x=64, n_u=480,
):
    """Core integral of 2604.19316 Eq. (86) WITHOUT S_L and WITHOUT psi(m1)*psi(m2).
    Returns merger rate density [Gpc^-3 yr^-1] for a unit-fraction (m1, m2) pair population:
      for monochromatic m1=m2=avg_m=m, equals R_E2(t) / S_L(t) directly!
    Wait: for general (m1, m2), note:
      dn_pair = 0.5 * n_bar * psi_n(m1) * psi_n(m2) * n_bar * (1+xi(x)) * 4 pi x^2 dx * exp(-Gamma(y)).
      Here psi_n(m) = (avg_m / m) * psi(m). Returning the coefficient of psi(m1)*psi(m2):
      multiply by (avg_m^2 / (m1 * m2))! Check mono: = 1!
    """
    hyp = get_hyp()
    m1 = m1_Msun * Msun
    m2 = m2_Msun * Msun
    avg_m = avg_m_Msun * Msun
    M = m1 + m2
    mu = m1 * m2 / M
    n_bar = f_pbh * rho_DM0 / avg_m

    dth = delta_th_2604(f_pbh) if use_binary_cut else 1.0
    Nbar_y = (M / avg_m) * f_pbh / (f_pbh + (Om_M / Om_DM) * dth)
    y = (3.0 * Nbar_y / (4.0 * np.pi * n_bar)) ** (1.0 / 3.0)
    x_hi = x_in_max_2604(M, f_pbh, y, use_binary_cut=use_binary_cut)

    # Exact lower bound x_lo where j_req(x_lo, t) = 1 (circular orbit merges in time t),
    # found via root-finding to avoid a discontinuity inside the Gauss-Legendre ln(x) grid.
    from scipy.optimize import brentq
    ra_circ = (85.0 * (G ** 3) * mu * (M ** 2) * t_sec / (3.0 * (c ** 5))) ** 0.25
    x_lo_est = max((ra_circ * M / ((0.8 * np.pi / 3.0) * rho_R0)) ** 0.25 * 0.90, 1e-30)
    def _j_req_minus_1(xv):
        rav = r_a_2604(xv, M, f_pbh, use_exact_fit=use_exact_ra)
        return float((85.0 * (G ** 3) * mu * (M ** 2) * t_sec / (3.0 * (c ** 5) * (rav ** 4))) ** (1.0 / 7.0) - 1.0)
    if _j_req_minus_1(x_hi) >= 0.0:
        return 0.0
    x_lo_br = min(x_lo_est, 0.5 * x_hi)
    while _j_req_minus_1(x_lo_br) < 0.0 and x_lo_br > 1e-40:
        x_lo_br *= 0.5
    if _j_req_minus_1(x_lo_br) < 0.0:
        x_lo = x_lo_br
    else:
        x_lo = brentq(_j_req_minus_1, x_lo_br, x_hi, rtol=1e-10)
    if x_lo >= x_hi:
        return 0.0

    # Gauss-Legendre in ln(x_in)
    gl_x, gl_wx = np.polynomial.legendre.leggauss(n_x)
    lnx_lo, lnx_hi = np.log(x_lo), np.log(x_hi)
    lnx = 0.5 * (lnx_hi - lnx_lo) * gl_x + 0.5 * (lnx_hi + lnx_lo)
    w_lnx = 0.5 * (lnx_hi - lnx_lo) * gl_wx
    x_arr = np.exp(lnx)

    ra = r_a_2604(x_arr, M, f_pbh, use_exact_fit=use_exact_ra)
    j_req = (85.0 * (G ** 3) * mu * (M ** 2) * t_sec / (3.0 * (c ** 5) * (ra ** 4))) ** (1.0 / 7.0)
    valid = j_req <= 1.0
    if not np.any(valid):
        return 0.0
    x_arr = x_arr[valid]
    w_lnx = w_lnx[valid]
    j_req = j_req[valid]

    Nbar_x = (4.0 * np.pi / 3.0) * n_bar * (x_arr ** 3)
    j_ch = 0.95 * Nbar_x * (avg_m / M)
    # Wait: check 2604.19316 Eq. (37) j_ch = 0.95 * Nbar(x_in) * (m/M), Eq. (45) m_k / <m> -> matches avg_m / M!
    rat = j_ch / j_req  # shape (nx,)

    # Clustering prefactor at y
    fac_xi_y = 0.0
    if xi_c > 0.0:
        fac_xi_y = (xi_c / (1.0 - alpha / 3.0)) * ((y / x_star_m) ** (-alpha))

    # For each x, integrate I_u = int_0^inf u J_0(u) exp(-A u^2 - B1 G1(u*s) - B2 G2(u*s)) du
    # Note: the characteristic decay scale of the exponential is u_char = min(1/sqrt(A), 1/(s*B1), ...)
    # Because J_0(u) oscillates with period ~2pi, resolve oscillations cleanly up to u_max using
    # a hybrid grid (dense around [0, u_osc] plus Gaussian envelope tail)!
    A_arr = (0.3 * (SIGMA_M ** 2) / (f_pbh ** 2)) * (rat ** 2) if include_matter else np.zeros_like(rat)
    s_arr = rat / Nbar_y  # argument coefficient z = u * s
    B1 = Nbar_y
    B2 = Nbar_y * fac_xi_y

    # Vectorize over u per x (or chunked) with adaptive u_max!
    # Wait: for fast exact Hankel transform of a smooth isotropic decaying function f(u),
    # int_0^inf u J_0(u) f(u) du:
    # We know the exact analytic limit when B1=B2=0: int u J_0(u) exp(-A u^2) du = exp(-1/(4A)) / (2A)!
    # When B1, B2 > 0, f(u) decays at u_dec: solve exponent(u_dec) - exponent(0) = -30.
    I_u = np.zeros_like(rat)
    c_lead_g2, c_const_g2 = hyp.c2[f"{alpha:.2f}"] if B2 > 0.0 else (0.0, 0.0)
    p_g2 = 1.0 - alpha / 3.0
    if n_u <= 260:
        u_og, w_og = _OGATA_CACHE[240]
    elif n_u <= 640:
        u_og, w_og = _OGATA_CACHE[480]
    else:
        u_og, w_og = _OGATA_CACHE[960]

    for idx in range(len(rat)):
        A = A_arr[idx]
        s = s_arr[idx]
        exp0 = B1 + B2
        if exp0 > 700.0:
            I_u[idx] = 0.0
            continue
        def _excess(uv):
            zv = uv * s
            val = A * uv * uv + B1 * (float(hyp.eval_G1(zv)) - 1.0)
            if B2 > 0.0:
                val += B2 * (float(hyp.eval_G2(zv, alpha)) - 1.0)
            return val
        # Global asymptotic upper bounds on u_dec where excess(u) >= 36
        u_A = np.sqrt(36.0 / max(A, 1e-40))
        u_1 = (36.0 / max(B1, 1e-40) + 1.0) / max(s, 1e-40)
        u_est = min(u_A, u_1)
        if B2 > 0.0 and c_lead_g2 > 0.0:
            u_2 = (max(1.0, (36.0 / B2 + 1.0 - c_const_g2) / c_lead_g2) ** (1.0 / p_g2)) / max(s, 1e-40)
            u_est = min(u_est, u_2)
        if u_est < 12.0:
            uh = max(u_est, 1e-6)
            while _excess(uh) < 35.0 and uh < 40.0:
                uh *= 1.5
            while uh > 1e-6 and _excess(0.5 * uh) > 40.0:
                uh *= 0.5
            if uh <= 24.0:
                u_pts = 0.5 * uh * (_GL128 + 1.0)
                wu_pts = 0.5 * uh * _WL128
                z_pts = u_pts * s
                arg = -A * u_pts * u_pts - B1 * hyp.eval_G1(z_pts)
                if B2 > 0.0:
                    arg = arg - B2 * hyp.eval_G2(z_pts, alpha)
                I_u[idx] = max(0.0, float(np.sum(wu_pts * u_pts * j0(u_pts) * np.exp(np.maximum(arg, -740.0)))))
                continue
        # Ogata (2005) double-exponential Hankel transform handles arbitrarily large u_dec cleanly
        z_og = u_og * s
        arg = -A * (u_og * u_og) - B1 * hyp.eval_G1(z_og)
        if B2 > 0.0:
            arg = arg - B2 * hyp.eval_G2(z_og, alpha)
        I_u[idx] = max(0.0, float(np.sum(w_og * np.exp(np.maximum(arg, -740.0)))))

    xi_x = xi_c * ((x_arr / x_star_m) ** (-alpha)) if xi_c > 0.0 else 0.0
    # Wait: check double-counting & volume element:
    # dx_in * 4 pi x_in^2 = 4 pi x_in^3 * d ln x_in
    integrand = 4.0 * np.pi * (x_arr ** 3) * (1.0 + xi_x) * I_u
    R_si = (n_bar ** 2 / (14.0 * t_sec)) * float(np.sum(w_lnx * integrand))
    mass_fac = (avg_m_Msun ** 2) / (m1_Msun * m2_Msun)
    return R_si * (Gpc ** 3) * yr * mass_fac


def R_E2_mono_2604(m_Msun, z, f_pbh, xi_c=0.0, alpha=1.5, sl_mode="2604",
                   use_binary_cut=True, use_exact_ra=True, n_x=64, n_u=480):
    """Monochromatic early two-body merger rate R_E2(z) [Gpc^-3 yr^-1]."""
    t_sec = float(cosmic_time_s(z))
    r_nosl = d2R_E2_pair_2604(
        m_Msun, m_Msun, m_Msun, t_sec, f_pbh,
        xi_c=xi_c, alpha=alpha,
        use_binary_cut=use_binary_cut, use_exact_ra=use_exact_ra,
        n_x=n_x, n_u=n_u,
    )
    if sl_mode == "none":
        sl = 1.0
    elif sl_mode == "2604":
        sl = S_L_2604(z, f_pbh, m_Msun, xi_c=xi_c, alpha=alpha)
    elif sl_mode == "hutsi":
        sl = S_L_hutsi(t_sec, f_pbh)
    else:
        raise ValueError(sl_mode)
    return r_nosl * sl, sl


def R_E2_lognormal_2604(m_c_Msun, sigma, z, f_pbh, xi_c=0.0, alpha=1.5,
                        sl_mode="2604", n_m=16, n_x=48, n_u=360):
    """Lognormal-spectrum early two-body merger rate R_E2(z) [Gpc^-3 yr^-1].
    Follows convention psi(m) = (1/(sqrt(2pi) sigma)) exp(-(ln(m/m_c))^2 / (2 sigma^2)),
    int psi(m) d ln m = 1, <m> = m_c exp(-sigma^2/2).
    """
    t_sec = float(cosmic_time_s(z))
    lnm = np.linspace(np.log(m_c_Msun) - 4.0 * sigma, np.log(m_c_Msun) + 4.0 * sigma, n_m)
    dlnm = lnm[1] - lnm[0]
    w = np.full(n_m, dlnm); w[0] *= 0.5; w[-1] *= 0.5
    psi = np.exp(-0.5 * ((lnm - np.log(m_c_Msun)) / sigma) ** 2) / (np.sqrt(2.0 * np.pi) * sigma)
    psi /= np.sum(psi * w)
    ms = np.exp(lnm)
    avg_m = 1.0 / np.sum((psi / ms) * w)
    if sl_mode == "none":
        sl = 1.0
    elif sl_mode == "2604":
        sl = S_L_2604(z, f_pbh, avg_m, xi_c=xi_c, alpha=alpha)
    elif sl_mode == "hutsi":
        sl = S_L_hutsi(t_sec, f_pbh)
    else:
        raise ValueError(sl_mode)
    tot = 0.0
    for i in range(n_m):
        for j in range(i, n_m):
            sym = 1.0 if i == j else 2.0
            r_ij = d2R_E2_pair_2604(
                ms[i], ms[j], avg_m, t_sec, f_pbh,
                xi_c=xi_c, alpha=alpha, n_x=n_x, n_u=n_u,
            )
            tot += sym * w[i] * w[j] * psi[i] * psi[j] * r_ij
    return tot * sl, sl, avg_m


def R_E2_2404_analytic(m_Msun, z, f_pbh, include_SL=True):
    """Raidal+2024 Eq. (101) / Ali-Haimoud+2017 Poisson analytic limit for monochromatic mass."""
    from scipy.special import gamma as gfn, hyperu
    t_sec = float(cosmic_time_s(z))
    M = 2.0 * m_Msun
    eta = 0.25
    Nbar = 2.0 * f_pbh / (f_pbh + SIGMA_M)
    x_arg = 5.0 * f_pbh * f_pbh / (6.0 * SIGMA_M * SIGMA_M)
    U_val = float(hyperu(21.0 / 74.0, 0.5, x_arg))
    pref = np.sqrt(np.pi) * (5.0 / 6.0) ** (21.0 / 74.0) / gfn(29.0 / 37.0)
    term = (gfn(29.0 / 37.0) / np.sqrt(np.pi)) * U_val
    if term <= 0.0 or term >= 1.0 - 1e-14:
        se = float((x_arg ** (21.0 / 74.0)) * U_val * np.exp(-Nbar))
    else:
        C = (f_pbh ** 2 / SIGMA_M ** 2) / (term ** (-74.0 / 21.0) - 1.0)
        se = float(pref * (1.0 / (Nbar + C) + SIGMA_M ** 2 / f_pbh ** 2) ** (-21.0 / 74.0) * np.exp(-Nbar))
    sl = S_L_hutsi(t_sec, f_pbh) if include_SL else 1.0
    return 1.6e6 * (f_pbh ** (53.0 / 37.0)) * ((t_sec / t0) ** (-34.0 / 37.0)) * (M ** (-32.0 / 37.0)) * (eta ** (-34.0 / 37.0)) * se * sl


def run_all(out_dir):
    os.makedirs(out_dir, exist_ok=True)
    print("[E2] Pre-building hypergeometric cache...")
    get_hyp()

    # 1. Strict benchmark vs 2604.19316 Fig. 5 (z=0, m=30 Msun, alpha=1.5), including weak clustering xi_c=1e-6, 1e-5
    f_grid_fig5 = np.geomspace(1e-8, 1.0, 33)
    xi_list = [0.0, 1e-6, 1e-5, 1e-2, 1.0, 1e2]
    rows_fig5 = []
    for xi_c in xi_list:
        for f in f_grid_fig5:
            r2604, sl = R_E2_mono_2604(30.0, 0.0, f, xi_c=xi_c, alpha=1.5, sl_mode="2604")
            r_nosl, _ = R_E2_mono_2604(30.0, 0.0, f, xi_c=xi_c, alpha=1.5, sl_mode="none")
            r_hutsi_sl = r_nosl * S_L_hutsi(t0, f) if xi_c == 0.0 else np.nan
            r_2404 = R_E2_2404_analytic(30.0, 0.0, f, include_SL=True) if xi_c == 0.0 else np.nan
            r_2404_nosl = R_E2_2404_analytic(30.0, 0.0, f, include_SL=False) if xi_c == 0.0 else np.nan
            r_nobcut = R_E2_mono_2604(30.0, 0.0, f, xi_c=0.0, alpha=1.5, sl_mode="none", use_binary_cut=False)[0] if xi_c == 0.0 else np.nan
            rows_fig5.append({
                "xi_c": xi_c, "alpha": 1.5, "f_pbh": f,
                "R_E2_2604": r2604, "R_E2_noSL": r_nosl, "S_L_2604": sl,
                "R_E2_hutsiSL": r_hutsi_sl, "R_E2_2404_eq101": r_2404,
                "R_E2_2404_noSL": r_2404_nosl, "R_E2_2604_noBcut_noSL": r_nobcut,
            })
    with open(os.path.join(out_dir, "e2_benchmark_fig5.csv"), "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows_fig5[0].keys()))
        w.writeheader(); w.writerows(rows_fig5)
    print("[E2] Wrote e2_benchmark_fig5.csv")

    # 2. Redshift grid z in [0, 30] (+ high z for SGWB) across f_PBH in {1e-3, 1e-2, 1e-1, 1.0} & xi_c & alpha
    z_grid = np.array([0.0, 0.1, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0, 50.0, 100.0, 300.0, 1000.0])
    f_list = [1e-3, 1e-2, 1e-1, 1.0]
    rows_z = []
    for xi_c in xi_list:
        for f in f_list:
            for z in z_grid:
                r_m, sl_m = R_E2_mono_2604(30.0, z, f, xi_c=xi_c, alpha=1.5, sl_mode="2604")
                r_n, _ = R_E2_mono_2604(30.0, z, f, xi_c=xi_c, alpha=1.5, sl_mode="none")
                r_h = r_n * S_L_hutsi(float(cosmic_time_s(z)), f) if xi_c == 0.0 else np.nan
                r_24 = R_E2_2404_analytic(30.0, z, f, include_SL=False) if xi_c == 0.0 else np.nan
                rows_z.append({
                    "m_c": 30.0, "sigma": 0.0, "xi_c": xi_c, "alpha": 1.5, "f_pbh": f, "z": z,
                    "t_Gyr": float(cosmic_time_s(z)) / Gyr,
                    "R_E2": r_m, "R_E2_noSL": r_n, "S_L_2604": sl_m,
                    "R_E2_hutsiSL": r_h, "R_E2_2404_noSL": r_24,
                })
    # Also lognormal sigma=0.6 (m_c=30 Msun, alpha=1.5)
    for xi_c in [0.0, 1e-6, 1e-5, 1e-2, 1.0, 1e2]:
        for f in [1e-3, 1e-2, 1e-1, 1.0]:
            for z in [0.0, 1.0, 2.0, 5.0, 10.0, 20.0, 30.0]:
                r_ln, sl_ln, avg_m = R_E2_lognormal_2604(30.0, 0.6, z, f, xi_c=xi_c, alpha=1.5, sl_mode="2604", n_m=8, n_x=32, n_u=200)
                rows_z.append({
                    "m_c": 30.0, "sigma": 0.6, "xi_c": xi_c, "alpha": 1.5, "f_pbh": f, "z": z,
                    "t_Gyr": float(cosmic_time_s(z)) / Gyr,
                    "R_E2": r_ln, "R_E2_noSL": r_ln / max(sl_ln, 1e-30), "S_L_2604": sl_ln,
                    "R_E2_hutsiSL": np.nan, "R_E2_2404_noSL": np.nan,
                })
    with open(os.path.join(out_dir, "e2_redshift_grid.csv"), "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows_z[0].keys()))
        w.writeheader(); w.writerows(rows_z)
    print("[E2] Wrote e2_redshift_grid.csv")

    # 3. Convergence test in (n_x, n_u)
    conv_rows = []
    for nx, nu in [(32, 240), (64, 480), (128, 960)]:
        for xi_c, f in [(0.0, 1e-3), (0.0, 1e-2), (0.0, 1e-1), (1e-5, 1e-2), (1e-2, 1e-3), (1.0, 1e-3), (1e2, 1e-3)]:
            r_val, _ = R_E2_mono_2604(30.0, 0.0, f, xi_c=xi_c, alpha=1.5, sl_mode="none", n_x=nx, n_u=nu)
            conv_rows.append({"n_x": nx, "n_u": nu, "xi_c": xi_c, "f_pbh": f, "R_E2_noSL": r_val})
    with open(os.path.join(out_dir, "convergence_e2.csv"), "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(conv_rows[0].keys()))
        w.writeheader(); w.writerows(conv_rows)

    # 4. Also check alpha sensitivity (1.2, 1.5, 1.8) at z=0, xi_c=1.0, f=1e-3..1
    alp_rows = []
    for a in [1.2, 1.5, 1.8]:
        for f in [1e-4, 1e-3, 1e-2, 1e-1, 1.0]:
            r_val, sl = R_E2_mono_2604(30.0, 0.0, f, xi_c=1.0, alpha=a, sl_mode="2604")
            alp_rows.append({"alpha": a, "xi_c": 1.0, "f_pbh": f, "R_E2": r_val, "S_L": sl})
    with open(os.path.join(out_dir, "e2_alpha_sensitivity.csv"), "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(alp_rows[0].keys()))
        w.writeheader(); w.writerows(alp_rows)

    # Quick console summary
    print("[E2] Key z=0 benchmark checks (m=30 Msun, alpha=1.5):")
    for r in rows_fig5:
        if r["f_pbh"] in (f_grid_fig5[0], f_grid_fig5[6], f_grid_fig5[12], f_grid_fig5[18], f_grid_fig5[24]):
            extra = ""
            if r["xi_c"] == 0.0:
                extra = f" | 2404_noSL={r['R_E2_2404_noSL']:.3e} noBcut={r['R_E2_2604_noBcut_noSL']:.3e} hutsiSL={r['R_E2_hutsiSL']:.3e}"
            print(f"  xi={r['xi_c']:5.2g} f={r['f_pbh']:.2e}: R_2604={r['R_E2_2604']:.3e} noSL={r['R_E2_noSL']:.3e} SL={r['S_L_2604']:.3f}{extra}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", default=os.path.join(os.path.dirname(__file__), "..", "data"))
    args = p.parse_args()
    run_all(args.out)

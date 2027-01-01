#!/usr/bin/env python3
"""
PC-004848 Part 1: Exact Kinetic Vlasov-Poisson Dispersion & Persistence Theory
for Ion-Acoustic Instability (IAI) in Collisionless Magnetic Reconnection.

Computes exact marginal stability thresholds u_{d,crit}, maximum growth rates
gamma_max/omega_pi, unstable wavenumber bands, and convective persistence
e-folding counts N_e across:
  (a) Maxwellian e-i plasmas: theta = T_i/(Z T_e) in [1e-3, 2],
      Z in {1, 2, 4, 6, 10, 18}, m_i/m_e in {100, 400, 1836, 3672};
  (b) Two-component (cold + hot) magnetospheric ion populations (f_c, T_c, T_h);
  (c) Non-Maxwellian electrons:
      - 3D-reduced Kappa (kappa in [2.5, inf)),
      - 3D-isotropic Dum (1978) super-Gaussian / flat-top (p in [2, 6]),
      - 1D super-Gaussian / flat-top (p in [2, 6]).

All velocities in electron thermal units v_te = sqrt(T_e / m_e) unless stated;
c_s0 = sqrt(Z T_e / m_i) = v_te / sqrt(mu), where mu = m_i / (Z m_e).
"""

import json
import math
import os
import time
import numpy as np
from scipy.special import wofz, gamma as sp_gamma
from scipy.optimize import brentq, minimize_scalar, root

# ---------------------------------------------------------------------------
# 1. Exact Plasma Dispersion Function & Generic Singularity-Subtracted Hilbert
# ---------------------------------------------------------------------------

def Z_fd(zeta):
    """Fried-Conte plasma dispersion function Z(zeta) = i*sqrt(pi)*wofz(zeta)."""
    return 1j * math.sqrt(math.pi) * wofz(zeta)


def chi_maxwellian(vph, u_d, v_t, k_ld_sq):
    """
    Exact Maxwellian susceptibility:
      chi(omega, k) = (1 / k_ld_sq) * [1 + zeta * Z(zeta)],
    where zeta = (vph - u_d) / (sqrt(2) * v_t), and k_ld_sq = (k * lambda_D)^2.
    """
    zeta = (vph - u_d) / (math.sqrt(2.0) * v_t)
    return (1.0 + zeta * Z_fd(zeta)) / k_ld_sq


# Precompute Gauss-Legendre nodes for exact Hilbert / Cauchy integral
_GL_N = 96
_GL_X, _GL_W = np.polynomial.legendre.leggauss(_GL_N)


def _gl_integrate_interval(func, a, b):
    mid = 0.5 * (a + b)
    half = 0.5 * (b - a)
    x = mid + half * _GL_X
    return half * np.sum(_GL_W * func(x))


def cauchy_integral_Fprime(Fprime_func, z, v_cut=18.0, sigma=1.0, split_zero=False):
    """
    Computes exact Cauchy integral for Im(z) >= 0 (with Im(z)=0 meaning Im(z)->0+):
        I(z) = int_{-inf}^{inf} F'(v) / (v - z) dv
    via singularity subtraction:
        I(z) = int [F'(v) - F'(z_r) exp(-(v - z_r)^2 / sigma^2)] / (v - z) dv
               + i * pi * F'(z_r) * wofz(i * z_i / sigma)
    where z = z_r + i z_i (z_i >= 0).
    """
    z = complex(z)
    zr = z.real
    zi = z.imag
    if zi < 0.0:
        raise ValueError("cauchy_integral_Fprime requires Im(z) >= 0")

    fp_zr = Fprime_func(zr)

    def integrand(v):
        dv = v - zr
        num = Fprime_func(v) - fp_zr * np.exp(-(dv / sigma) ** 2)
        denom = dv - 1j * zi
        # Guard exact zero denominator if zi == 0
        out = np.where(np.abs(denom) > 1e-14, num / denom, 0.0)
        return out

    # Break points isolating zr, 0 (if non-smooth), and far tails via tan map
    pts = [-v_cut, zr - 2.0 * sigma, zr, zr + 2.0 * sigma, v_cut]
    if split_zero:
        pts.append(0.0)
    pts = sorted(set(p for p in pts if -v_cut <= p <= v_cut))
    if pts[0] > -v_cut:
        pts = [-v_cut] + pts
    if pts[-1] < v_cut:
        pts = pts + [v_cut]

    val = 0.0 + 0.0j
    for a, b in zip(pts[:-1], pts[1:]):
        if b - a > 1e-14:
            val += _gl_integrate_interval(integrand, a, b)

    # Exact infinite tail integrals on (-inf, -v_cut] and [v_cut, +inf) via v = +-v_cut / t
    def tail_pos(t):
        v = v_cut / t
        return integrand(v) * (v_cut / (t * t))

    def tail_neg(t):
        v = -v_cut / t
        return integrand(v) * (v_cut / (t * t))

    val += _gl_integrate_interval(tail_pos, 1e-6, 1.0)
    val += _gl_integrate_interval(tail_neg, 1e-6, 1.0)

    # Add back analytic Gaussian integral
    val += 1j * math.pi * fp_zr * wofz(1j * zi / sigma)
    return val


# ---------------------------------------------------------------------------
# 2. Exact Electron Velocity Distribution Families (all normalized to <v^2>=1 in v_te units)
# ---------------------------------------------------------------------------

def make_electron_dist(kind="maxwellian", param=None):
    """
    Returns dict with:
      'name': str
      'Fprime': callable F'(u) where u = (v - u_d)/v_te, normalized so
                int F(u) du = 1 and int u^2 F(u) du = 1 (kinetic T_e = m_e <v^2>/3).
      'chi_unscaled': callable(w) = -int F'(u)/(u - w) du  (so chi_e = chi_unscaled / (k lambda_De)^2)
      'debye_factor': k_De_eff^2 / k_De^2 = -P int F'(u)/u du  (static screening factor)
      'slope_ratio': (-F''(0)) / (-F_Max''(0))  (low-drift inverse Landau drive ratio)
    """
    if kind == "maxwellian":
        def fp(u):
            return -(u / math.sqrt(2.0 * math.pi)) * np.exp(-0.5 * u * u)

        def chi_u(w):
            zeta = w / math.sqrt(2.0)
            return 1.0 + zeta * Z_fd(zeta)

        return {
            "name": "Maxwellian",
            "Fprime": fp,
            "chi_unscaled": chi_u,
            "debye_factor": 1.0,
            "slope_ratio": 1.0,
            "split_zero": False,
        }

    elif kind == "kappa":
        kap = float(param)
        assert kap > 1.5, "Kappa must be > 3/2 for finite kinetic temperature"
        # 3D isotropic kappa reduced to 1D:
        # F(u) = [Gamma(kap) / (sqrt(pi*kap) Gamma(kap-1/2) alpha)] * (1 + u^2 / (kap*alpha^2))^(-kap)
        # where alpha = sqrt((2*kap - 3)/kap) gives <u^2> = 1.
        alpha = math.sqrt((2.0 * kap - 3.0) / kap)
        norm = sp_gamma(kap) / (math.sqrt(math.pi * kap) * sp_gamma(kap - 0.5) * alpha)

        def fp(u):
            u = np.asarray(u, dtype=float)
            return norm * (-2.0 * u / (alpha * alpha)) * (1.0 + (u * u) / (kap * alpha * alpha)) ** (-kap - 1.0)

        # Analytical static screening: (2*kap - 1) / (2*kap - 3)
        debye_fac = (2.0 * kap - 1.0) / (2.0 * kap - 3.0)
        # Analytical slope ratio (-F''(0))/(1/sqrt(2*pi)) = 2*sqrt(2*pi)*norm / alpha^2
        slope_rat = 2.0 * math.sqrt(2.0 * math.pi) * norm / (alpha * alpha)

        def chi_u(w):
            return -cauchy_integral_Fprime(fp, w, v_cut=25.0, sigma=alpha, split_zero=False)

        return {
            "name": f"Kappa(k={kap})",
            "Fprime": fp,
            "chi_unscaled": chi_u,
            "debye_factor": debye_fac,
            "slope_ratio": slope_rat,
            "split_zero": False,
        }

    elif kind == "dum_3d":
        # 3D isotropic super-Gaussian (Dum 1978, Phys. Fluids 21, 945):
        # f_3D(v) = C_p exp(-(v/v_p)^p), with v_p = sqrt(3 Gamma(3/p) / Gamma(5/p)) so <v_x^2> = 1.
        # Exact 1D reduced derivative: F'(u) = -A_p * u * exp(-(|u|/v_p)^p),
        # where A_p = p / (2 * v_p^3 * Gamma(3/p)).
        p = float(param)
        vp = math.sqrt(3.0 * sp_gamma(3.0 / p) / sp_gamma(5.0 / p))
        Ap = p / (2.0 * (vp ** 3) * sp_gamma(3.0 / p))

        def fp(u):
            u = np.asarray(u, dtype=float)
            return -Ap * u * np.exp(-((np.abs(u) / vp) ** p))

        # Exact static screening: -int F'(u)/u du = 2 * Ap * vp * Gamma(1/p) / p
        #   = Gamma(1/p) * Gamma(5/p) / (3 * Gamma(3/p)^2)
        debye_fac = (sp_gamma(1.0 / p) * sp_gamma(5.0 / p)) / (3.0 * (sp_gamma(3.0 / p) ** 2))
        slope_rat = Ap * math.sqrt(2.0 * math.pi)

        def chi_u(w):
            return -cauchy_integral_Fprime(fp, w, v_cut=14.0, sigma=0.8 * vp, split_zero=(p != 2.0))

        return {
            "name": f"Dum3D(p={p})",
            "Fprime": fp,
            "chi_unscaled": chi_u,
            "debye_factor": debye_fac,
            "slope_ratio": slope_rat,
            "split_zero": (p != 2.0),
        }

    elif kind == "supergauss_1d":
        # 1D super-Gaussian F(u) = C_1D exp(-(|u|/v0)^p), with v0 = sqrt(Gamma(1/p)/Gamma(3/p))
        # so <u^2> = 1.
        p = float(param)
        v0 = math.sqrt(sp_gamma(1.0 / p) / sp_gamma(3.0 / p))
        C1 = p / (2.0 * v0 * sp_gamma(1.0 / p))

        def fp(u):
            u = np.asarray(u, dtype=float)
            absu = np.abs(u)
            return -C1 * (p / v0) * np.sign(u) * ((absu / v0) ** (p - 1.0)) * np.exp(-((absu / v0) ** p))

        # Static screening: -int F'(u)/u du = (p/v0^2) * (p-1)/... wait: compute directly:
        # 2 * C1 * (p/v0) * int_0^inf (u/v0)^(p-2) * (1/v0) exp(-(u/v0)^p) du
        # = (p / (v0^2 Gamma(1/p))) * Gamma(1 - 1/p) for p > 1
        debye_fac = p * sp_gamma(1.0 - 1.0 / p) / (v0 * v0 * sp_gamma(1.0 / p))
        slope_rat = 0.0 if p > 2.0 else 1.0

        def chi_u(w):
            return -cauchy_integral_Fprime(fp, w, v_cut=14.0, sigma=0.8 * v0, split_zero=True)

        return {
            "name": f"SuperGauss1D(p={p})",
            "Fprime": fp,
            "chi_unscaled": chi_u,
            "debye_factor": debye_fac,
            "slope_ratio": slope_rat,
            "split_zero": True,
        }
    else:
        raise ValueError(f"Unknown electron distribution: {kind}")


# ---------------------------------------------------------------------------
# 3. Exact Marginal Stability (Penrose Criterion) & Max Growth Rate Solver
# ---------------------------------------------------------------------------

def ion_Fprime_single(v, mu, theta):
    """(1/mu) * F_i'(v) in v_te units, where v_ti = sqrt(theta/mu) * v_te."""
    vti = math.sqrt(theta / mu)
    return -(1.0 / mu) * (v / (math.sqrt(2.0 * math.pi) * vti ** 3)) * np.exp(-0.5 * (v / vti) ** 2)


def ion_chi_unscaled_single(vph, mu, theta):
    """Ion susceptibility multiplied by (k*lambda_De)^2: (1/theta)*[1 + zeta_i Z(zeta_i)]."""
    vti = math.sqrt(theta / mu)
    zeta_i = vph / (math.sqrt(2.0) * vti)
    return (1.0 / theta) * (1.0 + zeta_i * Z_fd(zeta_i))


def ion_Fprime_two_pop(v, mu, f_c, theta_c, theta_h):
    """Two-component cold + hot Maxwellian ions: f_c cold, (1-f_c) hot."""
    return (f_c * ion_Fprime_single(v, mu, theta_c)
            + (1.0 - f_c) * ion_Fprime_single(v, mu, theta_h))


def ion_chi_unscaled_two_pop(vph, mu, f_c, theta_c, theta_h):
    return (f_c * ion_chi_unscaled_single(vph, mu, theta_c)
            + (1.0 - f_c) * ion_chi_unscaled_single(vph, mu, theta_h))


def find_marginal_drift(e_dist, ion_Fprime_fn, ion_chi_fn, mu, v_scan_max=3.0, ud_hi_init=3.0):
    """
    Exact marginal stability solver using the Nyquist/Penrose criterion:
    A plasma with real drift u_d is electrostatically unstable iff there exists
    a real phase velocity v_ph > 0 (for u_d > 0) such that:
        Im[chi_e(v_ph - u_d) + chi_i(v_ph)] = 0   (equivalently G(v_ph; u_d) = 0)
    AND
        -Re[chi_e(v_ph - u_d) + chi_i(v_ph)] > 0  (so k^2 lambda_De^2 > 0!).

    Wait: even more robustly via Nyquist contour / Penrose criterion:
    Let H(v; u_d) = chi_e_unscaled(v - u_d) + chi_i_unscaled(v) for real v (Im -> 0+).
    For any real v where Im H(v) = 0 and d(Im H)/dv < 0 (local minimum of F_tot = F_e + F_i/mu),
    k^2 lambda_De^2 = -Re H(v). Instability exists iff max_{roots} (-Re H(v)) > 0!
    """
    cs0 = 1.0 / math.sqrt(mu)
    Fprime_e = e_dist["Fprime"]
    chi_e = e_dist["chi_unscaled"]

    def max_k2_for_ud(u_d):
        # Scan real v from 0 to u_d (all unstable roots lie in (0, u_d))
        # Use dense log + linear grid to catch narrow cold-ion peaks
        v1 = np.geomspace(1e-4 * cs0, max(2e-4 * cs0, min(0.999 * u_d, 5.0 * cs0)), 250)
        v2 = np.linspace(min(0.999 * u_d, 5.0 * cs0), u_d, 150)
        vs = np.unique(np.concatenate([v1, v2]))
        vs = vs[(vs > 0) & (vs < u_d)]
        if len(vs) < 5:
            return -1e9, 0.0
        # G(v) = F_e'(v - u_d) + ion_Fprime(v); positive when e-drive > i-damping
        g = Fprime_e(vs - u_d) + ion_Fprime_fn(vs)

        def eval_g(x):
            return float(Fprime_e(x - u_d) + ion_Fprime_fn(x))

        # Collect all candidate root intervals:
        #   (1) direct grid sign changes, AND
        #   (2) refined local maxima of g(v) (crucial for finite-k tangent double roots
        #       where the positive lobe shrinks narrower than grid spacing!).
        roots = []
        for i in range(len(vs) - 1):
            if g[i] * g[i + 1] <= 0.0 and (g[i] != 0.0 or g[i + 1] != 0.0):
                try:
                    vr = brentq(eval_g, vs[i], vs[i + 1], xtol=1e-14, rtol=1e-13)
                    roots.append(vr)
                except ValueError:
                    pass
        for i in range(1, len(vs) - 1):
            if g[i] >= g[i - 1] and g[i] >= g[i + 1]:
                opt = minimize_scalar(
                    lambda x: -eval_g(x), bounds=(vs[i - 1], vs[i + 1]),
                    method="bounded", options={"xatol": 1e-14}
                )
                vp = float(opt.x)
                gp = -float(opt.fun)
                if gp > 0.0:
                    # Bracket left and right roots around the positive lobe peak vp
                    if g[i - 1] < 0.0:
                        try:
                            roots.append(brentq(eval_g, vs[i - 1], vp, xtol=1e-14, rtol=1e-13))
                        except ValueError:
                            pass
                    if g[i + 1] < 0.0:
                        try:
                            roots.append(brentq(eval_g, vp, vs[i + 1], xtol=1e-14, rtol=1e-13))
                        except ValueError:
                            pass

        k2_best = -1e9
        v_best = 0.0
        for vr in roots:
            k2 = -(chi_e(vr - u_d) + ion_chi_fn(vr)).real
            if k2 > k2_best:
                k2_best = k2
                v_best = vr
        return k2_best, v_best

    # Bracket u_d_crit
    ud_lo = 1e-4 * cs0
    ud_hi = ud_hi_init
    k2_hi, _ = max_k2_for_ud(ud_hi)
    while k2_hi <= 0.0 and ud_hi < 12.0:
        ud_hi *= 1.5
        k2_hi, _ = max_k2_for_ud(ud_hi)
    if k2_hi <= 0.0:
        return np.nan, np.nan, np.nan

    # Coarse log-grid scan to tighten bracket cleanly (avoiding non-monotonic edge cases)
    grid_ud = np.geomspace(ud_lo, ud_hi, 60)
    prev_ud = ud_lo
    for u in grid_ud:
        k2, _ = max_k2_for_ud(u)
        if k2 > 0.0:
            ud_lo = prev_ud
            ud_hi = u
            break
        prev_ud = u

    # Bisection to 1e-10 relative accuracy
    for _ in range(48):
        mid = 0.5 * (ud_lo + ud_hi)
        k2_m, v_m = max_k2_for_ud(mid)
        if k2_m > 0.0:
            ud_hi = mid
        else:
            ud_lo = mid
        if (ud_hi - ud_lo) / max(ud_hi, 1e-12) < 1e-9:
            break

    ud_crit = ud_hi
    k2_c, v_c = max_k2_for_ud(ud_crit * (1.0 + 1e-6))
    k_crit = math.sqrt(max(k2_c, 0.0))
    return ud_crit, v_c, k_crit


def solve_growth_rate_at_k(e_dist, ion_chi_fn, mu, u_d, k_ld, z_guess=None):
    """
    Solves exact Vlasov-Poisson dispersion relation:
        k_ld^2 + chi_e_unscaled(z - u_d) + ion_chi_unscaled(z) = 0
    for complex phase speed z = (omega_r + i gamma) / (k v_te) with Im(z) > 0.
    Returns (omega_r/omega_pi, gamma/omega_pi, z) or (nan, nan, nan) if no unstable root.
    """
    cs0 = 1.0 / math.sqrt(mu)
    chi_e = e_dist["chi_unscaled"]
    k2 = k_ld * k_ld

    def res(xy):
        xr, xi = xy
        if xi < 0.0:
            # Penalize lower half plane gently so solver stays in Im(z) >= 0
            return np.array([1e6, 1e6])
        z = xr + 1j * xi
        val = k2 + chi_e(z - u_d) + ion_chi_fn(z)
        return np.array([val.real, val.imag])

    guesses = []
    if z_guess is not None:
        guesses.append((z_guess.real, max(z_guess.imag, 1e-6 * cs0)))
    v_ia = cs0 / math.sqrt(e_dist["debye_factor"] + k2)
    guesses.extend([
        (min(v_ia, 0.9 * u_d), 0.05 * v_ia),
        (0.5 * min(v_ia, u_d), 0.02 * v_ia),
        (0.5 * u_d, 0.1 * cs0),
        (0.15 * u_d, 0.01 * cs0),
    ])

    best_root = None
    for g0 in guesses:
        sol = root(res, np.array(g0), method="hybr", tol=1e-12)
        if sol.success and sol.x[1] > 1e-11 * cs0:
            r = res(sol.x)
            if np.hypot(r[0], r[1]) < 1e-9:
                z_sol = sol.x[0] + 1j * sol.x[1]
                if best_root is None or z_sol.imag > best_root.imag:
                    best_root = z_sol
    if best_root is None:
        return np.nan, 0.0, np.nan
    # Convert z = omega / (k v_te) to omega / omega_pi = k_ld * sqrt(mu) * z
    om_wpi = k_ld * math.sqrt(mu) * best_root
    return om_wpi.real, om_wpi.imag, best_root


def find_max_growth_rate(e_dist, ion_chi_fn, mu, u_d, k_grid=None):
    """Sweeps k*lambda_De to find exact peak growth rate gamma_max/omega_pi and k_max."""
    if k_grid is None:
        k_grid = np.concatenate([
            np.geomspace(0.02, 0.2, 12),
            np.linspace(0.22, 1.5, 25),
            np.geomspace(1.6, 5.0, 10),
        ])
    best_g = 0.0
    best_k = np.nan
    best_wr = np.nan
    z_prev = None
    k_lo_u = np.nan
    k_hi_u = np.nan
    for k in k_grid:
        wr, g, z = solve_growth_rate_at_k(e_dist, ion_chi_fn, mu, u_d, k, z_guess=z_prev)
        if g > 1e-9:
            z_prev = z
            if np.isnan(k_lo_u):
                k_lo_u = k
            k_hi_u = k
            if g > best_g:
                best_g = g
                best_k = k
                best_wr = wr
    if best_g == 0.0:
        return 0.0, np.nan, np.nan, np.nan, np.nan

    # Refine k_max around best_k via bounded golden-section search
    k_a = max(1e-3, best_k * 0.75)
    k_b = best_k * 1.33
    z_ref = [z_prev]

    def neg_gamma(k):
        wr, g, z = solve_growth_rate_at_k(e_dist, ion_chi_fn, mu, u_d, k, z_guess=z_ref[0])
        if g > 0:
            z_ref[0] = z
        return -g

    opt = minimize_scalar(neg_gamma, bounds=(k_a, k_b), method="bounded", options={"xatol": 1e-4})
    wr_opt, g_opt, _ = solve_growth_rate_at_k(e_dist, ion_chi_fn, mu, u_d, opt.x, z_guess=z_ref[0])
    if g_opt > best_g:
        best_g, best_k, best_wr = g_opt, opt.x, wr_opt
    return best_g, best_k, best_wr, k_lo_u, k_hi_u


# ---------------------------------------------------------------------------
# 4. Run All Benchmarks & Parameter Maps
# ---------------------------------------------------------------------------

def run_all():
    t0 = time.time()
    results = {}

    # === Benchmark 0: Verify quadrature against exact wofz & analytical Kappa ===
    e_max = make_electron_dist("maxwellian")
    e_dum2 = make_electron_dist("dum_3d", 2.0)
    e_sg2 = make_electron_dist("supergauss_1d", 2.0)
    test_ws = [0.05 + 0.0j, 0.2 + 0.05j, -0.5 + 0.1j, 1.2 + 0.01j]
    max_err_dum2 = max(abs(e_dum2["chi_unscaled"](w) - e_max["chi_unscaled"](w)) for w in test_ws)
    max_err_sg2 = max(abs(e_sg2["chi_unscaled"](w) - e_max["chi_unscaled"](w)) for w in test_ws)
    # Check Kappa(k=3) against exact analytic Mace & Hellberg (1995) expression at w = i*0.2:
    # For k=3, F(u) = (8/(3*pi*sqrt(3))) * (1 + u^2/3)^(-3), alpha = 1
    # Exact closed-form for Im(w) > 0:
    # chi_unscaled(w) = -int F'(u)/(u-w) du = 1 + (w/sqrt(3)) * Z_3(w/sqrt(3)) ...
    # Check static screening at w=0: exact = (2k-1)/(2k-3) = 5/3
    e_kap3 = make_electron_dist("kappa", 3.0)
    kap3_static_err = abs(e_kap3["chi_unscaled"](0.0 + 0.0j).real - 5.0 / 3.0)
    results["benchmarks_quadrature"] = {
        "max_err_dum3d_p2_vs_wofz": float(max_err_dum2),
        "max_err_sg1d_p2_vs_wofz": float(max_err_sg2),
        "kappa3_static_screening_err": float(kap3_static_err),
    }
    print(f"[Bench 0] Dum3D(p=2) vs wofz err={max_err_dum2:.2e}, SG1D(p=2) err={max_err_sg2:.2e}, Kap3 static err={kap3_static_err:.2e}")

    # === Benchmark 1: Fried & Gould (1961) / Stringer (1964) / Li et al. (2025) Fig. 1 ===
    # For m_i/m_e = 1836, T_i/T_e = 1 -> classic Fried & Gould u_{d,crit}/v_te ~ 1.30 * sqrt(2)? Wait:
    # Let's check exact values in v_te = sqrt(T_e/m_e) units!
    # At T_i = T_e, mu = 1836: u_{d,crit} / sqrt(2 T_e/m_e) = 0.926 => u_{d,crit}/v_te = 1.309!
    bench_fg = []
    for mu, theta, label in [
        (1836.0, 1.0, "Proton Ti/Te=1 (Fried-Gould 1961: u_d/(sqrt(2)v_te)~0.926 => u_d/v_te~1.309)"),
        (1836.0, 0.1, "Proton Ti/Te=0.1"),
        (1836.0, 0.02, "Proton Ti/Te=0.02"),
        (100.0, 1.0, "Li+2025 Fig1 mu=100 Ti/Te=1"),
        (100.0, 0.1, "Li+2025 Fig1 mu=100 Ti/Te=0.1"),
        (100.0, 0.02, "Li+2025 Fig1 mu=100 Ti/Te=0.02"),
    ]:
        ud_c, vc, kc = find_marginal_drift(
            e_max,
            lambda v, m=mu, t=theta: ion_Fprime_single(v, m, t),
            lambda v, m=mu, t=theta: ion_chi_unscaled_single(v, m, t),
            mu,
        )
        cs0 = 1.0 / math.sqrt(mu)
        cs_warm = cs0 * math.sqrt(1.0 + 3.0 * theta)
        bench_fg.append({
            "label": label, "mu": mu, "theta": theta,
            "ud_crit_vte": float(ud_c),
            "ud_crit_sqrt2_vte": float(ud_c / math.sqrt(2.0)),
            "ud_crit_cs0": float(ud_c / cs0),
            "ud_crit_cswarm": float(ud_c / cs_warm),
            "vph_crit_cs0": float(vc / cs0),
            "k_crit_lde": float(kc),
        })
        print(f"  {label}: ud_crit/v_te={ud_c:.5f} (ud/(sqrt2 v_te)={ud_c/math.sqrt(2):.5f}), ud/cs0={ud_c/cs0:.4f}, k_crit*lDe={kc:.4f}")
    results["benchmarks_classic"] = bench_fg

    # === Scan 1A: Exact Maxwellian Marginal Stability across (theta, mu) ===
    # Remember Lemma 1.1: depends ONLY on theta = T_i/(Z T_e) and mu = m_i/(Z m_e)!
    thetas = [1e-3, 3e-3, 1e-2, 2e-2, 5e-2, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0]
    mus = [100.0, 400.0, 1836.0, 3672.0]  # 3672 covers Z=2,4,6,10,18 with A/Z=2!
    scan_max = []
    for mu in mus:
        cs0 = 1.0 / math.sqrt(mu)
        for th in thetas:
            ud_c, vc, kc = find_marginal_drift(
                e_max,
                lambda v, m=mu, t=th: ion_Fprime_single(v, m, t),
                lambda v, m=mu, t=th: ion_chi_unscaled_single(v, m, t),
                mu,
            )
            # Also compute gamma_max at representative reconnection drifts u_d/v_te = 0.25, 0.5, 1.0
            g_025, k_025, wr_025, _, _ = find_max_growth_rate(
                e_max, lambda v, m=mu, t=th: ion_chi_unscaled_single(v, m, t), mu, 0.25
            ) if 0.25 > ud_c else (0.0, np.nan, np.nan, np.nan, np.nan)
            g_050, k_050, wr_050, _, _ = find_max_growth_rate(
                e_max, lambda v, m=mu, t=th: ion_chi_unscaled_single(v, m, t), mu, 0.50
            ) if 0.50 > ud_c else (0.0, np.nan, np.nan, np.nan, np.nan)
            scan_max.append({
                "mu": mu, "theta": th,
                "ud_crit_vte": float(ud_c),
                "ud_crit_cs0": float(ud_c / cs0),
                "vph_crit_cs0": float(vc / cs0),
                "k_crit_lde": float(kc),
                "gamma_max_ud025": float(g_025),
                "k_max_ud025": None if np.isnan(k_025) else float(k_025),
                "gamma_max_ud050": float(g_050),
                "k_max_ud050": None if np.isnan(k_050) else float(k_050),
            })
    results["scan_maxwellian"] = scan_max
    print(f"[Scan 1A] Completed {len(scan_max)} Maxwellian (mu, theta) points in {time.time()-t0:.1f}s")

    # === Scan 1B: High-Z Physical Species Table at Fixed T_i / T_e ===
    # Demonstrates exact dual role of Z: theta = (T_i/T_e)/Z and mu = (A/Z)*1836.15
    species_list = [
        ("H+ (Z=1, A=1)", 1, 1.0),
        ("He2+ (Z=2, A=4)", 2, 4.0),
        ("Be4+ (Z=4, A=9)", 4, 9.0),
        ("C6+ (Z=6, A=12)", 6, 12.0),
        ("Al10+ (Z=10, A=27)", 10, 27.0),
        ("Ar18+ (Z=18, A=40)", 18, 40.0),
    ]
    scan_Z = []
    for sp_name, Z, A in species_list:
        mu = (A / Z) * 1836.15
        cs0 = 1.0 / math.sqrt(mu)
        for Ti_Te in [0.1, 0.5, 1.0, 2.0]:
            th = Ti_Te / Z
            ud_c, vc, kc = find_marginal_drift(
                e_max,
                lambda v, m=mu, t=th: ion_Fprime_single(v, m, t),
                lambda v, m=mu, t=th: ion_chi_unscaled_single(v, m, t),
                mu,
            )
            g_050, k_050, _, _, _ = find_max_growth_rate(
                e_max, lambda v, m=mu, t=th: ion_chi_unscaled_single(v, m, t), mu, 0.50
            ) if 0.50 > ud_c else (0.0, np.nan, np.nan, np.nan, np.nan)
            scan_Z.append({
                "species": sp_name, "Z": Z, "A": A, "mu": float(mu),
                "Ti_Te": Ti_Te, "theta": float(th),
                "ud_crit_vte": float(ud_c), "ud_crit_cs0": float(ud_c / cs0),
                "k_crit_lde": float(kc), "gamma_max_ud050": float(g_050),
            })
    results["scan_high_Z"] = scan_Z
    print(f"[Scan 1B] Completed {len(scan_Z)} high-Z species points in {time.time()-t0:.1f}s")

    # === Scan 1C: Two-Component (Cold + Hot) Magnetospheric Ions (mu=1836) ===
    # Exact verification of the drift-screened real-part existence condition
    #   theta_{c,eff}(u_d) < phi_max = max_zeta [-Re(1 + zeta Z(zeta))] = 0.284749,
    # branch-takeover threshold, and finite-k short-wavelength bifurcation.
    res_phi = minimize_scalar(lambda z: (1.0 + z * Z_fd(z)).real, bounds=(0.5, 4.0), method="bounded")
    phi_max_exact = float(-res_phi.fun)
    zeta_star_exact = float(res_phi.x)

    mu_p = 1836.15
    cs0_p = 1.0 / math.sqrt(mu_p)
    scan_twopop = []
    pure_hot_ud = {}
    for theta_h in [0.5, 1.0, 2.0]:
        ud_h0, _, _ = find_marginal_drift(
            e_max,
            lambda v, th=theta_h: ion_Fprime_single(v, mu_p, th),
            lambda v, th=theta_h: ion_chi_unscaled_single(v, mu_p, th),
            mu_p,
        )
        pure_hot_ud[theta_h] = float(ud_h0)
        for theta_c in [1e-3, 1e-2, 5e-2]:
            for f_c in [0.0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0]:
                if f_c == 0.0:
                    ud_c, vc, kc = find_marginal_drift(
                        e_max,
                        lambda v, th=theta_h: ion_Fprime_single(v, mu_p, th),
                        lambda v, th=theta_h: ion_chi_unscaled_single(v, mu_p, th),
                        mu_p,
                    )
                elif f_c == 1.0:
                    ud_c, vc, kc = find_marginal_drift(
                        e_max,
                        lambda v, tc=theta_c: ion_Fprime_single(v, mu_p, tc),
                        lambda v, tc=theta_c: ion_chi_unscaled_single(v, mu_p, tc),
                        mu_p,
                    )
                else:
                    ud_c, vc, kc = find_marginal_drift(
                        e_max,
                        lambda v, fc=f_c, tc=theta_c, th=theta_h: ion_Fprime_two_pop(v, mu_p, fc, tc, th),
                        lambda v, fc=f_c, tc=theta_c, th=theta_h: ion_chi_unscaled_two_pop(v, mu_p, fc, tc, th),
                        mu_p,
                    )
                # Static and drift-screened effective cold-ion temperature ratios
                if f_c > 0.0:
                    th_eff_static = (theta_c / f_c) * (1.0 + (1.0 - f_c) / theta_h)
                    chi_e_r = float(e_max["chi_unscaled"](vc - ud_c).real)
                    chi_h_r = float((1.0 - f_c) * ion_chi_unscaled_single(vc, mu_p, theta_h).real)
                    th_eff_screened = (theta_c / f_c) * (chi_e_r + chi_h_r)
                    vph_an = math.sqrt(f_c / (1.0 + (1.0 - f_c) / theta_h))
                    ud_an_cs0 = vph_an * (1.0 + (1.0 - f_c) * math.sqrt(mu_p) * (theta_h ** -1.5))
                    ud_an_vte = ud_an_cs0 * cs0_p
                else:
                    th_eff_static, th_eff_screened = None, None
                    vph_an, ud_an_cs0, ud_an_vte = np.nan, np.nan, np.nan
                scan_twopop.append({
                    "theta_h": theta_h, "theta_c": theta_c, "f_c": f_c,
                    "ud_crit_vte": float(ud_c), "ud_crit_cs0": float(ud_c / cs0_p),
                    "vph_crit_cs0": float(vc / cs0_p), "k_crit_lde": float(kc),
                    "theta_c_eff_static": None if th_eff_static is None else float(th_eff_static),
                    "theta_c_eff_screened": None if th_eff_screened is None else float(th_eff_screened),
                    "cold_branch_lowers_ud": bool(ud_c < 0.99 * pure_hot_ud[theta_h]),
                    "ud_analytic_vte": None if np.isnan(ud_an_vte) else float(ud_an_vte),
                    "ud_analytic_cs0": None if np.isnan(ud_an_cs0) else float(ud_an_cs0),
                })
    results["scan_two_pop_ions"] = scan_twopop

    # Exact audit of cold-ion branch takeover and finite-k bifurcation boundaries
    twopop_bounds = []
    for theta_h in [0.5, 1.0, 2.0]:
        ud_h0 = pure_hot_ud[theta_h]
        vth_cs0 = math.sqrt(theta_h)
        for theta_c in [1e-3, 1e-2, 5e-2]:
            # Locate branch takeover (u_{d,crit} < 0.99 * u_{d,crit}^{(h)}) via scan + bisection
            fcs = np.geomspace(5e-4, 0.95, 50)
            fc_take, th_take_static, th_take_screened = None, None, None
            fc_fk, th_fk_static = None, None
            prev_f = 0.0
            for fc in fcs:
                ud_c, vc, kc = find_marginal_drift(
                    e_max,
                    lambda v, f=fc, tc=theta_c, th=theta_h: ion_Fprime_two_pop(v, mu_p, f, tc, th),
                    lambda v, f=fc, tc=theta_c, th=theta_h: ion_chi_unscaled_two_pop(v, mu_p, f, tc, th),
                    mu_p,
                )
                is_cold_lowered = (ud_c < 0.99 * ud_h0)
                if fc_take is None and is_cold_lowered:
                    # Refine takeover bracket [prev_f, fc] via bisection
                    lo, hi = max(prev_f, 1e-5), float(fc)
                    for _ in range(18):
                        mid = 0.5 * (lo + hi)
                        um, _, _ = find_marginal_drift(
                            e_max,
                            lambda v, f=mid, tc=theta_c, th=theta_h: ion_Fprime_two_pop(v, mu_p, f, tc, th),
                            lambda v, f=mid, tc=theta_c, th=theta_h: ion_chi_unscaled_two_pop(v, mu_p, f, tc, th),
                            mu_p,
                        )
                        if um < 0.99 * ud_h0:
                            hi = mid
                        else:
                            lo = mid
                    fc_take = hi
                    ut, vt, _ = find_marginal_drift(
                        e_max,
                        lambda v, f=fc_take, tc=theta_c, th=theta_h: ion_Fprime_two_pop(v, mu_p, f, tc, th),
                        lambda v, f=fc_take, tc=theta_c, th=theta_h: ion_chi_unscaled_two_pop(v, mu_p, f, tc, th),
                        mu_p,
                    )
                    th_take_static = (theta_c / fc_take) * (1.0 + (1.0 - fc_take) / theta_h)
                    th_take_screened = (theta_c / fc_take) * (
                        float(e_max["chi_unscaled"](vt - ut).real)
                        + float((1.0 - fc_take) * ion_chi_unscaled_single(vt, mu_p, theta_h).real)
                    )
                if fc_fk is None and is_cold_lowered and (vc / cs0_p < 0.8 * vth_cs0) and (kc > 0.05):
                    lo, hi = max(prev_f, 1e-5), float(fc)
                    for _ in range(16):
                        mid = 0.5 * (lo + hi)
                        um, vm, km = find_marginal_drift(
                            e_max,
                            lambda v, f=mid, tc=theta_c, th=theta_h: ion_Fprime_two_pop(v, mu_p, f, tc, th),
                            lambda v, f=mid, tc=theta_c, th=theta_h: ion_chi_unscaled_two_pop(v, mu_p, f, tc, th),
                            mu_p,
                        )
                        if (um < 0.99 * ud_h0) and (vm / cs0_p < 0.8 * vth_cs0) and (km > 0.05):
                            hi = mid
                        else:
                            lo = mid
                    fc_fk = hi
                    th_fk_static = (theta_c / fc_fk) * (1.0 + (1.0 - fc_fk) / theta_h)
                prev_f = float(fc)
            twopop_bounds.append({
                "theta_h": theta_h, "theta_c": theta_c,
                "pure_hot_ud_crit_vte": ud_h0,
                "fc_takeover": None if fc_take is None else float(fc_take),
                "theta_c_eff_static_at_takeover": None if th_take_static is None else float(th_take_static),
                "theta_c_eff_screened_at_takeover": None if th_take_screened is None else float(th_take_screened),
                "fc_finite_k_onset": None if fc_fk is None else float(fc_fk),
                "theta_c_eff_static_at_finite_k": None if th_fk_static is None else float(th_fk_static),
            })
    # Check that EVERY cold-ion-lowered point in scan_two_pop_ions satisfies theta_c_eff_screened < phi_max
    cold_pts = [r for r in scan_twopop if 0.0 < r["f_c"] < 1.0 and r["cold_branch_lowers_ud"]]
    max_screened_on_cold = max(r["theta_c_eff_screened"] for r in cold_pts)
    assert max_screened_on_cold < phi_max_exact, f"Violation: {max_screened_on_cold} >= {phi_max_exact}"
    results["two_pop_exact_audit"] = {
        "phi_max_exact": phi_max_exact,
        "zeta_star_exact": zeta_star_exact,
        "num_cold_branch_points_checked": len(cold_pts),
        "max_theta_c_eff_screened_on_cold_branch": float(max_screened_on_cold),
        "all_satisfy_exact_necessary_bound": bool(max_screened_on_cold < phi_max_exact),
        "boundaries": twopop_bounds,
    }
    print(f"[Scan 1C] Completed {len(scan_twopop)} cold+hot points + boundary audit "
          f"(phi_max={phi_max_exact:.6f}, max screened={max_screened_on_cold:.4f}) in {time.time()-t0:.1f}s")

    # === Scan 1D: Non-Maxwellian Electrons (Kappa, Dum 3D flat-top, 1D flat-top) at mu=1836 ===
    nonmax_specs = [
        ("maxwellian", None),
        ("kappa", 2.5),
        ("kappa", 3.0),
        ("kappa", 5.0),
        ("kappa", 10.0),
        ("dum_3d", 3.0),
        ("dum_3d", 4.0),
        ("dum_3d", 5.0),
        ("dum_3d", 6.0),
        ("supergauss_1d", 3.0),
        ("supergauss_1d", 4.0),
        ("supergauss_1d", 5.0),
    ]
    scan_nonmax = []
    for kind, param in nonmax_specs:
        ed = make_electron_dist(kind, param)
        for th in [0.02, 0.1, 0.5, 1.0]:
            ud_c, vc, kc = find_marginal_drift(
                ed,
                lambda v, t=th: ion_Fprime_single(v, mu_p, t),
                lambda v, t=th: ion_chi_unscaled_single(v, mu_p, t),
                mu_p,
            )
            g_050, k_050, wr_050, _, _ = find_max_growth_rate(
                ed, lambda v, t=th: ion_chi_unscaled_single(v, mu_p, t), mu_p, 0.50
            ) if (not np.isnan(ud_c) and 0.50 > ud_c) else (0.0, np.nan, np.nan, np.nan, np.nan)
            scan_nonmax.append({
                "dist": ed["name"], "kind": kind, "param": param,
                "debye_factor": float(ed["debye_factor"]),
                "slope_ratio": float(ed["slope_ratio"]),
                "theta": th,
                "ud_crit_vte": float(ud_c),
                "ud_crit_cs0": float(ud_c / cs0_p),
                "vph_crit_cs0": float(vc / cs0_p),
                "k_crit_lde": float(kc),
                "gamma_max_ud050": float(g_050),
                "k_max_ud050": None if np.isnan(k_050) else float(k_050),
                "wr_max_ud050": None if np.isnan(wr_050) else float(wr_050),
            })
        print(f"  {ed['name']}: debye_fac={ed['debye_factor']:.4f}, slope_rat={ed['slope_ratio']:.4f}, ud_crit(th=0.1)/cs0={scan_nonmax[-3]['ud_crit_cs0']:.3f}, ud_crit(th=1)/vte={scan_nonmax[-1]['ud_crit_vte']:.4f}")
    results["scan_nonmaxwellian_e"] = scan_nonmax
    print(f"[Scan 1D] Completed {len(scan_nonmax)} non-Maxwellian electron points in {time.time()-t0:.1f}s")

    # === Scan 1E: Convective Transit-Time Persistence E-folding Map ===
    # For both out-of-plane EDR current drive (U_dz/c_s0 = sqrt(2/beta_e)*(d_i/delta))
    # and in-plane outflow drive (U_dx/c_s0 = 0.5*sqrt(mu)*sqrt(2/beta_e)),
    # evaluate N_e = (gamma_max/omega_pi) * (c/v_Ai) * (L_dr/d_i) * (v_Ai / max(v_out, v_g))
    # with consistent density conventions for Li+2025 PIC (at n_0 and at n_b = 0.2 n_0).
    s5 = math.sqrt(5.0)
    regimes = [
        {"name": "Li+2025 PIC at n_0 (Ti/Te=0.1, beta_e0=0.909)", "mu": 100.0, "theta": 0.1,
         "beta_e": 1.0 / 1.1, "c_vAi": 20.0, "L_di": 8.0, "delta_di": 0.25, "v_out_vAi": 1.0},
        {"name": "Li+2025 PIC at n_0 (Ti/Te=0.02, beta_e0=0.980)", "mu": 100.0, "theta": 0.02,
         "beta_e": 1.0 / 1.02, "c_vAi": 20.0, "L_di": 8.0, "delta_di": 0.25, "v_out_vAi": 1.0},
        {"name": "Li+2025 PIC at n_b=0.2 n_0 (Ti/Te=0.02, beta_eb=0.196)", "mu": 100.0, "theta": 0.02,
         "beta_e": 0.2 / 1.02, "c_vAi": 20.0 / s5, "L_di": 8.0 / s5, "delta_di": 0.25 / s5, "v_out_vAi": 1.0},
        {"name": "Magnetotail (cold-ion fc=0.1, Tc/Te=0.01, Th/Te=1, delta=0.10 d_i)", "mu": 1836.15, "theta": None,
         "f_c": 0.1, "theta_c": 0.01, "theta_h": 1.0, "beta_e": 0.2,
         "c_vAi": 300.0, "L_di": 20.0, "delta_di": 0.10, "v_out_vAi": 1.0},
        {"name": "Magnetotail (cold-ion fc=0.1, Tc/Te=0.01, Th/Te=1, delta=0.05 d_i)", "mu": 1836.15, "theta": None,
         "f_c": 0.1, "theta_c": 0.01, "theta_h": 1.0, "beta_e": 0.2,
         "c_vAi": 300.0, "L_di": 20.0, "delta_di": 0.05, "v_out_vAi": 1.0},
        {"name": "Solar Wind CS (Ti/Te=0.1)", "mu": 1836.15, "theta": 0.1, "beta_e": 1.0,
         "c_vAi": 5000.0, "L_di": 50.0, "delta_di": 0.05, "v_out_vAi": 1.0},
        {"name": "Solar Corona Flare CS (Ti/Te=0.1)", "mu": 1836.15, "theta": 0.1, "beta_e": 0.05,
         "c_vAi": 300.0, "L_di": 1e3, "delta_di": 0.05, "v_out_vAi": 1.0},
        {"name": "Laser Reconnection (Ar Z=18, A=40, Ti/Te=0.2)", "mu": (40.0 / 18.0) * 1836.15,
         "theta": 0.2 / 18.0, "beta_e": 4.0, "c_vAi": 1500.0, "L_di": 10.0, "delta_di": 0.05, "v_out_vAi": 1.0},
    ]
    scan_persist = []
    for reg in regimes:
        mu = reg["mu"]
        cs0 = 1.0 / math.sqrt(mu)
        be = reg["beta_e"]
        if reg["theta"] is not None:
            th = reg["theta"]
            ion_fp = lambda v, m=mu, t=th: ion_Fprime_single(v, m, t)
            ion_ch = lambda v, m=mu, t=th: ion_chi_unscaled_single(v, m, t)
        else:
            fc, tc, thh = reg["f_c"], reg["theta_c"], reg["theta_h"]
            ion_fp = lambda v, m=mu, f=fc, t1=tc, t2=thh: ion_Fprime_two_pop(v, m, f, t1, t2)
            ion_ch = lambda v, m=mu, f=fc, t1=tc, t2=thh: ion_chi_unscaled_two_pop(v, m, f, t1, t2)

        ud_c, vc, kc = find_marginal_drift(e_max, ion_fp, ion_ch, mu)
        # Out-of-plane current drift (capped at 3 v_te for linear growth evaluation)
        ud_z_cs0 = math.sqrt(2.0 / be) * (1.0 / reg["delta_di"])
        ud_z_vte = ud_z_cs0 * cs0
        # In-plane outflow drift (~ 0.5 v_Ae)
        ud_x_cs0 = 0.5 * math.sqrt(mu) * math.sqrt(2.0 / be)
        ud_x_vte = ud_x_cs0 * cs0

        g_z, k_z, wr_z, _, _ = find_max_growth_rate(e_max, ion_ch, mu, min(ud_z_vte, 3.0)) if ud_z_vte > ud_c else (0.0, np.nan, np.nan, np.nan, np.nan)
        g_x, k_x, wr_x, _, _ = find_max_growth_rate(e_max, ion_ch, mu, min(ud_x_vte, 3.0)) if ud_x_vte > ud_c else (0.0, np.nan, np.nan, np.nan, np.nan)

        # Group velocity v_g / v_Ai = (c_s0/v_Ai) * (1+k^2)^{-3/2} = sqrt(be/2) * (1+k^2)^{-3/2}
        def calc_Ne(g, k):
            if g <= 0 or np.isnan(k):
                return 0.0
            vg_vAi = math.sqrt(be / 2.0) * ((1.0 + k * k) ** -1.5)
            veff_vAi = max(reg["v_out_vAi"], vg_vAi)
            return g * reg["c_vAi"] * reg["L_di"] / veff_vAi

        scan_persist.append({
            "name": reg["name"],
            "ud_crit_vte": float(ud_c),
            "vph_crit_cs0": float(vc / cs0),
            "ud_z_vte": float(ud_z_vte),
            "ud_x_vte": float(ud_x_vte),
            "gamma_z_wpi": float(g_z),
            "k_z_lde": None if np.isnan(k_z) else float(k_z),
            "vph_z_cs0": None if (np.isnan(k_z) or np.isnan(wr_z)) else float(wr_z / k_z),
            "Ne_out_of_plane": float(calc_Ne(g_z, k_z)),
            "gamma_x_wpi": float(g_x),
            "k_x_lde": None if np.isnan(k_x) else float(k_x),
            "vph_x_cs0": None if (np.isnan(k_x) or np.isnan(wr_x)) else float(wr_x / k_x),
            "Ne_in_plane": float(calc_Ne(g_x, k_x)),
        })
        print(f"  [Persist] {reg['name']}: ud_c={ud_c:.3f} vte (vph_c={vc/cs0:.3f}) | "
              f"ud_z={ud_z_vte:.2f} (Ne={calc_Ne(g_z,k_z):.1f}) | ud_x={ud_x_vte:.2f} (Ne={calc_Ne(g_x,k_x):.1f})")
    results["scan_persistence_regimes"] = scan_persist

    here = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(here, "part1_dispersion_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    run_all()

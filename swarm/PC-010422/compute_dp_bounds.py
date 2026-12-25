#!/usr/bin/env python3
"""
Exact Gaussian-smeared Diósi–Penrose (DP) collapse energies, collapse times,
lattice-vs-continuum crossovers, universal W1/M_diff bounds, and radiation-
allowed R_0 intervals across detector records, macroscopic pointers, and
visual-perception criteria.

Single stated normalization throughout (Diósi normalization):
    E_DP(R_0) = (G / 2) \iint [rho_1(r) - rho_2(r)][rho_1(r') - rho_2(r')]
                              / |r - r'| d^3r d^3r'
              = (G / (4 pi^2)) \int (d^3k / k^2) |Delta rho_tilde(k)|^2 exp(-k^2 R_0^2),
    tau(R_0)  = hbar / E_DP(R_0).

Here each point constituent is smeared by the 3D Gaussian
    g_{R_0}(r) = (2 pi R_0^2)^{-3/2} exp(-r^2 / (2 R_0^2)).

Literature convention conversion:
    Figurato et al. (2024, arXiv:2406.18494), Donadi et al. (2021, Nat. Phys.
    17, 74), and Majorana (2022/2023, PRL 129 080401 / 130 239902) use an
    8*pi larger rate (Penrose normalization), i.e. E_Penrose = 8*pi * E_DP,
    tau_Penrose = tau_DP / (8*pi), and radiation rate Gamma_Penrose = 8*pi * Gamma_DP.
    XENONnT (2026, PRL 136 120201, arXiv:2506.05507) uses Diósi normalization,
    giving R_0 > 4.5e-10 m (95% C.L.) and R_0 > 4.9e-10 m (90% C.L.).

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
        python3 submission/PC-010422/compute_dp_bounds.py
"""
from __future__ import annotations

import json
import math
import os
from dataclasses import dataclass
from typing import Callable, Dict, List, Optional, Tuple

import numpy as np
from scipy import integrate, optimize, special

# ---------------------------------------------------------------------------
# CODATA 2018/2022 SI constants (exact or latest accepted values)
# ---------------------------------------------------------------------------
G = 6.67430e-11          # m^3 kg^-1 s^-2
HBAR = 1.054571817e-34   # J s
C_LIGHT = 299792458.0    # m s^-1
E_CHARGE = 1.602176634e-19  # C
EPS0 = 8.8541878128e-12  # F m^-1
K_B = 1.380649e-23       # J K^-1
M_U = 1.66053906660e-27  # kg
M_E = 9.1093837015e-31   # kg
M_C12 = 12.011 * M_U     # kg (standard atomic weight of carbon)
EIGHT_PI = 8.0 * math.pi

# Radiation lower bounds on R_0 in Diósi normalization (m)
R0_XENON_95 = 4.5e-10                           # Aprile et al. PRL 136, 120201 (2026), 95% C.L.
R0_XENON_90 = 4.9e-10                           # Aprile et al. PRL 136, 120201 (2026), 90% C.L.
R0_MAJORANA_95 = 2.54e-10 / EIGHT_PI**(1.0/3.0) # 8.67e-11 m (converted from 8pi norm)
R0_LNGS_95 = 0.54e-10 / EIGHT_PI**(1.0/3.0)     # 1.84e-11 m (converted from 8pi norm)
R0_CANTILEVER = 4.6e-12                         # Vinante & Ulbricht AVS QS 3, 045602 (2021) (Diósi norm)


# ---------------------------------------------------------------------------
# Exact 1D Gaussian-smoothed box overlap kernels (Schwinger representation)
# ---------------------------------------------------------------------------
def _Phi(a: float, s: float) -> float:
    """
    Second antiderivative of K(u; s) = exp(-u^2/(4 s^2)) / (2 sqrt(pi) s),
    normalized so Phi(0)=0, Phi'(0)=0:
        Phi(a; s) = (a/2) erf(a/(2s)) + (s/sqrt(pi)) (exp(-a^2/(4s^2)) - 1).
    Even in a: Phi(-a; s) = Phi(a; s).
    Uses erfc for large |a|/(2s) to prevent catastrophic cancellation!
    """
    x = abs(a) / (2.0 * s)
    if x < 1.0:
        # Series for (x * erf(x) + (exp(-x^2) - 1)/sqrt(pi)) * s
        # Wait: exact formula is completely accurate for x < 6; use erfc for x >= 6.
        return s * (x * math.erf(x) + math.expm1(-x * x) / math.sqrt(math.pi))
    else:
        # x*erf(x) = x - x*erfc(x); avoid losing precision in x*erfc(x) - exp(-x^2)/sqrt(pi)
        return s * (x - 1.0 / math.sqrt(math.pi) - x * math.erfc(x) + math.exp(-x * x) / math.sqrt(math.pi))


def _psi_diff(L: float, delta: float, s: float) -> float:
    """
    Cancellation-safe computation of
        J(L, 0; s) - J(L, delta; s)
    where
        J(L, delta; s) = (1/L^2) int_{-L}^{L} (L - |u|) K(u - delta; s) du
                       = [Phi(L-delta; s) + Phi(L+delta; s) - 2 Phi(delta; s)] / L^2
                       = (1/(2 pi)) int dk exp(-k^2 s^2) cos(k delta) sinc^2(kL/2).
    """
    if delta == 0.0:
        return 0.0
    if L == 0.0:
        # 2D sheet limit (zero thickness)
        x = delta / (2.0 * s)
        return -math.expm1(-x * x) / (2.0 * math.sqrt(math.pi) * s)

    # For very large s relative to max(L, |delta|), compute directly in k-space
    # using small-k Taylor series of [1 - cos(k delta)] sinc^2(kL/2) to avoid
    # catastrophic cancellation in Phi combinations!
    scale = max(L, abs(delta))
    if s > 5.0 * scale:
        # Gauss-Hermite-like integral of sum of terms:
        # J(0)-J(delta) = (1/pi) int_0^inf dk exp(-k^2 s^2) [1 - cos(k delta)] sinc^2(kL/2)
        # Substitute t = k * s:
        def integrand_t(t: float) -> float:
            u = t * delta / (2.0 * s)
            v = t * L / (2.0 * s)
            s1 = math.sin(u)
            sinc_v = 1.0 if abs(v) < 1e-8 else math.sin(v) / v
            return math.exp(-t * t) * 2.0 * s1 * s1 * sinc_v * sinc_v
        # 8-point Gauss-Hermite on [0, inf) via fixed high-accuracy rule
        # Wait: even faster & exact to 1e-15: exact series in (delta/2s)^2 and (L/2s)^2!
        # Since [1 - cos(k d)] sinc^2(k L/2) = sum_{n>=1} c_n (k)^2n,
        # let a = delta/(2s), b = L/(2s). Both <= 0.1!
        a = delta / (2.0 * s)
        b = L / (2.0 * s)
        # Use 12-term Chebyshev / Taylor exact expansion of:
        #   2 sin^2(a t) * (sin(b t)/(b t))^2, integrated with (1/(pi s)) int_0^inf exp(-t^2) dt.
        # Recall: int_0^inf exp(-t^2) t^{2n} dt = (1/2) Gamma(n + 1/2).
        # Or simply use exact Fourier identity with 16-pt Gauss-Legendre on t in [0, 8]!
        val = 0.0
        for t, w in zip(_GL_T, _GL_W):
            u = a * t
            v = b * t
            su = math.sin(u)
            sv = 1.0 if v < 1e-8 else math.sin(v) / v
            val += w * math.exp(-t * t) * 2.0 * su * su * sv * sv
        return val / (math.pi * s)

    # Also handle very small delta relative to L (e.g. piezo displacement 5 nm vs 1 mm!)
    # and very small delta relative to s!
    if abs(delta) < 1e-3 * min(L, s):
        # Use exact Taylor series in delta:
        # J(L, 0; s) - J(L, delta; s) = -(1/2) J''(0) delta^2 - (1/24) J''''(0) delta^4 - ...
        # Recall J(delta) = [Phi(L-delta) + Phi(L+delta) - 2 Phi(delta)] / L^2.
        # Since Phi'' = K, Phi'''' = K'':
        #   J''(0)  = [2 K(L) - 2 K(0)] / L^2 = -2 [K(0) - K(L)] / L^2
        #   J''''(0)= [2 K''(L) - 2 K''(0)] / L^2
        #   J^(6)(0)= [2 K^(4)(L) - 2 K^(4)(0)] / L^2
        def K_even_derivs(x: float) -> Tuple[float, float, float]:
            # K(x) = C * exp(-x^2/(4s^2)), C = 1/(2 sqrt(pi) s)
            # With z = x/(2s): d/dx = (1/(2s)) d/dz.
            # d^0 exp(-z^2) = H_0(z) exp(-z^2)
            # d^2 exp(-z^2) = (4z^2 - 2) exp(-z^2)
            # d^4 exp(-z^2) = (16z^4 - 48z^2 + 12) exp(-z^2)
            z = x / (2.0 * s)
            e = math.exp(-z * z)
            c0 = 1.0 / (2.0 * math.sqrt(math.pi) * s)
            inv2s2 = 1.0 / (4.0 * s * s)
            inv2s4 = inv2s2 * inv2s2
            d0 = c0 * e
            d2 = c0 * (4.0 * z * z - 2.0) * e * inv2s2
            d4 = c0 * (16.0 * z**4 - 48.0 * z * z + 12.0) * e * inv2s4
            return d0, d2, d4
        k0, k2_0, k4_0 = K_even_derivs(0.0)
        kL, k2_L, k4_L = K_even_derivs(L)
        if L / (2.0 * s) < 1e-3:
            # Also small L/s: expand in z_L = L/(2s) directly via k-space GL!
            a = delta / (2.0 * s)
            b = L / (2.0 * s)
            val = 0.0
            for t, w in zip(_GL_T, _GL_W):
                u = a * t
                v = b * t
                su = math.sin(u)
                sv = 1.0 if v < 1e-8 else math.sin(v) / v
                val += w * math.exp(-t * t) * 2.0 * su * su * sv * sv
            return val / (math.pi * s)
        J2 = 2.0 * (kL - k0) / (L * L)
        J4 = 2.0 * (k2_L - k2_0) / (L * L)
        J6 = 2.0 * (k4_L - k4_0) / (L * L)
        d2 = delta * delta
        return -0.5 * J2 * d2 - (1.0 / 24.0) * J4 * d2 * d2 - (1.0 / 720.0) * J6 * d2 * d2 * d2

    # General regime: use exact Phi formula, taking care of linear cancellation when s << L
    # Note: Phi(a; s) = s [ x - 1/sqrt(pi) - x erfc(x) + exp(-x^2)/sqrt(pi) ] for x=|a|/(2s)
    # The linear term `x` cancels inside Phi(L-delta)+Phi(L+delta)-2Phi(delta) when L >= delta:
    #   (|L-delta| + |L+delta| - 2|delta|) / 2 = L - |delta| for |delta|<=L, 0 for |delta|>L!
    # So write Phi_rem(a; s) = Phi(a; s) - |a|/2!
    def Phi_rem(a: float) -> float:
        x = abs(a) / (2.0 * s)
        return s * (-x * math.erfc(x) + math.exp(-x * x) / math.sqrt(math.pi) - 1.0 / math.sqrt(math.pi))

    J0_lin = 1.0 / L
    Jd_lin = max(L - abs(delta), 0.0) / (L * L)
    rem0 = (2.0 * Phi_rem(L) - 2.0 * Phi_rem(0.0)) / (L * L)
    remd = (Phi_rem(L - delta) + Phi_rem(L + delta) - 2.0 * Phi_rem(delta)) / (L * L)
    return (J0_lin - Jd_lin) + (rem0 - remd)


def J_box(L: float, delta: float, s: float) -> float:
    """
    Exact 1D Gaussian-smoothed box autocorrelation:
        J(L, delta; s) = (1/(2 pi)) int dk exp(-k^2 s^2) cos(k delta) sinc^2(kL/2).
    """
    if L == 0.0:
        x = delta / (2.0 * s)
        return math.exp(-x * x) / (2.0 * math.sqrt(math.pi) * s)
    if s > 5.0 * max(L, abs(delta)):
        a = delta / (2.0 * s)
        b = L / (2.0 * s)
        val = 0.0
        for t, w in zip(_GL_T, _GL_W):
            v = b * t
            sv = 1.0 if v < 1e-8 else math.sin(v) / v
            val += w * math.exp(-t * t) * math.cos(2.0 * a * t) * sv * sv
        return val / (math.pi * s)

    def Phi_rem(a: float) -> float:
        x = abs(a) / (2.0 * s)
        return s * (-x * math.erfc(x) + math.exp(-x * x) / math.sqrt(math.pi) - 1.0 / math.sqrt(math.pi))

    lin = max(L - abs(delta), 0.0) / (L * L)
    rem = (Phi_rem(L - delta) + Phi_rem(L + delta) - 2.0 * Phi_rem(delta)) / (L * L)
    return lin + rem


def J_cross(L1: float, L2: float, c: float, s: float) -> float:
    """
    Exact 1D Gaussian-smoothed cross-correlation of two uniform intervals:
      I1 = [-L1/2, L1/2], I2 = [c - L2/2, c + L2/2]:
        J_12(c; s) = (1/(L1 L2)) int_{I1} dx int_{I2} dy K(x - y; s)
                   = [Phi((L1+L2)/2 + c) + Phi((L1+L2)/2 - c)
                      - Phi((L1-L2)/2 + c) - Phi((L1-L2)/2 - c)] / (L1 L2).
    """
    if L1 == 0.0 and L2 == 0.0:
        x = c / (2.0 * s)
        return math.exp(-x * x) / (2.0 * math.sqrt(math.pi) * s)
    if L1 == 0.0:
        # int_{c-L2/2}^{c+L2/2} K(y; s) dy / L2 = [erf((c+L2/2)/(2s)) - erf((c-L2/2)/(2s))] / (2 L2)
        return 0.5 * (math.erf((c + 0.5 * L2) / (2.0 * s)) - math.erf((c - 0.5 * L2) / (2.0 * s))) / L2
    if L2 == 0.0:
        return J_cross(L2, L1, -c, s)
    if s > 5.0 * max(L1, L2, abs(c)):
        a = c / (2.0 * s)
        b1 = L1 / (2.0 * s)
        b2 = L2 / (2.0 * s)
        val = 0.0
        for t, w in zip(_GL_T, _GL_W):
            v1 = b1 * t
            v2 = b2 * t
            sv1 = 1.0 if v1 < 1e-8 else math.sin(v1) / v1
            sv2 = 1.0 if v2 < 1e-8 else math.sin(v2) / v2
            val += w * math.exp(-t * t) * math.cos(2.0 * a * t) * sv1 * sv2
        return val / (math.pi * s)

    def Phi_rem(a: float) -> float:
        x = abs(a) / (2.0 * s)
        return s * (-x * math.erfc(x) + math.exp(-x * x) / math.sqrt(math.pi) - 1.0 / math.sqrt(math.pi))

    p = 0.5 * (L1 + L2)
    m = 0.5 * abs(L1 - L2)
    lin = 0.5 * (abs(p + c) + abs(p - c) - abs(m + c) - abs(m - c)) / (L1 * L2)
    rem = (Phi_rem(p + c) + Phi_rem(p - c) - Phi_rem(m + c) - Phi_rem(m - c)) / (L1 * L2)
    return lin + rem


# Precompute 48-point Gauss-Legendre rule on t in [0, 8] (exp(-64) ~ 1.6e-28)
_gl_x, _gl_w = np.polynomial.legendre.leggauss(48)
_GL_T = 4.0 * (_gl_x + 1.0)
_GL_W = 4.0 * _gl_w


def _integrate_log_s(
    f_of_s: Callable[[float], float],
    R0: float,
    char_lengths: List[float],
    epsrel: float = 1e-11,
    epsabs: float = 0.0,
    limit: int = 200,
    s_max_factor: float = 1e6,
) -> Tuple[float, float]:
    """
    Integrate int_{R0}^{inf} s * f_of_s(s) ds via substitution u = ln(s / R0),
    so ds = s du, integrand = s^2 * f_of_s(s).
    Breakpoints are placed at all positive characteristic lengths in char_lengths
    (plus 0.1x, 10x where helpful) to guarantee high accuracy across multi-scale
    geometries spanning 10+ decades!
    """
    # Filter positive characteristic lengths > R0
    s_max_ref = max([R0] + [L for L in char_lengths if L > 0])
    u_max = math.log(s_max_factor * s_max_ref / R0)
    pts = set()
    for L in char_lengths:
        if L > 0:
            for fac in (0.5, 1.0, 2.0, 10.0):
                val = L * fac
                if R0 < val < R0 * math.exp(u_max):
                    pts.add(math.log(val / R0))
    # Also add decade breaks across [0, u_max]
    dec = 1.0
    while dec < u_max:
        pts.add(dec)
        dec *= 2.0
    points = sorted(pts)

    total = 0.0
    err_tot = 0.0
    edges = [0.0] + points + [u_max]
    for a, b in zip(edges[:-1], edges[1:]):
        if b - a < 1e-14:
            continue
        def g(u: float) -> float:
            s = R0 * math.exp(u)
            return s * s * f_of_s(s)
        val, err = integrate.quad(g, a, b, epsabs=epsabs, epsrel=epsrel, limit=limit)
        total += val
        err_tot += err
    return total, err_tot


def E_DP_block(
    M: float,
    Lx: float,
    Ly: float,
    Lz: float,
    d: Tuple[float, float, float],
    R0: float,
    epsrel: float = 1e-11,
    limit: int = 200,
    s_max_factor: float = 1e6,
) -> Tuple[float, float]:
    """
    Exact Gaussian-smeared Diósi–Penrose energy E_DP(R_0) [J] for a uniform
    rectangular block Lx x Ly x Lz of mass M rigidly displaced by (dx, dy, dz).
    Set Lz = 0 for an exact zero-thickness 2D rectangular sheet (e.g. graphene).
    Returns (E_DP, estimated_abs_error).
    """
    dx, dy, dz = d
    # Pick non-zero displacement axes cleanly to avoid cancellation in J0 - Jd
    def f(s: float) -> float:
        j0x = J_box(Lx, 0.0, s)
        j0y = J_box(Ly, 0.0, s)
        j0z = J_box(Lz, 0.0, s)
        # Telescoping sum: J0x*J0y*J0z - Jdx*Jdy*Jdz
        # = (J0x-Jdx)*J0y*J0z + Jdx*(J0y-Jdy)*J0z + Jdx*Jdy*(J0z-Jdz)
        djx = _psi_diff(Lx, dx, s) if dx != 0.0 else 0.0
        djy = _psi_diff(Ly, dy, s) if dy != 0.0 else 0.0
        djz = _psi_diff(Lz, dz, s) if dz != 0.0 else 0.0
        jdx = j0x - djx
        jdy = j0y - djy
        return djx * j0y * j0z + jdx * djy * j0z + jdx * jdy * djz

    char = [Lx, Ly, Lz, abs(dx), abs(dy), abs(dz)]
    val, err = _integrate_log_s(f, R0, char, epsrel=epsrel, limit=limit, s_max_factor=s_max_factor)
    pref = EIGHT_PI * G * M * M
    return pref * val, pref * err


def E_DP_multilayer_z(
    Lx: float,
    Ly: float,
    layers1: List[Tuple[float, float, float]],  # list of (mass, z_center, thickness)
    layers2: List[Tuple[float, float, float]],
    R0: float,
    epsrel: float = 1e-11,
    limit: int = 200,
    s_max_factor: float = 1e6,
) -> Tuple[float, float]:
    """
    Exact Gaussian-smeared E_DP(R_0) [J] for two configurations of stacked
    rectangular slabs all sharing lateral footprint Lx x Ly (aligned in x,y).
    Each layer is (mass_i, z_center_i, thickness_i).
    Uses the exact identity:
      Delta rho(r) = sum_a sigma_a * w_a(r),  with w_a = +1 for layers1, -1 for layers2.
    For small fractional thickness changes (e.g. capacitor dielectric compression),
    pass the exact difference layers directly if needed; otherwise high-precision
    subtraction with float64/quad handles ~1e-6 relative shifts cleanly (for
    ~1e-12 shifts like capacitor Delta d / d = 3e-11, use analytic Delta-layer
    perturbation or exact expanded surface-sheet + volume-change decomposition!).
    """
    all_layers = [(+1.0, m, z, t) for (m, z, t) in layers1] + [(-1.0, m, z, t) for (m, z, t) in layers2]
    char = [Lx, Ly]
    for _, _, z, t in all_layers:
        char.extend([abs(z), t])

    def f(s: float) -> float:
        jxy = J_box(Lx, 0.0, s) * J_box(Ly, 0.0, s)
        acc = 0.0
        for i, (si, mi, zi, ti) in enumerate(all_layers):
            acc += mi * mi * J_cross(ti, ti, 0.0, s)
            for j in range(i + 1, len(all_layers)):
                sj, mj, zj, tj = all_layers[j]
                acc += 2.0 * si * sj * mi * mj * J_cross(ti, tj, zi - zj, s)
        return 0.5 * jxy * acc

    val, err = _integrate_log_s(f, R0, char, epsrel=epsrel, limit=limit, s_max_factor=s_max_factor)
    pref = EIGHT_PI * G
    return pref * val, pref * err


def E_DP_capacitor_exact(
    Lx: float,
    Ly: float,
    d_diel: float,
    rho_diel: float,
    d_plate: float,
    rho_plate: float,
    delta_d: float,
    R0: float,
    epsrel: float = 1e-11,
    limit: int = 200,
    s_max_factor: float = 1e6,
) -> Tuple[float, float]:
    """
    EXACT first-order (in delta_d / d_diel << 1, exact in R_0, Lx, Ly, d_diel, d_plate!)
    Gaussian-smeared E_DP(R_0) [J] for a symmetrically compressed parallel-plate
    capacitor (Quandt-Wiese Fig. 7):
      - Dielectric spans [-d_diel/2, +d_diel/2] in state 1 and
        [-(d_diel-delta_d)/2, +(d_diel-delta_d)/2] in state 2 (mass conserved!).
      - Two plates of thickness d_plate sit flush against the dielectric faces,
        shifting inward by delta_d/2 each.
    To eliminate catastrophic float64 cancellation when delta_d ~ 3e-14 m vs
    d_diel = 1e-3 m, we compute the EXACT linear mass-density perturbation
        Delta rho(z) = lim_{eps->0} [rho_2(z) - rho_1(z)]
                     = delta_d * [
                         (rho_diel / d_diel) * rect(z; d_diel)
                       - (rho_diel / 2) * (delta(z - d_diel/2) + delta(z + d_diel/2))
                       + (rho_plate / 2) * (delta(z - d_diel/2) + delta(z + d_diel/2))
                       - (rho_plate / 2) * (delta(z - z_out) + delta(z + z_out))
                       ]
    where z_out = d_diel/2 + d_plate!
    Check mass conservation:
      int Delta rho(z) dz / delta_d = rho_diel - rho_diel + rho_plate - rho_plate = 0!
    Check dipole moment (even in z!):
      int z Delta rho(z) dz = 0!
    Check net coefficients of the 4 delta-sheets + 1 uniform slab:
      - uniform slab [-d_diel/2, d_diel/2]: weight w0 = +rho_diel (mass/area per unit delta_d = rho_diel)
      - sheets at +- d_diel/2: weight w1 = (rho_plate - rho_diel) / 2 each
      - sheets at +- z_out:    weight w2 = -rho_plate / 2 each
    Check infinite-slab continuum limit (R_0 << d_diel, d_plate << Lx, Ly)!
      Electric/gravitational field g(z) satisfies dg/dz = -4 pi G Delta rho(z):
      - For |z| > z_out: g = 0.
      - For d_diel/2 < |z| < z_out: |g| = 4 pi G (rho_plate / 2) delta_d = 2 pi G rho_plate delta_d.
        Int g^2 dz / (8 pi G) = 2 * d_plate * (2 pi G rho_plate delta_d)^2 / (8 pi G)
                              = pi G d_plate rho_plate^2 delta_d^2!
        Compare Quandt-Wiese Eq. (31): 2 pi G A * (1/2) d_plate rho_plate^2 delta_d^2 = pi G V_plate rho_plate^2 delta_d^2! EXACT!!
      - For 0 < z < d_diel/2: g(z) = -4 pi G delta_d * (rho_diel * z / d_diel - rho_diel/2)
        Wait: check jump at z = d_diel/2!
        g(d_diel/2+) = -4 pi G delta_d (-rho_plate/2) = +2 pi G rho_plate delta_d.
        Jump across w1 = (rho_plate - rho_diel)/2: -4 pi G delta_d w1 = -2 pi G (rho_plate - rho_diel) delta_d.
        So g(d_diel/2-) = +2 pi G rho_diel delta_d!
        Inside [0, d_diel/2], dg/dz = -4 pi G delta_d (rho_diel / d_diel), so g(z) = 4 pi G rho_diel delta_d * (z / d_diel)!
        Int_{-d/2}^{d/2} g^2 dz / (8 pi G) = 2 * (1/(8 pi G)) * (4 pi G rho_diel delta_d)^2 * (1/d_diel^2) * (d_diel^3 / 24)
                                           = (2 pi G / 12) d_diel rho_diel^2 delta_d^2!
        Compare Quandt-Wiese Eq. (31): 2 pi G A * (1/12) d_diel rho_diel^2 delta_d^2! EXACT!!
    """
    A = Lx * Ly
    z1 = 0.5 * d_diel
    z2 = 0.5 * d_diel + d_plate
    # Express Delta rho / (A * delta_d) as weighted sum of (w_i, z_i, t_i):
    # w_i has units of kg/m^2 (surface mass density per unit delta_d), multiplied by A * delta_d gives kg!
    terms = [
        (rho_diel, 0.0, d_diel),
        (0.5 * (rho_plate - rho_diel), +z1, 0.0),
        (0.5 * (rho_plate - rho_diel), -z1, 0.0),
        (-0.5 * rho_plate, +z2, 0.0),
        (-0.5 * rho_plate, -z2, 0.0),
    ]
    char = [Lx, Ly, d_diel, d_plate, z2]

    def f(s: float) -> float:
        jxy = J_box(Lx, 0.0, s) * J_box(Ly, 0.0, s)
        if s > 5.0 * z2:
            # Cancellation-free k_z-space Gauss-Legendre integral!
            # Delta rho_z(k_z)/(A dd) = rho_diel*(sinc(k d/2) - cos(k d/2))
            #                         + rho_plate*(cos(k d/2) - cos(k z2))
            val = 0.0
            for t, w in zip(_GL_T, _GL_W):
                kz = t / s
                u1 = 0.5 * kz * d_diel
                u2 = kz * z2
                if u1 < 1e-3:
                    u1_2 = u1 * u1
                    t1 = u1_2 / 3.0 - u1_2 * u1_2 / 30.0 + u1_2**3 / 840.0
                else:
                    t1 = math.sin(u1) / u1 - math.cos(u1)
                t2 = 2.0 * math.sin(0.5 * (u2 + u1)) * math.sin(0.5 * (u2 - u1))
                amp = rho_diel * t1 + rho_plate * t2
                val += w * math.exp(-t * t) * amp * amp
            return jxy * val / (2.0 * math.pi * s)
        acc = 0.0
        for i, (wi, zi, ti) in enumerate(terms):
            acc += wi * wi * J_cross(ti, ti, 0.0, s)
            for j in range(i + 1, len(terms)):
                wj, zj, tj = terms[j]
                acc += 2.0 * wi * wj * J_cross(ti, tj, zi - zj, s)
        return 0.5 * jxy * acc

    val, err = _integrate_log_s(f, R0, char, epsrel=epsrel, limit=limit, s_max_factor=s_max_factor)
    pref = EIGHT_PI * G * (A * delta_d) ** 2
    return pref * val, pref * err


def E_DP_piezo_mirror_disk_exact(
    R: float,
    d_piezo: float,
    rho_piezo: float,
    d_mirror: float,
    rho_mirror: float,
    delta_s: float,
    R0: float,
    epsrel: float = 1e-11,
    limit: int = 200,
    s_max_factor: float = 1e6,
) -> Tuple[float, float]:
    """
    EXACT (for delta_s << d_piezo, d_mirror; exact in R_0, R, d_piezo, d_mirror,
    INCLUDING piezo-mirror cross-term!) Gaussian-smeared E_DP(R_0) [J] for a
    cylindrical piezo actuator (extending from z=0 to z=d_piezo) pushing a
    cylindrical mirror (z=d_piezo to z=d_piezo+d_mirror) rigidly by delta_s!
    Linear perturbation Delta rho(z) / delta_s:
      - Piezo [0, d_piezo]: uniform -rho_piezo / d_piezo, plus delta-sheet +rho_piezo at z=d_piezo
        (Check mass conservation: -rho_piezo + rho_piezo = 0!)
      - Mirror [d_piezo, d_piezo+d_mirror]: delta-sheet -rho_mirror at z=d_piezo,
        plus delta-sheet +rho_mirror at z=d_piezo+d_mirror!
        (Check mass conservation: -rho_mirror + rho_mirror = 0!)
    Notice the total mass dipole difference is:
      Delta D_z / delta_s = A * (0.5 * rho_piezo * d_piezo + rho_mirror * d_mirror)
                          = 0.5 * M_piezo + M_mirror!
    For the transverse Gaussian-smoothed autocorrelation of a disk of radius R:
      J_disk(R; s) = (1/(2 pi)) int_0^inf k_perp dk_perp exp(-k_perp^2 s^2) [2 J_1(k_perp R)/(k_perp R)]^2
                   = (1/(pi R^2)) [1 - exp(-x) (I_0(x) + I_1(x))],  x = R^2 / (2 s^2)!
      Check: as s -> 0 (x -> inf), I_0(x)+I_1(x) ~ 2 e^x / sqrt(2 pi x) -> 0, so J_disk -> 1/(pi R^2) = 1/A!
             as s -> inf (x -> 0), 1 - (1-x)(1 + x/2) = x/2? Wait: I_0 = 1+x^2/4, I_1 = x/2,
             e^-x (1 + x/2 + x^2/4) = 1 - x/2 + x^2/4, so 1 - (...) = x/2 = R^2/(4s^2),
             giving J_disk -> 1/(4 pi s^2) = [1/(2 sqrt(pi) s)]^2!! EXACT!!
    """
    A = math.pi * R * R
    terms = [
        (-rho_piezo, 0.5 * d_piezo, d_piezo),
        (rho_piezo - rho_mirror, d_piezo, 0.0),
        (rho_mirror, d_piezo + d_mirror, 0.0),
    ]
    char = [R, d_piezo, d_mirror, d_piezo + d_mirror]

    def J_disk(s: float) -> float:
        x = R * R / (2.0 * s * s)
        if x < 1e-4:
            # Exact Taylor series of (1 - exp(-x)(I0(x)+I1(x))) / (pi R^2)
            # = (1/(4 pi s^2)) * [1 - x/2 + 5 x^2 / 24 - 7 x^3 / 96 + ...]
            # Check via k-integral: int_0^inf u e^{-u^2} [2 J1(b u)/(b u)]^2 du, b = R/s = sqrt(2x)
            # [2 J1(y)/y]^2 = (1 - y^2/8 + y^4/192 - ...)^2 = 1 - y^2/4 + 5 y^4/192 - ...
            # With y^2 = 2 x u^2 and int 2u e^{-u^2} u^{2n} du = n!:
            # 1 - x/2 + 5 x^2 / 24 ... Wait: let's check:
            # y^4/192 * 2 + y^4/64 = y^4 * (2/192 + 3/192) = 5 y^4 / 192.
            # y^4 = 4 x^2 u^4, integral factor = 2! = 2, so 5 * 4 * 2 / 192 = 40/192 = 5/24!
            # Next term: (2 J1(y)/y)^2 has -y^6/(9216)*2 - y^6/(1536) = -y^6*(1/4608 + 3/4608) = -y^6/1152
            # Wait: 2 J1(y)/y = 1 - y^2/8 + y^4/192 - y^6/9216.
            # Coeff of y^6 in square: -2/9216 - 2*(1/8)*(1/192) = -1/4608 - 1/768 = -7/4608.
            # y^6 = 8 x^3 u^6, integral factor = 3! = 6, so -7 * 48 / 4608 = -7/96! EXACT!
            return (1.0 - 0.5 * x + (5.0 / 24.0) * x * x - (7.0 / 96.0) * x**3) / (4.0 * math.pi * s * s)
        return (1.0 - (special.i0e(x) + special.i1e(x))) / (math.pi * R * R)

    def f(s: float) -> float:
        jxy = J_disk(s)
        if s > 5.0 * (d_piezo + d_mirror):
            # Cancellation-free k_z-space Gauss-Legendre integral!
            # Piezo: rho_p * [exp(-i k d_p/2) - sinc(k d_p/2)] * exp(-i k d_p/2)
            # Mirror: -2i rho_m * sin(k d_m/2) * exp(-i k (d_p + d_m/2))
            val = 0.0
            for t, w in zip(_GL_T, _GL_W):
                kz = t / s
                up = 0.5 * kz * d_piezo
                um = 0.5 * kz * d_mirror
                if up < 1e-3:
                    up2 = up * up
                    rp = -up2 / 3.0 + up2 * up2 / 30.0
                else:
                    rp = math.cos(up) - math.sin(up) / up
                ip = -math.sin(up)
                ph_p = kz * (0.5 * d_piezo)
                ph_m = kz * (d_piezo + 0.5 * d_mirror)
                cp, sp = math.cos(ph_p), math.sin(ph_p)
                cm, sm = math.cos(ph_m), math.sin(ph_m)
                re_p = rho_piezo * (rp * cp + ip * sp)
                im_p = rho_piezo * (ip * cp - rp * sp)
                # Mirror term: -2i rho_m sin(um) (cm - i sm) = -2 rho_m sin(um) (sm + i cm)
                ms = -2.0 * rho_mirror * math.sin(um)
                re_tot = re_p + ms * sm
                im_tot = im_p + ms * cm
                val += w * math.exp(-t * t) * (re_tot * re_tot + im_tot * im_tot)
            return jxy * val / (2.0 * math.pi * s)
        acc = 0.0
        for i, (wi, zi, ti) in enumerate(terms):
            acc += wi * wi * J_cross(ti, ti, 0.0, s)
            for j in range(i + 1, len(terms)):
                wj, zj, tj = terms[j]
                acc += 2.0 * wi * wj * J_cross(ti, tj, zi - zj, s)
        return 0.5 * jxy * acc

    val, err = _integrate_log_s(f, R0, char, epsrel=epsrel, limit=limit, s_max_factor=s_max_factor)
    pref = EIGHT_PI * G * (A * delta_s) ** 2
    return pref * val, pref * err


def E_DP_sphere_displaced(
    M: float,
    R: float,
    d: float,
    R0: float,
    epsrel: float = 1e-11,
    limit: int = 300,
) -> Tuple[float, float]:
    """
    Exact Gaussian-smeared E_DP(R_0) [J] for a uniform sphere of radius R and
    mass M rigidly displaced by d:
        E_DP(R_0) = (G M^2 / pi) int_0^inf dk [2 - 2 sinc(kd)] [3 j_1(kR)/(kR)]^2 exp(-k^2 R_0^2).
    """
    def form_sphere(y: float) -> float:
        if y < 1e-3:
            y2 = y * y
            return 1.0 - y2 / 10.0 + y2 * y2 / 280.0 - y2**3 / 15120.0
        return 3.0 * (math.sin(y) - y * math.cos(y)) / (y * y * y)

    def one_minus_sinc(x: float) -> float:
        if x < 1e-3:
            x2 = x * x
            return x2 / 6.0 - x2 * x2 / 120.0 + x2**3 / 5040.0
        return 1.0 - math.sin(x) / x

    # Integrate in k using k_max = 10 / R0 (since exp(-100) ~ 3.7e-44)
    # Use log-spaced segments up to k_max to resolve oscillations of j_1(kR) and sinc(kd)
    k_max = 10.0 / R0
    k_scales = sorted([1.0 / s for s in (R, d, R0) if s > 0])
    k_min = 1e-7 * min(k_scales)

    def integrand_lnk(u: float) -> float:
        k = math.exp(u)
        kr = k * R
        kd = k * d
        f = form_sphere(kr)
        return k * 2.0 * one_minus_sinc(kd) * f * f * math.exp(-(k * R0) ** 2)

    u_lo = math.log(k_min)
    u_hi = math.log(k_max)
    # Place breaks at 1/R, 1/d, 1/R0, and linear-spacing near peaks up to min(k_max, 20/min(R,d))
    pts = set()
    for ks in k_scales:
        for fac in (0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0):
            kv = ks * fac
            if k_min < kv < k_max:
                pts.add(math.log(kv))
    # Tail near k_max
    for kv in np.geomspace(k_min, k_max, 20):
        pts.add(math.log(float(kv)))
    edges = sorted(pts)

    total = 0.0
    err_tot = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        if b - a < 1e-14:
            continue
        val, err = integrate.quad(integrand_lnk, a, b, epsabs=0.0, epsrel=epsrel, limit=limit)
        total += val
        err_tot += err
    # Add analytic small-k tail [0, k_min]: integrand(k) ~ (1/3) d^2 k^2
    tail = (1.0 / 3.0) * d * d * (k_min ** 3) / 3.0
    total += tail
    pref = G * M * M / math.pi
    return pref * total, pref * err_tot


def E_DP_concentric_sphere(
    rho_inner: float,
    R_inner: float,
    rho_outer: float,
    R_outer: float,
    R0: float,
    epsrel: float = 1e-11,
    limit: int = 300,
) -> Tuple[float, float]:
    """
    Exact Gaussian-smeared E_DP(R_0) [J] for a spherically symmetric mass
    redistribution of equal total mass M:
      State 1: uniform sphere of radius R_outer, density rho_outer (mass M).
      State 2: uniform sphere of radius R_inner, density rho_inner (mass M).
    Covers BOTH:
      - Cloud-chamber droplet condensation (R_inner = a, R_outer = R_vapor > a),
      - Bubble-chamber bubble expansion (swap inner/outer: State 1 is uniform
        liquid sphere of radius R_outer; State 2 is hollow spherical shell of
        inner radius a, outer radius R_out_2 = (R_outer^3 + a^3)^{1/3}!).
    Implemented directly via k-space integral:
        E_DP(R_0) = (G M^2 / pi) int_0^inf dk [F_1(k) - F_2(k)]^2 exp(-k^2 R_0^2),
    where F(k) = 3 j_1(kR)/(kR). Note monopole cancels identically, so
    F_1(k) - F_2(k) = -(k^2/10)(R_1^2 - R_2^2) + ... => E_DP ~ R_0^{-5} for R_0 >> R_outer!
    """
    M = (4.0 / 3.0) * math.pi * rho_inner * R_inner ** 3
    # Verify equal mass:
    assert abs(M - (4.0 / 3.0) * math.pi * rho_outer * R_outer ** 3) / M < 1e-12

    def form_sphere(y: float) -> float:
        if y < 1e-2:
            y2 = y * y
            return 1.0 - y2 / 10.0 + y2 * y2 / 280.0 - y2**3 / 15120.0 + y2**4 / 1330560.0
        return 3.0 * (math.sin(y) - y * math.cos(y)) / (y * y * y)

    def diff_form(k: float) -> float:
        y1 = k * R_inner
        y2 = k * R_outer
        if max(y1, y2) < 1e-2:
            y1_2, y2_2 = y1 * y1, y2 * y2
            return (
                -0.1 * (y1_2 - y2_2)
                + (y1_2**2 - y2_2**2) / 280.0
                - (y1_2**3 - y2_2**3) / 15120.0
            )
        return form_sphere(y1) - form_sphere(y2)

    k_max = 10.0 / R0
    k_scales = [1.0 / R_inner, 1.0 / R_outer, 1.0 / R0]
    k_min = 1e-5 * min(k_scales)

    def integrand_lnk(u: float) -> float:
        k = math.exp(u)
        df = diff_form(k)
        return k * df * df * math.exp(-(k * R0) ** 2)

    pts = set(math.log(float(kv)) for kv in np.geomspace(k_min, k_max, 40))
    for ks in k_scales:
        for fac in (0.3, 1.0, 3.0, 10.0, 30.0):
            kv = ks * fac
            if k_min < kv < k_max:
                pts.add(math.log(kv))
    edges = sorted(pts)

    total = 0.0
    err_tot = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        if b - a < 1e-14:
            continue
        val, err = integrate.quad(integrand_lnk, a, b, epsabs=0.0, epsrel=epsrel, limit=limit)
        total += val
        err_tot += err
    # Small-k tail: df ~ -0.1 (R_in^2 - R_out^2) k^2 -> int_0^kmin k^4 dk
    tail = (0.01 * (R_inner**2 - R_outer**2)**2) * (k_min**5) / 5.0
    total += tail
    pref = G * M * M / math.pi
    return pref * total, pref * err_tot


def E_DP_bubble_expansion(
    rho_liq: float,
    a_bubble: float,
    R_liq_outer: float,
    R0: float,
    epsrel: float = 1e-11,
    limit: int = 300,
) -> Tuple[float, float]:
    """
    EXACT Gaussian-smeared E_DP(R_0) [J] for forming a spherical vapor bubble of
    radius a_bubble inside an incompressible liquid of density rho_liq:
      State 1: uniform liquid sphere of radius R_liq_outer (mass M).
      State 2: hollow liquid shell from a_bubble to R2 = (R_liq_outer^3 + a_bubble^3)^{1/3}
               (exact same mass M!).
    Notice: as R_liq_outer -> inf, the excess mass at R2 goes to infinity while
    the cavity [-rho_liq on r < a_bubble] stays fixed! Let's compute the exact
    cavity-plus-outer-shell difference for finite R_liq_outer AND the exact
    incompressible-infinity limit (where R_liq_outer -> inf, leaving purely the
    cavity self-energy (G m_cav^2 / pi) int_0^inf dk [3 j_1(ka)/(ka)]^2 exp(-k^2 R_0^2)!).
    Wait: check carefully! For finite R_liq_outer, Delta rho(r) has cavity
    -rho_liq on [0, a] and thin outer shell +rho_liq on [R1, R2] of exact mass m_cav.
    As R_liq_outer -> inf, the outer shell term vanishes as 1/R1, leaving
    E_DP -> (G m_cav^2 / pi) int_0^inf dk [3 j_1(ka)/(ka)]^2 exp(-k^2 R_0^2)
          = (3/5) G m_cav^2 / a  (for R_0 << a)
          = G m_cav^2 / (sqrt(pi) R_0) (for R_0 >> a, up to R_0 << R_liq_outer)!
    WHOA! Because a bubble pushes liquid outward to the chamber wall R_chamber,
    for a << R_0 << R_chamber the monopole cavity term decays only as R_0^{-1},
    and ONLY for R_0 >> R_chamber does it cross over to R_0^{-5}!!
    """
    R1 = R_liq_outer
    R2 = (R1**3 + a_bubble**3) ** (1.0 / 3.0)
    m_cav = (4.0 / 3.0) * math.pi * rho_liq * a_bubble**3

    def form_sphere(y: float) -> float:
        if y < 1e-2:
            y2 = y * y
            return 1.0 - y2 / 10.0 + y2 * y2 / 280.0 - y2**3 / 15120.0
        return 3.0 * (math.sin(y) - y * math.cos(y)) / (y * y * y)

    # Delta tilde rho(k) = m_cav * [F(k, a) - ( (R2^3 F(k,R2) - R1^3 F(k,R1)) / a^3 )]
    # Wait: simplify the outer shell form factor!
    # V_shell = (4pi/3)(R2^3 - R1^3) = (4pi/3) a^3.
    # For thin shell (a << R1), R2 - R1 ~ a^3/(3 R1^2), shell form factor -> sin(k R1)/(k R1) = j_0(k R1)!
    # Use exact expression rewritten without cancellation:
    def f_shell_exact(k: float) -> float:
        def h(y: float) -> float:
            # 3 (sin y - y cos y) = y^3 F(y)
            if y < 1e-2:
                y2 = y * y
                return y**3 * (1.0 - y2 / 10.0 + y2 * y2 / 280.0)
            return 3.0 * (math.sin(y) - y * math.cos(y))
        if k * R2 < 1e-2:
            # Exact power series: (R2^3 F(kR2) - R1^3 F(kR1)) / a^3
            # = 1 - (k^2/10)(R2^5 - R1^5)/a^3 + (k^4/280)(R2^7 - R1^7)/a^3
            # Use expm1-like factoring: R2^5 - R1^5 = R1^5 ((1 + a^3/R1^3)^{5/3} - 1)
            eps = (a_bubble / R1) ** 3
            s5 = R1**2 * ((1.0 + eps)**(5.0/3.0) - 1.0) / eps
            s7 = R1**4 * ((1.0 + eps)**(7.0/3.0) - 1.0) / eps
            return 1.0 - 0.1 * k**2 * s5 + (k**4 / 280.0) * s7
        # For large R1/a, (R2-R1) is tiny; write R2 = R1 + dr
        dr = R2 - R1
        if dr * k < 1e-4:
            # Exact derivative: d/dR [3 (sin(kR) - kR cos(kR))/k^3] = 3 R^2 sin(kR)/(kR)
            # Midpoint rule at Rm = 0.5*(R1+R2)
            Rm = 0.5 * (R1 + R2)
            return math.sin(k * Rm) / (k * Rm)
        return (h(k * R2) - h(k * R1)) / (k * a_bubble)**3

    def diff_form(k: float) -> float:
        if k * R2 < 1e-2:
            eps = (a_bubble / R1) ** 3
            s5 = R1**2 * ((1.0 + eps)**(5.0/3.0) - 1.0) / eps
            s7 = R1**4 * ((1.0 + eps)**(7.0/3.0) - 1.0) / eps
            return -0.1 * k**2 * (a_bubble**2 - s5) + (k**4 / 280.0) * (a_bubble**4 - s7)
        return form_sphere(k * a_bubble) - f_shell_exact(k)

    def _integrate_k_smooth(fn_k: Callable[[float], float], k_scales_loc: List[float], k_max_loc: float, tail_coeff_p: Tuple[float, int]) -> Tuple[float, float]:
        k_min_loc = 1e-6 * min(k_scales_loc)
        pts_l = set(math.log(float(kv)) for kv in np.geomspace(k_min_loc, k_max_loc, 30))
        for ks in k_scales_loc:
            for fac in (0.3, 1.0, 3.0, 10.0, 30.0):
                kv = ks * fac
                if k_min_loc < kv < k_max_loc:
                    pts_l.add(math.log(kv))
        edges_l = sorted(pts_l)
        tot_l, err_l = 0.0, 0.0
        for lo, hi in zip(edges_l[:-1], edges_l[1:]):
            if hi - lo < 1e-14:
                continue
            v, e = integrate.quad(lambda u: math.exp(u) * fn_k(math.exp(u)), lo, hi, epsabs=0.0, epsrel=epsrel, limit=limit)
            tot_l += v
            err_l += e
        c_tail, p_tail = tail_coeff_p
        tot_l += c_tail * (k_min_loc ** (p_tail + 1)) / (p_tail + 1)
        return tot_l, err_l

    pref = G * m_cav * m_cav / math.pi
    if R0 < 0.08 * (R1 - a_bubble):
        # Cavity and outer shell are separated by > 12.5 R_0, so cross-term is exact
        # to < exp(-12.5^2/2) ~ 1e-34, and the thin outer shell (dr ~ a^3/(3 R1^2) << R1)
        # has the exact closed-form Gaussian-smeared self-energy:
        #   E_shell = (G m^2 / (2 R1)) * [erf(R1/R0) + (R0/(sqrt(pi) R1)) (exp(-(R1/R0)^2) - 1)].
        v_cav, e_cav = _integrate_k_smooth(
            lambda k: form_sphere(k * a_bubble) ** 2 * math.exp(-(k * R0) ** 2),
            [1.0 / a_bubble, 1.0 / R0], 10.0 / R0, (1.0, 0),
        )
        Rm = 0.5 * (R1 + R2)
        x_sh = Rm / R0
        e_shell_exact = (0.5 * G * m_cav * m_cav / Rm) * (
            math.erf(x_sh) + math.expm1(-x_sh * x_sh) / (math.sqrt(math.pi) * x_sh)
        )
        u_cross = 1.5 * (R2 * R2 - R1 * R1) / (R2**3 - R1**3)
        return pref * v_cav + e_shell_exact - G * m_cav * m_cav * u_cross, pref * e_cav

    # Otherwise R0 >= 0.08*(R1-a), so k_max*R1 <= 125 (smooth, few oscillations)
    k_max = 10.0 / R0
    k_scales = sorted([1.0 / R2, 1.0 / a_bubble, 1.0 / R0])
    eps = (a_bubble / R1) ** 3
    s5 = R1**2 * ((1.0 + eps)**(5.0/3.0) - 1.0) / eps
    tot, err = _integrate_k_smooth(
        lambda k: diff_form(k) ** 2 * math.exp(-(k * R0) ** 2),
        k_scales, k_max, (0.01 * (a_bubble**2 - s5)**2, 4),
    )
    return pref * tot, pref * err


def E_DP_point_pair(m: float, d: float, R0: float) -> float:
    """Exact E_DP(R_0) for a single point mass m displaced by d."""
    if d < 1e-4 * R0:
        x = d / (2.0 * R0)
        return G * m * m / (math.sqrt(math.pi) * R0) * (x**2 / 3.0 - x**4 / 10.0 + x**6 / 42.0)
    return G * m * m * (1.0 / (math.sqrt(math.pi) * R0) - math.erf(d / (2.0 * R0)) / d)


def find_R0_max(
    E_fn: Callable[[float], float],
    tau_max: float,
    R0_min: float = R0_XENON_95,
    R0_hi_init: float = 1e6,
) -> Optional[float]:
    """
    Find the unique R0_max >= R0_min such that tau(R0_max) = hbar / E_fn(R0_max) = tau_max.
    Returns None if tau(R0_min) > tau_max (empty radiation-allowed interval).
    Exploits strict monotonicity of E_fn(R0) in log-log space.
    """
    E_target = HBAR / tau_max
    E_lo = E_fn(R0_min)
    if E_lo < E_target:
        return None
    R_hi = R0_hi_init
    while E_fn(R_hi) > E_target and R_hi < 1e20:
        R_hi *= 10.0
    log_lo = math.log(R0_min)
    log_hi = math.log(R_hi)
    def g(logR: float) -> float:
        return math.log(max(E_fn(math.exp(logR)), 1e-300)) - math.log(E_target)
    sol = optimize.brentq(g, log_lo, log_hi, xtol=1e-12, rtol=1e-12, maxiter=200)
    return math.exp(sol)


# ---------------------------------------------------------------------------
# Exact graphene finite-lattice sum (for small-N lattice-vs-continuum check)
# ---------------------------------------------------------------------------
def graphene_lattice_E_DP(N1: int, N2: int, d_vec: Tuple[float, float], R_eff: float, a: float = 2.46e-10) -> float:
    """
    Exact symmetry-reduced graphene honeycomb lattice sum in Diósi normalization:
      E_DP = G m_C^2 sum_{n1, n2, gamma} omega_gamma (N1-|n1|)(N2-|n2|) f(r, R_eff, d),
    matching 2406.18494 Eq. (D1)-(D9) divided by 8*pi!
    """
    a1x, a1y = a, 0.0
    a2x, a2y = 0.5 * a, 0.5 * math.sqrt(3.0) * a
    # Basis: b1 = (0,0), b2 = (a/2, sqrt(3)a/6)
    basis_diffs = [
        (2, 0.0, 0.0),
        (1, 0.5 * a, math.sqrt(3.0) * a / 6.0),
        (1, -0.5 * a, -math.sqrt(3.0) * a / 6.0),
    ]
    n1 = np.arange(-(N1 - 1), N1, dtype=np.float64)
    n2 = np.arange(-(N2 - 1), N2, dtype=np.float64)
    w1 = N1 - np.abs(n1)
    w2 = N2 - np.abs(n2)
    N1g, N2g = np.meshgrid(n1, n2, indexing="ij")
    W = np.outer(w1, w2)
    rx0 = N1g * a1x + N2g * a2x
    ry0 = N1g * a1y + N2g * a2y
    dx, dy = d_vec
    total = 0.0
    inv_2R = 0.5 / R_eff
    c0 = 1.0 / (math.sqrt(math.pi) * R_eff)
    for wg, cx, cy in basis_diffs:
        rx = rx0 + cx
        ry = ry0 + cy
        r1 = np.hypot(rx, ry)
        r2 = np.hypot(rx - dx, ry - dy)
        t1 = np.where(r1 < 1e-18, c0, special.erf(r1 * inv_2R) / np.where(r1 < 1e-18, 1.0, r1))
        t2 = np.where(r2 < 1e-18, c0, special.erf(r2 * inv_2R) / np.where(r2 < 1e-18, 1.0, r2))
        total += wg * np.sum(W * (t1 - t2))
    return G * M_C12 * M_C12 * float(total)


def graphene_bragg_bulk_E_DP(Lx: float, Ly: float, dx: float, dy: float, R_eff: float, a: float = 2.46e-10) -> float:
    """
    Exact Poisson-summation reciprocal-lattice (Bragg) contribution to E_DP
    for a rigid in-plane shift (dx, dy) of a 2D graphene sheet of area A = Lx*Ly.
    Note: for a 2D sheet at z=0, integrating over k_z gives:
      int_{-inf}^{inf} dk_z exp(-k_z^2 R_eff^2) / (G^2 + k_z^2)
      = (pi / |G|) exp(G^2 R_eff^2) erfc(|G| R_eff).
    Times exp(-G^2 R_eff^2) gives (pi / |G|) erfc(|G| R_eff)!
    Check prefactor for 2D honeycomb lattice (2 atoms per cell of area A_c):
      n_2d = 2 / A_c, sigma_2d = n_2d * m_C.
      Structure factor per atom: |S_basis(G)|^2 = |1 + exp(-i G . b2)|^2 / 4 = cos^2(G . b2 / 2).
      E_DP_Bragg = (G / (4 pi^2)) * (2 pi)^2 A * sigma_2d^2 * sum_{G != 0} |S_basis(G)|^2
                   * 4 sin^2(G . d / 2) * (pi / |G|) erfc(|G| R_eff)
                 = 4 pi G A sigma_2d^2 sum_{G != 0} |S_basis(G)|^2 sin^2(G . d / 2) erfc(|G| R_eff) / |G|.
    WAIT: verify asymptotic as R_eff -> 0! Notice erfc(x) ~ exp(-x^2) / (sqrt(pi) x) for large x!
    """
    A_c = a * a * math.sqrt(3.0) / 2.0
    sigma_2d = 2.0 * M_C12 / A_c
    A = Lx * Ly
    # Reciprocal lattice vectors: b1* = (2pi/a)(1, -1/sqrt(3)), b2* = (2pi/a)(0, 2/sqrt(3))
    g1x, g1y = 2.0 * math.pi / a, -2.0 * math.pi / (a * math.sqrt(3.0))
    g2x, g2y = 0.0, 4.0 * math.pi / (a * math.sqrt(3.0))
    b2x, b2y = 0.5 * a, math.sqrt(3.0) * a / 6.0
    acc = 0.0
    for m1 in range(-8, 9):
        for m2 in range(-8, 9):
            if m1 == 0 and m2 == 0:
                continue
            gx = m1 * g1x + m2 * g2x
            gy = m1 * g1y + m2 * g2y
            gmag = math.hypot(gx, gy)
            x = gmag * R_eff
            if x > 25.0:
                continue
            s2 = math.cos(0.5 * (gx * b2x + gy * b2y)) ** 2
            disp = math.sin(0.5 * (gx * dx + gy * dy)) ** 2
            acc += s2 * disp * math.erfc(x) / gmag
    return 4.0 * math.pi * G * A * sigma_2d * sigma_2d * acc


def bragg_3d_ratio_to_slab(
    lattice: str,
    a_lat: float,
    d_shift: float,
    R_eff: float,
    direction: str = "half",
) -> Tuple[float, float, float]:
    """
    Exact ratio E_DP^Bragg(R_eff) / E_DP^slab_cont of the 3D reciprocal-lattice
    Bragg contribution to the continuum displaced-slab energy (2 pi G V rho^2 d^2),
    for a rigid displacement of magnitude d_shift.
    Also returns smallest |G| and exp(-G_min^2 R_eff^2).
    Lattices: 'sc' (simple cubic), 'fcc' (Cu, Al, Au), 'diamond' (Si), 'graphite' (c0=3.35 A).
    """
    if lattice == "sc":
        bvecs = [(2*math.pi/a_lat, 0, 0), (0, 2*math.pi/a_lat, 0), (0, 0, 2*math.pi/a_lat)]
        basis = [(0, 0, 0)]
    elif lattice == "fcc":
        f = 2*math.pi/a_lat
        bvecs = [(-f, f, f), (f, -f, f), (f, f, -f)]
        basis = [(0, 0, 0)]
    elif lattice == "diamond":
        f = 2*math.pi/a_lat
        bvecs = [(-f, f, f), (f, -f, f), (f, f, -f)]
        basis = [(0, 0, 0), (0.25*a_lat, 0.25*a_lat, 0.25*a_lat)]
    elif lattice == "graphite":
        c0 = 3.35e-10
        bvecs = [
            (2*math.pi/a_lat, -2*math.pi/(a_lat*math.sqrt(3.0)), 0),
            (0, 4*math.pi/(a_lat*math.sqrt(3.0)), 0),
            (0, 0, 2*math.pi/(2*c0)), # AB Bernal stacking, unit cell height 2 c0
        ]
        # AB stacking: 4 atoms per unit cell
        basis = [
            (0.0, 0.0, 0.0),
            (0.5*a_lat, math.sqrt(3.0)*a_lat/6.0, 0.0),
            (0.5*a_lat, math.sqrt(3.0)*a_lat/6.0, c0),
            (a_lat, math.sqrt(3.0)*a_lat/3.0, c0),
        ]
    else:
        raise ValueError(lattice)

    # E_DP_Bragg = 2 pi G V rho^2 sum_{G!=0} |S(G)|^2 * (4 sin^2(G.d/2) / G^2) * exp(-G^2 R_eff^2)
    # Divide by E_DP_slab = 2 pi G V rho^2 d^2 (for displaced slab perpendicular to face, d << L)
    nb = len(basis)
    G_min = float("inf")
    ratio = 0.0
    mmax = 5
    for m1 in range(-mmax, mmax + 1):
        for m2 in range(-mmax, mmax + 1):
            for m3 in range(-mmax, mmax + 1):
                if m1 == 0 and m2 == 0 and m3 == 0:
                    continue
                gx = m1*bvecs[0][0] + m2*bvecs[1][0] + m3*bvecs[2][0]
                gy = m1*bvecs[0][1] + m2*bvecs[1][1] + m3*bvecs[2][1]
                gz = m1*bvecs[0][2] + m2*bvecs[1][2] + m3*bvecs[2][2]
                g2 = gx*gx + gy*gy + gz*gz
                gmag = math.sqrt(g2)
                if gmag < G_min:
                    G_min = gmag
                # Basis structure factor |sum exp(-i G.b)|^2 / nb^2
                cr = sum(math.cos(gx*bx + gy*by + gz*bz) for bx, by, bz in basis)
                ci = sum(math.sin(gx*bx + gy*by + gz*bz) for bx, by, bz in basis)
                s2 = (cr*cr + ci*ci) / (nb * nb)
                if s2 < 1e-12:
                    continue
                if direction == "avg":
                    # Angular average of 4 sin^2(G.d/2) = 2 - 2 sinc(G d)
                    gd = gmag * d_shift
                    disp = (gd*gd/3.0 - gd**4/60.0) if gd < 1e-3 else (2.0 - 2.0*math.sin(gd)/gd)
                elif direction == "z":
                    disp = 4.0 * math.sin(0.5 * gz * d_shift) ** 2
                else:
                    # Max-coupling direction along (1,1,1)/sqrt(3)
                    gd = (gx + gy + gz) * d_shift / math.sqrt(3.0)
                    disp = 4.0 * math.sin(0.5 * gd) ** 2
                arg = g2 * R_eff * R_eff
                if arg > 700.0:
                    continue
                ratio += s2 * (disp / (g2 * d_shift * d_shift)) * math.exp(-arg)
    return ratio, G_min, math.exp(-(G_min * R_eff) ** 2)


def py_liquid_granularity_ratio(
    a_hs: float,
    eta: float,
    d_shift: float,
    R_eff: float,
    v_atom: float,
) -> float:
    """
    Exact ratio E_DP^liquid_fluct(R_eff) / E_DP^slab_cont for an amorphous solid
    or liquid modeled by the analytic Percus-Yevick hard-sphere structure factor
    S(k) (packing fraction eta, hard-sphere diameter a_hs).
    From Fourier representation:
      E_DP^fluct = (G V rho^2 v_atom / pi) int_0^inf dk S(k) [2 - 2 sinc(kd)] exp(-k^2 R_eff^2).
    Check: for S(k) = 1 (uncorrelated atoms) and d << R_eff, gives
      (G V rho^2 v_atom / (12 sqrt(pi) R_eff^3)) d^2,
    so ratio to 2 pi G V rho^2 d^2 is v_atom / (24 pi^{3/2} R_eff^3)!
    """
    l1 = (1.0 + 2.0 * eta) ** 2 / (1.0 - eta) ** 4
    l2 = -6.0 * eta * (1.0 + 0.5 * eta) ** 2 / (1.0 - eta) ** 4

    def S_py(k: float) -> float:
        q = k * a_hs
        if q < 1e-2:
            # S(0) = 1 / l1
            return 1.0 / l1
        sq, cq = math.sin(q), math.cos(q)
        # c(q) = -4 pi a^3 / q^3 * ...; standard n c(q):
        term1 = l1 * (sq - q * cq) / (q**3)
        term2 = l2 * (2*q*sq - (q*q - 2)*cq - 2) / (q**4)
        term3 = 0.5 * eta * l1 * (
            (4*q**3 - 24*q)*sq - (q**4 - 12*q*q + 24)*cq + 24
        ) / (q**6)
        n_c = -24.0 * eta * (term1 + term2 + term3)
        return 1.0 / (1.0 - n_c)

    k_max = 10.0 / R_eff
    def integrand(k: float) -> float:
        kd = k * d_shift
        disp = (kd*kd/3.0 - kd**4/60.0) if kd < 1e-3 else (2.0 - 2.0*math.sin(kd)/kd)
        return S_py(k) * disp * math.exp(-(k * R_eff) ** 2)

    val, _ = integrate.quad(integrand, 0.0, k_max, epsabs=0.0, epsrel=1e-10, limit=300)
    return (v_atom / (2.0 * math.pi * math.pi * d_shift * d_shift)) * val


# ---------------------------------------------------------------------------
# Universal W1 and M_diff upper bounds (Diósi normalization)
# ---------------------------------------------------------------------------
def E_DP_bound_Mdiff(M_diff: float, R0: float) -> float:
    return G * M_diff * M_diff / (math.sqrt(math.pi) * R0)


def E_DP_bound_W1(W1: float, R0: float) -> float:
    return G * W1 * W1 / (12.0 * math.sqrt(math.pi) * R0**3)


def E_DP_universal_bound(M_diff: float, W1: float, R0: float) -> float:
    return min(E_DP_bound_Mdiff(M_diff, R0), E_DP_bound_W1(W1, R0))


# ---------------------------------------------------------------------------
# Main computation & validation
# ---------------------------------------------------------------------------
def run_self_tests() -> Dict[str, float]:
    """Verify every integral against closed-form analytical limits and 3D quadrature."""
    res = {}

    # 1. Point-mass limit of E_DP_block (Lx=Ly=Lz -> 0)
    M, d = 1e-15, 1e-7
    R0 = 2e-7
    e_blk, _ = E_DP_block(M, 1e-12, 1e-12, 1e-12, (0, 0, d), R0)
    e_pt = E_DP_point_pair(M, d, R0)
    res["rel_err_block_vs_point"] = abs(e_blk - e_pt) / e_pt

    # 2. Dipole large-R0 asymptote of E_DP_block
    Lx, Ly, Lz = 3e-3, 2e-3, 0.15e-3
    d_z = 12.6e-9
    R0_big = 10.0
    e_blk_big, _ = E_DP_block(2e-6, Lx, Ly, Lz, (0, 0, d_z), R0_big)
    e_dip = G * (2e-6)**2 * d_z**2 / (12.0 * math.sqrt(math.pi) * R0_big**3)
    res["rel_err_block_vs_dipole"] = abs(e_blk_big - e_dip) / e_dip

    # 3. Infinite-slab limit of E_DP_block (Lx, Ly >> Lz >> R0, d_z)
    h = 1e-3
    rho = 2500.0
    L_big = 10.0
    M_s = rho * L_big * L_big * h
    d_s = 1e-8
    e_slab_num, _ = E_DP_block(M_s, L_big, L_big, h, (0, 0, d_s), 1e-9)
    e_slab_ana = 2.0 * math.pi * G * (L_big * L_big * h) * rho**2 * d_s**2
    res["rel_err_block_vs_infslab"] = abs(e_slab_num - e_slab_ana) / e_slab_ana

    # 4. Sphere displacement vs Salart Eq. 1 (2 pi G M^2 d^2 / (3 V)) for d, R0 << R
    R_sph = 1e-3
    rho_sph = 2200.0
    M_sph = rho_sph * (4.0/3.0) * math.pi * R_sph**3
    d_sph = 1e-9
    e_sph_num, _ = E_DP_sphere_displaced(M_sph, R_sph, d_sph, 1e-7)
    e_sph_ana = (2.0 * math.pi / 3.0) * G * M_sph**2 * d_sph**2 / ((4.0/3.0) * math.pi * R_sph**3)
    res["rel_err_sphere_vs_salart"] = abs(e_sph_num - e_sph_ana) / e_sph_ana

    # 5. Sphere displacement vs dipole asymptote for R0 >> R
    e_sph_big, _ = E_DP_sphere_displaced(M_sph, R_sph, d_sph, 1.0)
    e_sph_dip = G * M_sph**2 * d_sph**2 / (12.0 * math.sqrt(math.pi) * 1.0**3)
    res["rel_err_sphere_vs_dipole"] = abs(e_sph_big - e_sph_dip) / e_sph_dip

    # 6. Capacitor exact vs Quandt-Wiese Eq. (31) (infinite-slab limit)
    L_cap = 0.07
    d_diel, rho_diel = 1e-3, 4000.0
    d_pl, rho_pl = 3e-5, 8960.0
    dd = 0.3e-13
    e_cap_inf, _ = E_DP_capacitor_exact(100.0, 100.0, d_diel, rho_diel, d_pl, rho_pl, dd, 1e-7)
    e_qw31 = 2.0 * math.pi * G * (100.0 * 100.0) * (d_diel * rho_diel**2 / 12.0 + 0.5 * d_pl * rho_pl**2) * dd**2
    res["rel_err_cap_vs_QW31"] = abs(e_cap_inf - e_qw31) / e_qw31

    # 7. Capacitor exact vs quadrupole asymptote (R0 >> L_cap)
    # Check Delta Q_{zz} = int z^2 Delta rho(z) A dz:
    #   uniform slab on [-z1, z1]: int z^2 dz = (2/3) z1^3 = d^3/12 -> * rho_diel
    #   sheets at +- z1: 2 * z1^2 * 0.5*(rho_p - rho_d) = (d^2/4)(rho_p - rho_d)
    #   sheets at +- z2: 2 * z2^2 * (-0.5*rho_p) = -z2^2 rho_p
    #   Note: Delta Q_xx = Delta Q_yy = 0 (no lateral shift!).
    #   Check: dQ_zz / (A dd) = rho_d*(d^2/12) + (rho_p - rho_d)*(d^2/4) - rho_p*z2^2
    #   Wait: check the sign/value of uniform slab! w0 = rho_diel on [-d/2, d/2] has
    #   density (w0/d_diel) = rho_diel/d_diel, so int z^2 (rho_diel/d_diel) dz = rho_diel * d^2 / 12.
    #   Wait: check d/dd [int_{-d/2}^{d/2} z^2 (M_d/d) dz] = d/dd [M_d d^2 / 12] = M_d d / 6 = A rho_d d^2 / 6!
    #   And for plates shifting inward by dd/2: delta(Q_zz_plates) = -2 * M_p * z_p * (dd/2) = -A d_p rho_p (d/2 + d_p/2) dd!
    #   Check our sheet formula: (rho_p - rho_d)*d^2/4 - rho_p*(d/2+d_p)^2 + rho_d*d^2/12
    #     = rho_d*(1/12 - 1/4)*d^2 - rho_p*(d*d_p + d_p^2) = -rho_d*d^2/6 - rho_p*d_p*(d + d_p)!
    #   EXACT MATCH with state2 - state1 (since our Delta rho = state2 - state1, wait: state2 is compressed so Q_zz(2) < Q_zz(1))!
    #   And for Delta Q = diag(0, 0, q): (Tr Q)^2 + 2 Tr(Q^2) = q^2 + 2 q^2 = 3 q^2!
    #   Quadrupole formula: E_DP = G / (160 sqrt(pi) R0^5) * 3 q^2 = 3 G q^2 / (160 sqrt(pi) R0^5)!
    A_cap = L_cap * L_cap
    q_zz = A_cap * dd * (-rho_diel * d_diel**2 / 6.0 - rho_pl * d_pl * (d_diel + d_pl))
    R0_q = 10.0
    e_cap_big, _ = E_DP_capacitor_exact(L_cap, L_cap, d_diel, rho_diel, d_pl, rho_pl, dd, R0_q)
    e_cap_quad = 3.0 * G * q_zz**2 / (160.0 * math.sqrt(math.pi) * R0_q**5)
    res["rel_err_cap_vs_quadrupole"] = abs(e_cap_big - e_cap_quad) / e_cap_quad

    # 8. Piezo+mirror disk vs Quandt-Wiese Eq. (37)
    R_pm = 1.5e-3
    # First check infinite-area limit (R = 100 m) where piezo-mirror cross term vanishes!
    e_pm_inf, _ = E_DP_piezo_mirror_disk_exact(100.0, 0.2e-3, 7600.0, 0.1e-3, 2650.0, 54e-10, 1e-7)
    e_pm_qw37_inf = 2.0 * math.pi * G * ((1.0/3.0) * 7600.0**2 * 0.2e-3 + 2650.0**2 * 0.1e-3) * math.pi * 100.0**2 * (54e-10)**2
    res["rel_err_pm_inf_vs_QW37"] = abs(e_pm_inf - e_pm_qw37_inf) / e_pm_qw37_inf
    # Finite R = 1.5 mm: exact disk (with cross term) vs QW Eq. (37)
    e_pm_num, _ = E_DP_piezo_mirror_disk_exact(R_pm, 0.2e-3, 7600.0, 0.1e-3, 2650.0, 54e-10, 1e-7)
    e_pm_qw37 = 2.0 * math.pi * G * (
        (1.0/3.0) * 7600.0**2 * 0.2e-3 * (1.0 + math.pi * 0.2e-3 / (math.sqrt(24.0) * R_pm))
        + 2650.0**2 * 0.1e-3 * (1.0 + math.pi * 0.1e-3 / (math.sqrt(24.0) * R_pm))
    ) * math.pi * R_pm**2 * (54e-10)**2
    res["ratio_pm_finite_vs_QW37"] = e_pm_num / e_pm_qw37
    # Also check dipole asymptote at R0 = 10 m:
    M_p = 7600.0 * math.pi * R_pm**2 * 0.2e-3
    M_m = 2650.0 * math.pi * R_pm**2 * 0.1e-3
    Dz = (0.5 * M_p + M_m) * 54e-10
    e_pm_big, _ = E_DP_piezo_mirror_disk_exact(R_pm, 0.2e-3, 7600.0, 0.1e-3, 2650.0, 54e-10, 10.0)
    e_pm_dip = G * Dz**2 / (12.0 * math.sqrt(math.pi) * 10.0**3)
    res["rel_err_pm_vs_dipole"] = abs(e_pm_big - e_pm_dip) / e_pm_dip

    # 9. Concentric sphere condensation vs quadrupole asymptote (3 G q^2 / (32 sqrt(pi) R0^5))
    # Delta Q_xx = Delta Q_yy = Delta Q_zz = (M/5)(R_in^2 - R_out^2)
    a_d, R_v = 10e-6, 400e-6
    rho_l = 1000.0
    rho_v = rho_l * (a_d / R_v) ** 3
    M_d = (4.0/3.0) * math.pi * rho_l * a_d**3
    q_s = (M_d / 5.0) * (a_d**2 - R_v**2)
    R0_sq = 0.1
    e_con_big, _ = E_DP_concentric_sphere(rho_l, a_d, rho_v, R_v, R0_sq)
    e_con_quad = 3.0 * G * q_s**2 / (32.0 * math.sqrt(math.pi) * R0_sq**5)
    res["rel_err_condensation_vs_quadrupole"] = abs(e_con_big - e_con_quad) / e_con_quad

    # 10. Bubble expansion vs cavity-only limit (R_liq >> R0 >> a_bubble)
    # Note: for a single cavity of mass m_cav balanced at R_liq >> R0 >> a,
    # E_DP = (G/2) U_cav = G m_cav^2 / (2 sqrt(pi) R0) - G m_cav^2 / (2 R_liq)!
    e_bub, _ = E_DP_bubble_expansion(71.0, 1e-4, 0.5, 1e-3)
    m_cav = (4.0/3.0) * math.pi * 71.0 * (1e-4)**3
    e_cav_pt = 0.5 * G * m_cav**2 / (math.sqrt(math.pi) * 1e-3) - 0.5 * G * m_cav**2 / 0.5
    res["rel_err_bubble_vs_cavity_monopole"] = abs(e_bub - e_cav_pt) / e_cav_pt
    # Check small-R0 bubble limit: (3/5) G m_cav^2 / a - G m_cav^2 / (2 R_liq)
    e_bub_0, _ = E_DP_bubble_expansion(71.0, 1e-4, 0.5, 1e-7)
    e_bub_ana = 0.6 * G * m_cav**2 / 1e-4 - 0.5 * G * m_cav**2 / 0.5
    res["rel_err_bubble_vs_smallR0_exact"] = abs(e_bub_0 - e_bub_ana) / e_bub_ana

    # 11. Independent 3D Gauss-Legendre k-space check for a 2D sheet (Lx=Ly=1e-6, Lz=0, d=4e-6, R0=1e-6)
    M_t, L_t, d_t, R0_t = 1e-16, 1e-6, 4e-6, 1e-6
    e_sheet_1d, _ = E_DP_block(M_t, L_t, L_t, 0.0, (d_t, 0.0, 0.0), R0_t)
    # 3D spherical k-quadrature (k, cos theta, phi):
    nk, nt, np_ = 40, 24, 24
    xk, wk = np.polynomial.legendre.leggauss(nk)
    xt, wt = np.polynomial.legendre.leggauss(nt)
    xp, wp = np.polynomial.legendre.leggauss(np_)
    k_hi = 8.0 / R0_t
    ks = 0.5 * k_hi * (xk + 1.0)
    wks = 0.5 * k_hi * wk
    phis = 0.25 * math.pi * (xp + 1.0) # [0, pi/2] x 4 by symmetry = [0, 2 pi]
    wphis = 0.25 * math.pi * wp
    s_3d = 0.0
    for k, wki in zip(ks, wks):
        ek = math.exp(-(k * R0_t)**2)
        for ct, wti in zip(xt, wt):
            st = math.sqrt(max(1.0 - ct*ct, 0.0))
            for phi, wpi in zip(phis, wphis):
                kx = k * st * math.cos(phi)
                ky = k * st * math.sin(phi)
                sx = 1.0 if abs(kx*L_t) < 1e-9 else math.sin(0.5*kx*L_t)/(0.5*kx*L_t)
                sy = 1.0 if abs(ky*L_t) < 1e-9 else math.sin(0.5*ky*L_t)/(0.5*ky*L_t)
                sd = math.sin(0.5*kx*d_t)
                s_3d += wki * wti * wpi * ek * 4.0 * sd*sd * sx*sx * sy*sy
    # Full phi range is 4x [0, pi/2], d^3k / k^2 = dk d(ct) dphi
    e_sheet_3d = (G * M_t * M_t / (4.0 * math.pi * math.pi)) * 4.0 * s_3d
    res["rel_err_sheet_1d_vs_3d_kquad"] = abs(e_sheet_1d - e_sheet_3d) / e_sheet_1d

    # 12. Check graphene monolayer exact continuum vs exact finite-lattice sum (N1=N2=200, R_eff = 4.5 A)
    a_g = 2.46e-10
    N1g = 200
    A_g = N1g * N1g * (a_g * a_g * math.sqrt(3.0) / 2.0)
    L_eff_g = math.sqrt(A_g)
    M_g = 2 * N1g * N1g * M_C12
    e_lat = graphene_lattice_E_DP(N1g, N1g, (4.0 * L_eff_g, 0.0), 4.5e-10)
    e_cont, _ = E_DP_block(M_g, L_eff_g, L_eff_g, 0.0, (4.0 * L_eff_g, 0.0, 0.0), 4.5e-10)
    res["rel_diff_graphene_lat200_vs_sqcont_4p5A"] = (e_lat - e_cont) / e_cont

    # 13. Check graphene exact lattice vs continuum + Bragg at R_eff = 0.5 A (where Bragg is huge!)
    e_lat_05 = graphene_lattice_E_DP(N1g, N1g, (4.0 * L_eff_g, 0.0), 0.5e-10)
    e_cont_05, _ = E_DP_block(M_g, L_eff_g, L_eff_g, 0.0, (4.0 * L_eff_g, 0.0, 0.0), 0.5e-10)
    e_bragg_05 = graphene_bragg_bulk_E_DP(L_eff_g, L_eff_g, 4.0 * L_eff_g, 0.0, 0.5e-10)
    res["rel_diff_graphene_lat200_vs_cont_plus_bragg_0p5A"] = (e_lat_05 - (e_cont_05 + e_bragg_05)) / e_lat_05

    return res


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    results: Dict[str, object] = {
        "normalization": "Diosi: E_DP = (G/2) int int [rho1(r)-rho2(r)][rho1(r')-rho2(r')]/|r-r'| d^3r d^3r', tau = hbar / E_DP",
        "constants": {
            "G": G, "hbar": HBAR, "c": C_LIGHT, "m_u": M_U, "m_e": M_E, "m_C12": M_C12,
        },
        "lower_bounds_Diosi_m": {
            "XENONnT_2026_95CL": R0_XENON_95,
            "XENONnT_2026_90CL": R0_XENON_90,
            "Majorana_2022_2023_95CL_converted": R0_MAJORANA_95,
            "LNGS_2021_95prob_converted": R0_LNGS_95,
            "Vinante_Ulbricht_2021_heating": R0_CANTILEVER,
        },
    }

    # --- Self tests ---
    tests = run_self_tests()
    results["self_tests"] = tests
    print("=== SELF TESTS ===")
    for k, v in tests.items():
        print(f"  {k}: {v:.6e}")

    # --- Universal bounds at XENONnT 95% CL ---
    univ = {}
    for tau_max in [1e-6, 1e-4, 1e-3, 1e-2, 0.1, 1.0]:
        M_min = math.sqrt(math.sqrt(math.pi) * HBAR * R0_XENON_95 / (G * tau_max))
        W1_min = math.sqrt(12.0 * math.sqrt(math.pi) * HBAR * R0_XENON_95**3 / (G * tau_max))
        univ[f"tau_{tau_max:g}s"] = {"M_diff_min_kg": M_min, "M_diff_min_u": M_min / M_U, "W1_min_kg_m": W1_min}
    results["universal_thresholds_XENON95"] = univ

    # --- Check 2406.18494 graphene benchmarks (both Diósi and 8*pi-Penrose norms) ---
    a_g = 2.46e-10
    A_cell = a_g * a_g * math.sqrt(3.0) / 2.0
    sigma_g = 2.0 * M_C12 / A_cell
    c0_gr = 3.35e-10
    rho_gr = sigma_g / c0_gr # 2272.0 kg/m^3

    print("\n=== GRAPHENE 2406.18494 BENCHMARKS ===")
    gr_res = {}
    for label, L in [("mono_25um", 25e-6), ("mono_246um", 246e-6)]:
        M = sigma_g * L * L
        d = 4.0 * L
        e_45, _ = E_DP_block(M, L, L, 0.0, (d, 0.0, 0.0), R0_XENON_95)
        e_1A, _ = E_DP_block(M, L, L, 0.0, (d, 0.0, 0.0), 1e-10)
        tau_45 = HBAR / e_45
        tau_1A = HBAR / e_1A
        r_max_diosi = find_R0_max(lambda r: E_DP_block(M, L, L, 0.0, (d, 0.0, 0.0), r)[0], 0.01)
        r_max_8pi = find_R0_max(lambda r: EIGHT_PI * E_DP_block(M, L, L, 0.0, (d, 0.0, 0.0), r)[0], 0.01)
        # Also compute 8pi tau at 1 A and 4.5 A to compare with 2406.18494 Fig 1
        gr_res[label] = {
            "L_m": L, "d_m": d, "M_kg": M, "N_atoms": M / M_C12,
            "tau_Diosi_at_1A_s": tau_1A, "tau_Diosi_at_4p5A_s": tau_45,
            "tau_8pi_at_1A_s": tau_1A / EIGHT_PI, "tau_8pi_at_4p5A_s": tau_45 / EIGHT_PI,
            "R0_max_Diosi_tau0p01s_m": r_max_diosi,
            "R0_max_8pi_tau0p01s_m": r_max_8pi,
        }
        print(f"  {label}: tau_Diosi(4.5A)={tau_45:.4g} s, tau_8pi(4.5A)={tau_45/EIGHT_PI:.4g} s, "
              f"R0_max_Diosi={r_max_diosi}, R0_max_8pi={r_max_8pi}")

    # Exact graphene monolayer d-scan at L=25 um
    L25 = 25e-6
    M25 = sigma_g * L25 * L25
    dscan = {}
    for dfac in [0.1, 1.0, 4.0, 10.0, 100.0, 1e6]:
        d_val = dfac * L25
        e_v, _ = E_DP_block(M25, L25, L25, 0.0, (d_val, 0.0, 0.0), R0_XENON_95)
        e_v_big, _ = E_DP_block(M25, L25, L25, 0.0, (d_val, 0.0, 0.0), 1e-4)
        dscan[f"d_{dfac:g}L"] = {
            "d_m": d_val, "tau_Diosi_at_4p5A_s": HBAR / e_v,
            "tau_8pi_at_4p5A_s": HBAR / (EIGHT_PI * e_v),
            "tau_Diosi_at_100um_s": HBAR / e_v_big,
        }
    gr_res["mono_25um_dscan"] = dscan

    # Threshold L_min for graphene monolayer (d=4L, tau=0.01 s at R0=4.5e-10 m) in Diósi and 8*pi norms
    def tau_mono_at_4p5(L: float, mult: float = 1.0) -> float:
        M = sigma_g * L * L
        return HBAR / (mult * E_DP_block(M, L, L, 0.0, (4.0 * L, 0.0, 0.0), R0_XENON_95)[0])

    L_min_diosi = optimize.brentq(lambda x: math.log(tau_mono_at_4p5(math.exp(x), 1.0) / 0.01),
                                  math.log(1e-4), math.log(1e-2), xtol=1e-10)
    L_min_diosi = math.exp(L_min_diosi)
    L_min_8pi = optimize.brentq(lambda x: math.log(tau_mono_at_4p5(math.exp(x), EIGHT_PI) / 0.01),
                                math.log(5e-5), math.log(5e-3), xtol=1e-10)
    L_min_8pi = math.exp(L_min_8pi)
    # Also for rhombic graphene sheet with N1=N2=10^6 (side 246 um, area sqrt(3)/2 * 246^2)
    A_rhomb_246 = (246e-6)**2 * math.sqrt(3.0) / 2.0
    L_eq_246 = math.sqrt(A_rhomb_246)
    e_r246_45, _ = E_DP_block(sigma_g * A_rhomb_246, L_eq_246, L_eq_246, 0.0, (4.0 * 246e-6, 0.0, 0.0), R0_XENON_95)
    r_max_r246_8pi = find_R0_max(lambda r: EIGHT_PI * E_DP_block(sigma_g * A_rhomb_246, L_eq_246, L_eq_246, 0.0, (4.0 * 246e-6, 0.0, 0.0), r)[0], 0.01)
    gr_res["L_min_mono_Diosi_m"] = L_min_diosi
    gr_res["N_min_mono_Diosi"] = sigma_g * L_min_diosi**2 / M_C12
    gr_res["L_min_mono_8pi_m"] = L_min_8pi
    gr_res["N_min_mono_8pi"] = sigma_g * L_min_8pi**2 / M_C12
    gr_res["rhomb_246um_tau_8pi_4p5A_s"] = HBAR / (EIGHT_PI * e_r246_45)
    gr_res["rhomb_246um_R0_max_8pi_m"] = r_max_r246_8pi
    print(f"  L_min(mono, Diósi, 4.5A, 0.01s) = {L_min_diosi*1e6:.2f} um (N={gr_res['N_min_mono_Diosi']:.3e})")
    print(f"  L_min(mono, 8pi,   4.5A, 0.01s) = {L_min_8pi*1e6:.2f} um (N={gr_res['N_min_mono_8pi']:.3e})")
    print(f"  rhomb 246um: tau_8pi(4.5A)={gr_res['rhomb_246um_tau_8pi_4p5A_s']:.4g} s, R0_max_8pi={r_max_r246_8pi:.4g} m")

    # Also 3D graphite cubes (2406.18494 Fig. 3 benchmarks) + L_min_cube
    gr_cubes = {}
    for L in [0.1e-6, 1.0e-6, 10.0e-6, 25.0e-6]:
        M = rho_gr * L**3
        d = 4.0 * L
        e_45, _ = E_DP_block(M, L, L, L, (d, 0.0, 0.0), R0_XENON_95)
        r_max_d = find_R0_max(lambda r: E_DP_block(M, L, L, L, (d, 0.0, 0.0), r)[0], 0.01)
        r_max_8 = find_R0_max(lambda r: EIGHT_PI * E_DP_block(M, L, L, L, (d, 0.0, 0.0), r)[0], 0.01)
        gr_cubes[f"cube_{L*1e6:g}um"] = {
            "L_m": L, "M_kg": M, "N_atoms": M / M_C12,
            "tau_Diosi_4p5A_s": HBAR / e_45, "tau_8pi_4p5A_s": HBAR / (EIGHT_PI * e_45),
            "R0_max_Diosi_m": r_max_d, "R0_max_8pi_m": r_max_8,
        }
        print(f"  graphite cube {L*1e6:g} um: tau_Diosi(4.5A)={HBAR/e_45:.4g} s, "
              f"tau_8pi(4.5A)={HBAR/(EIGHT_PI*e_45):.4g} s, R0_max_Diosi={r_max_d}, R0_max_8pi={r_max_8}")

    def tau_cube_at_4p5(L: float, mult: float = 1.0) -> float:
        M = rho_gr * L**3
        return HBAR / (mult * E_DP_block(M, L, L, L, (4.0 * L, 0.0, 0.0), R0_XENON_95)[0])

    L_min_cube_diosi = math.exp(optimize.brentq(lambda x: math.log(tau_cube_at_4p5(math.exp(x), 1.0) / 0.01),
                                                math.log(1e-7), math.log(1e-5), xtol=1e-10))
    L_min_cube_8pi = math.exp(optimize.brentq(lambda x: math.log(tau_cube_at_4p5(math.exp(x), EIGHT_PI) / 0.01),
                                              math.log(1e-7), math.log(1e-5), xtol=1e-10))
    gr_cubes["L_min_cube_Diosi_m"] = L_min_cube_diosi
    gr_cubes["N_min_cube_Diosi"] = rho_gr * L_min_cube_diosi**3 / M_C12
    gr_cubes["L_min_cube_8pi_m"] = L_min_cube_8pi
    gr_cubes["N_min_cube_8pi"] = rho_gr * L_min_cube_8pi**3 / M_C12
    print(f"  L_min(graphite cube, Diósi, 4.5A, 0.01s) = {L_min_cube_diosi*1e6:.3f} um (N={gr_cubes['N_min_cube_Diosi']:.3e})")
    print(f"  L_min(graphite cube, 8pi,   4.5A, 0.01s) = {L_min_cube_8pi*1e6:.3f} um (N={gr_cubes['N_min_cube_8pi']:.3e})")
    gr_res["cubes"] = gr_cubes
    results["graphene_2406_benchmarks"] = gr_res

    # --- Full spectrum of physical detector records & macroscopic criteria (Diósi norm!) ---
    print("\n=== FULL SPECTRUM OF CRITERIA (DIÓSI NORMALIZATION) ===")
    criteria: Dict[str, object] = {}

    def record_criterion(
        name: str,
        category: str,
        E_fn: Callable[[float], float],
        tau_max_list: List[float],
        description: str,
        M_diff: Optional[float] = None,
        W1: Optional[float] = None,
    ):
        e_xen95 = E_fn(R0_XENON_95)
        e_xen90 = E_fn(R0_XENON_90)
        e_maj95 = E_fn(R0_MAJORANA_95)
        e_lngs = E_fn(R0_LNGS_95)
        entry = {
            "category": category,
            "description": description,
            "E_DP_at_XENON95_J": e_xen95,
            "tau_at_XENON95_s": HBAR / e_xen95 if e_xen95 > 0 else float("inf"),
            "tau_at_XENON90_s": HBAR / e_xen90 if e_xen90 > 0 else float("inf"),
            "tau_at_Majorana95_s": HBAR / e_maj95 if e_maj95 > 0 else float("inf"),
            "tau_at_LNGS95_s": HBAR / e_lngs if e_lngs > 0 else float("inf"),
            "windows_XENON95": {},
        }
        if M_diff is not None and W1 is not None:
            eb = E_DP_universal_bound(M_diff, W1, R0_XENON_95)
            entry["M_diff_kg"] = M_diff
            entry["W1_kg_m"] = W1
            entry["tau_lower_bound_universal_at_XENON95_s"] = HBAR / eb if eb > 0 else float("inf")
        for tm in tau_max_list:
            rmax = find_R0_max(E_fn, tm, R0_XENON_95)
            entry["windows_XENON95"][f"tau_{tm:g}s"] = {
                "tau_max_s": tm,
                "allowed": rmax is not None,
                "R0_max_m": rmax,
            }
        criteria[name] = entry
        t0 = entry["tau_at_XENON95_s"]
        wstr = ", ".join(
            f"tau<={tm:g}s: {'EMPTY' if entry['windows_XENON95'][f'tau_{tm:g}s']['R0_max_m'] is None else format(entry['windows_XENON95'][f'tau_{tm:g}s']['R0_max_m'], '.3e')+' m'}"
            for tm in tau_max_list
        )
        print(f"  [{category}] {name}: tau(4.5A)={t0:.3e} s | {wstr}")

    # 1. Graphene monolayer 25 um, d=100 um (2406.18494)
    record_criterion(
        "graphene_mono_25um_d100um", "2406_benchmark",
        lambda r: E_DP_block(sigma_g*(25e-6)**2, 25e-6, 25e-6, 0.0, (100e-6, 0.0, 0.0), r)[0],
        [0.01, 0.1, 1.0],
        "25 um square graphene monolayer displaced by 100 um",
        M_diff=sigma_g*(25e-6)**2, W1=sigma_g*(25e-6)**2*100e-6,
    )
    # 2. Graphene monolayer 246 um, d=984 um (2406.18494)
    record_criterion(
        "graphene_mono_246um_d984um", "2406_benchmark",
        lambda r: E_DP_block(sigma_g*(246e-6)**2, 246e-6, 246e-6, 0.0, (984e-6, 0.0, 0.0), r)[0],
        [0.01, 0.1, 1.0],
        "246 um square graphene monolayer displaced by 984 um",
        M_diff=sigma_g*(246e-6)**2, W1=sigma_g*(246e-6)**2*984e-6,
    )
    # 3. 3D barely-visible specks (25 um cube of water / graphite / gold, d=100 um)
    for mat, rho_m in [("water", 1000.0), ("graphite", rho_gr), ("gold", 19320.0)]:
        L = 25e-6
        M = rho_m * L**3
        record_criterion(
            f"speck_3d_25um_{mat}_d100um", "macro_eye_3d",
            lambda r, M=M: E_DP_block(M, L, L, L, (100e-6, 0.0, 0.0), r)[0],
            [0.01, 0.1],
            f"25 um cube of {mat} (M={M:.2e} kg) displaced by 100 um",
            M_diff=M, W1=M*100e-6,
        )
    # 4. Marshall-Simon-Penrose-Bouwmeester (2003) Si mirror: 10 um cube, d=1e-13 m (single-photon recoil)
    M_mspb = 2330.0 * (10e-6)**3
    record_criterion(
        "MSPB_mirror_10um_d1fm_100pm", "optomech_benchmark",
        lambda r: E_DP_block(M_mspb, 10e-6, 10e-6, 10e-6, (0.0, 0.0, 1e-13), r)[0],
        [2e-3, 0.01, 1.0],
        "10 um Si cube (M=2.33e-12 kg) displaced by 1e-13 m (0.001 A, photon-recoil scale; cf. MSPB 2003)",
        M_diff=M_mspb * (1e-13 / 10e-6), W1=M_mspb * 1e-13,
    )
    record_criterion(
        "MSPB_mirror_10um_d40um", "2406_benchmark",
        lambda r: E_DP_block(M_mspb, 10e-6, 10e-6, 10e-6, (40e-6, 0.0, 0.0), r)[0],
        [0.01],
        "10 um Si cube displaced by 4L=40 um (cf. 2406.18494 Fig. 3)",
        M_diff=M_mspb, W1=M_mspb * 40e-6,
    )

    # 5. Salart et al. (2008) 2 mg gold-surfaced glass mirror: 3 x 2 x 0.15 mm^3, d = 12.6 nm
    M_sal = 2e-6
    Lx_s, Ly_s, Lz_s = 3e-3, 2e-3, 0.15e-3
    d_sal = 12.6e-9
    record_criterion(
        "salart2008_mirror_2mg_block", "macro_detector_mirror",
        lambda r: E_DP_block(M_sal, Lx_s, Ly_s, Lz_s, (0.0, 0.0, d_sal), r)[0],
        [1e-6, 1e-5, 6e-5, 0.01],
        "Salart et al. (2008) 2 mg mirror (3x2x0.15 mm^3) displaced along thickness by 12.6 nm",
        M_diff=M_sal * (d_sal / Lz_s), W1=M_sal * d_sal,
    )
    # Also sphere approximation used in Salart Eq. 1 (same M=2 mg, same V=0.9 mm^3 -> R_eq)
    V_sal = Lx_s * Ly_s * Lz_s
    R_sal_eq = (3.0 * V_sal / (4.0 * math.pi)) ** (1.0 / 3.0)
    record_criterion(
        "salart2008_mirror_2mg_sphere_eq", "macro_detector_mirror",
        lambda r: E_DP_sphere_displaced(M_sal, R_sal_eq, d_sal, r)[0],
        [1e-6, 1e-5, 6e-5, 0.01],
        "Salart et al. (2008) equal-volume sphere approximation (R=0.599 mm, M=2 mg, d=12.6 nm)",
        M_diff=M_sal * (d_sal / (2.0 * R_sal_eq)), W1=M_sal * d_sal,
    )
    # Also 140 mg PZT actuator block (3 x 3 x 2 mm^3, moving end by 12.6 nm -> modeled as rigid 6.3 nm mean or exact extension)
    record_criterion(
        "salart2008_PZT_140mg_d6p3nm_eff", "macro_detector_mirror",
        lambda r: E_DP_block(140e-6, 3e-3, 3e-3, 2e-3, (0.0, 0.0, 6.3e-9), r)[0],
        [1e-6, 1e-5, 6e-5, 0.01],
        "Salart et al. (2008) 140 mg PZT block (3x3x2 mm^3), effective 6.3 nm rigid shift (approx. half of 12.6 nm expansion)",
        M_diff=140e-6 * (6.3e-9 / 2e-3), W1=140e-6 * 6.3e-9,
    )

    # 6. Quandt-Wiese (2026, arXiv:1701.00353) isolated capacitor-biased SPAD (Fig. 7)
    record_criterion(
        "QW2026_isolated_SPAD_capacitor", "isolated_detector",
        lambda r: E_DP_capacitor_exact(0.07, 0.07, 1e-3, 4000.0, 3e-5, 8960.0, 0.3e-13, r)[0],
        [0.01, 1.0, 30.0, 100.0],
        "Quandt-Wiese (2026) Fig. 7 isolated Cu/Al2O3/Cu plate capacitor (7x7 cm, d_diel=1 mm, dd=0.3e-3 A, continuum exact)",
    )
    # QW2026 piezo + 2 mg SiO2 mirror (Fig. 8, static at ds = 54 A)
    record_criterion(
        "QW2026_piezo_mirror_54A_static", "macro_detector_mirror",
        lambda r: E_DP_piezo_mirror_disk_exact(1.5e-3, 0.2e-3, 7600.0, 0.1e-3, 2650.0, 54e-10, r)[0],
        [0.6e-6, 1e-6, 1e-5, 0.01],
        "Quandt-Wiese (2026) Fig. 8: 11 mg PZT + 1.87 mg SiO2 mirror disk (R=1.5 mm), static Delta s = 54 A",
    )

    # 6b. Exact time-integrated Quandt-Wiese Fig. 8: int_0^{T_G} E_DP(t; R_0) dt = hbar
    # Because ds(t) = ds_inf * (1 - exp(-t/tau_p)), E_DP(t; R_0) = E_1(R_0) * (ds(t)/ds_inf)^2
    # where E_1(R_0) is E_DP at ds = ds_inf = d_33 * V_E = 90 A!
    # int_0^T (1 - e^{-t/tau_p})^2 dt = tau_p * [u - 2(1 - e^-u) + 0.5(1 - e^{-2u})], u = T/tau_p.
    ds_inf = 600e-12 * 15.0  # 90 A
    tau_p = 500.0 * 1300e-12 # 0.65 us (QW rounds to 0.66 us)
    def qw_TG_of_R0(r: float) -> float:
        e_inf = E_DP_piezo_mirror_disk_exact(1.5e-3, 0.2e-3, 7600.0, 0.1e-3, 2650.0, ds_inf, r)[0]
        target = HBAR / (e_inf * tau_p)
        def h_u(u: float) -> float:
            return u - 2.0 * (1.0 - math.exp(-u)) + 0.5 * (1.0 - math.exp(-2.0 * u)) - target
        u_hi = max(10.0, target + 5.0)
        while h_u(u_hi) < 0:
            u_hi *= 2.0
        u_sol = optimize.brentq(h_u, 1e-12, u_hi, xtol=1e-12, rtol=1e-12)
        return u_sol * tau_p

    qw_TG_45 = qw_TG_of_R0(R0_XENON_95)
    qw_TG_100nm = qw_TG_of_R0(1e-7)
    qw_ds_at_TG_100nm = ds_inf * (1.0 - math.exp(-qw_TG_100nm / tau_p))
    qw_R0_max_1us = optimize.brentq(lambda x: math.log(qw_TG_of_R0(math.exp(x)) / 1e-6), math.log(R0_XENON_95), math.log(1e-1))
    qw_R0_max_10ms = optimize.brentq(lambda x: math.log(qw_TG_of_R0(math.exp(x)) / 1e-2), math.log(R0_XENON_95), math.log(1.0))
    results["QW2026_time_integrated_Fig8"] = {
        "ds_inf_m": ds_inf,
        "tau_piezo_s": tau_p,
        "T_G_at_100nm_s": qw_TG_100nm,
        "ds_at_TG_100nm_A": qw_ds_at_TG_100nm * 1e10,
        "T_G_at_4p5A_s": qw_TG_45,
        "R0_max_TG_1us_m": math.exp(qw_R0_max_1us),
        "R0_max_TG_10ms_m": math.exp(qw_R0_max_10ms),
    }
    print(f"  [QW2026 time-int] T_G(100nm)={qw_TG_100nm*1e6:.3f} us (ds={qw_ds_at_TG_100nm*1e10:.2f} A), "
          f"R0_max(1us)={math.exp(qw_R0_max_1us):.3e} m, R0_max(10ms)={math.exp(qw_R0_max_10ms):.3e} m")

    # 7. Electronic & superconducting detector records (no mechanical actuator)
    # 7a. SPAD electron avalanche (1e8 electrons moved by 70 um)
    M_spad_e = 1e8 * M_E
    record_criterion(
        "SPAD_avalanche_1e8e_d70um", "electronic_detector",
        lambda r: E_DP_point_pair(M_spad_e, 70e-6, r),
        [0.01, 1.0],
        "1e8 electrons in SPAD avalanche shifted by 70 um (upper bound ignoring spread)",
        M_diff=M_spad_e, W1=M_spad_e * 70e-6,
    )
    # 7b. PMT electron cascade (1e7 electrons moved by 5 cm)
    M_pmt_e = 1e7 * M_E
    record_criterion(
        "PMT_cascade_1e7e_d5cm", "electronic_detector",
        lambda r: E_DP_point_pair(M_pmt_e, 0.05, r),
        [0.01, 1.0],
        "1e7 electrons in PMT cascade shifted by 5 cm (upper bound ignoring spread)",
        M_diff=M_pmt_e, W1=M_pmt_e * 0.05,
    )
    # 7c. Charge/transmon qubit (1 Cooper pair shifted by 200 um)
    M_cp = 2.0 * M_E
    record_criterion(
        "transmon_1CooperPair_d200um", "superconducting",
        lambda r: E_DP_point_pair(M_cp, 200e-6, r),
        [0.01, 1.0],
        "Single Cooper pair (2 m_e) displaced by 200 um across transmon pads",
        M_diff=M_cp, W1=M_cp * 200e-6,
    )
    # 7d. Flux qubit / SQUID persistent current (I=1 uA, L=100 pH -> magnetic energy E_B/c^2)
    M_flux_em = 0.5 * 100e-12 * (1e-6)**2 / (C_LIGHT**2)
    record_criterion(
        "flux_qubit_magnetic_energy_equiv", "superconducting",
        lambda r: E_DP_point_pair(M_flux_em, 10e-6, r),
        [0.01, 1.0],
        "Superconducting flux qubit (I=1 uA, L=100 pH): mass-energy equiv 0.5 L I^2 / c^2 shifted 10 um (upper bound; exact Newtonian Delta rho = 0 for steady loop reversal)",
        M_diff=M_flux_em, W1=M_flux_em * 10e-6,
    )
    # 7e. SNSPD hotspot thermal expansion (NbN 100 nm x 5 nm x 1 um, rho=8400, alpha=1e-5/K, dT=8 K)
    M_snspd = 8400.0 * 100e-9 * 5e-9 * 1e-6
    dl_snspd = 1e-5 * 8.0 * 1e-6
    record_criterion(
        "SNSPD_hotspot_thermal_expansion", "superconducting",
        lambda r: E_DP_universal_bound(M_snspd, M_snspd * dl_snspd, r),
        [0.01, 1.0],
        "SNSPD NbN hotspot (100x5x1000 nm^3, dT=8 K) thermal expansion (rigorous W1 upper bound)",
        M_diff=M_snspd, W1=M_snspd * dl_snspd,
    )
    # 7f. CMOS/DRAM pixel capacitor (10 fF, V=1 V, SiO2 d=10 nm, eps_r=3.9, E=70 GPa, rho=2200)
    d_cmos = 10e-9
    eps_r_sio2 = 3.9
    A_cmos = 10e-15 * d_cmos / (EPS0 * eps_r_sio2)
    L_cmos = math.sqrt(A_cmos)
    dd_cmos = 0.5 * EPS0 * eps_r_sio2 * (1.0**2) / (70e9 * d_cmos) # P = (1/2) eps0 eps_r E^2 -> dd = P d / E_el
    record_criterion(
        "CMOS_DRAM_10fF_1V_cap_compression", "electronic_detector",
        lambda r: E_DP_capacitor_exact(L_cmos, L_cmos, d_cmos, 2200.0, 20e-9, 2700.0, dd_cmos, r)[0],
        [0.01, 1.0],
        "DRAM/CMOS pixel capacitor (C=10 fF, V=1 V, SiO2 10 nm, Al plates 20 nm) electrostatic compression",
    )
    # 7g. Lab DAQ electrolytic/ceramic capacitor (1 uF, V=5 V, BaTiO3 eps_r=1000, d=10 um, E=100 GPa, rho=6000)
    d_daq = 10e-6
    eps_r_bto = 1000.0
    A_daq = 1e-6 * d_daq / (EPS0 * eps_r_bto) # ~ 1.13e-3 m^2 (3.36 cm x 3.36 cm effective)
    L_daq = math.sqrt(A_daq)
    dd_daq = 0.5 * EPS0 * eps_r_bto * (5.0 / d_daq)**2 * d_daq / 100e9
    record_criterion(
        "DAQ_1uF_5V_cap_compression", "electronic_detector",
        lambda r: E_DP_capacitor_exact(L_daq, L_daq, d_daq, 6000.0, 2e-6, 8960.0, dd_daq, r)[0],
        [1e-3, 0.01, 1.0],
        "Macroscopic DAQ decoupling capacitor (C=1 uF, V=5 V, d=10 um, BaTiO3 eps_r=1000) electrostatic compression (single-layer equiv.)",
    )

    # 8. Classic macroscopic particle detector records
    # 8a. Cloud-chamber water droplet condensation from vapor (rho_v = 0.0173 kg/m^3 -> rho_l = 1000 kg/m^3)
    rho_w = 1000.0
    rho_vap = 0.0173 # saturated water vapor at 20 C
    for a_um in [1.0, 5.0, 10.0, 50.0]:
        a_m = a_um * 1e-6
        R_vap = a_m * (rho_w / rho_vap) ** (1.0 / 3.0)
        M_drop = (4.0/3.0) * math.pi * rho_w * a_m**3
        record_criterion(
            f"cloud_droplet_condense_{a_um:g}um", "cloud_chamber",
            lambda r, a_m=a_m, R_vap=R_vap: E_DP_concentric_sphere(rho_w, a_m, rho_vap, R_vap, r)[0],
            [0.01, 0.1, 1.0],
            f"Cloud chamber water droplet a={a_um:g} um (M={M_drop:.2e} kg) condensing from 20 C vapor (R_v={R_vap*1e6:.0f} um)",
        )
    # 8b. Cloud-chamber droplet displaced by 100 um (e.g. gravitational fall over 0.1 s is 49 mm; over 4.5 ms is 100 um!)
    for a_um in [1.0, 5.0, 10.0]:
        a_m = a_um * 1e-6
        M_drop = (4.0/3.0) * math.pi * rho_w * a_m**3
        # Note: terminal Stokes settling velocity in air (eta=1.81e-5 Pa s): v_t = 2 rho_w g a^2 / (9 eta)
        v_stokes = 2.0 * rho_w * 9.81 * a_m**2 / (9.0 * 1.81e-5)
        d_fall_10ms = v_stokes * 0.01
        record_criterion(
            f"cloud_droplet_fall10ms_{a_um:g}um", "cloud_chamber",
            lambda r, M_drop=M_drop, a_m=a_m, d_f=d_fall_10ms: E_DP_sphere_displaced(M_drop, a_m, d_f, r)[0],
            [0.01, 0.1],
            f"Cloud chamber water droplet a={a_um:g} um Stokes-falling d={d_fall_10ms*1e6:.2f} um in 10 ms",
            M_diff=M_drop, W1=M_drop * d_fall_10ms,
        )
    # 8c. Bubble-chamber bubble (LH2 rho=71 kg/m^3, chamber scale R_ch=0.1 m; plus R_ch scan at a=100 um)
    for a_um in [50.0, 100.0, 500.0]:
        a_m = a_um * 1e-6
        m_cav = (4.0/3.0) * math.pi * 71.0 * a_m**3
        record_criterion(
            f"bubble_LH2_{a_um:g}um_Rch10cm", "bubble_chamber",
            lambda r, a_m=a_m: E_DP_bubble_expansion(71.0, a_m, 0.1, r)[0],
            [1e-3, 0.01, 0.1],
            f"Liquid-H2 bubble chamber (rho=71 kg/m^3, R_ch=10 cm), bubble radius a={a_um:g} um (m_cav={m_cav:.2e} kg)",
        )
    for R_ch in [0.01, 1.0]:
        record_criterion(
            f"bubble_LH2_100um_Rch{R_ch:g}m", "bubble_chamber",
            lambda r, R_ch=R_ch: E_DP_bubble_expansion(71.0, 100e-6, R_ch, r)[0],
            [1e-3, 0.01, 0.1],
            f"Liquid-H2 bubble chamber (rho=71 kg/m^3, R_ch={R_ch:g} m), bubble radius a=100 um",
        )
    # 8d. Photographic silver halide emulsion: latent image (100 Ag atoms) vs developed Ag grain (a=0.5 um)
    m_Ag = 107.87 * M_U
    record_criterion(
        "photo_latent_image_100Ag_d100nm", "photographic",
        lambda r: E_DP_point_pair(100.0 * m_Ag, 1e-7, r),
        [0.01, 1.0],
        "Photographic latent image: 100 Ag atoms clustered/moved 100 nm",
        M_diff=100.0 * m_Ag, W1=100.0 * m_Ag * 1e-7,
    )
    a_ag = 0.5e-6
    M_ag = 10490.0 * (4.0/3.0) * math.pi * a_ag**3
    record_criterion(
        "photo_developed_Ag_grain_0p5um", "photographic",
        lambda r: E_DP_sphere_displaced(M_ag, a_ag, 2.0 * a_ag, r)[0],
        [0.01, 0.1, 1.0],
        "Developed photographic Ag grain (a=0.5 um, M=5.5e-15 kg) displaced by 2a=1 um",
        M_diff=M_ag, W1=M_ag * 2.0 * a_ag,
    )
    # 8e. Electromechanical relay armature & analog galvanometer pointer
    M_relay = 10e-6 # 10 mg iron armature, 3 x 1 x 0.4 mm^3, rho~8333
    record_criterion(
        "relay_armature_10mg_d0p1mm", "mechanical_pointer",
        lambda r: E_DP_block(M_relay, 3e-3, 1e-3, 0.4e-3, (0.0, 0.0, 1e-4), r)[0],
        [1e-3, 0.01],
        "Electromechanical relay armature (10 mg, 3x1x0.4 mm^3) moved by 0.1 mm",
        M_diff=M_relay * 0.25, W1=M_relay * 1e-4,
    )
    M_ptr = 1e-6 # 1 mg pointer needle, 5 x 0.2 x 0.2 mm^3, moved by 1 mm
    record_criterion(
        "pointer_needle_1mg_d1mm", "mechanical_pointer",
        lambda r: E_DP_block(M_ptr, 5e-3, 0.2e-3, 0.2e-3, (0.0, 1e-3, 0.0), r)[0],
        [0.01, 0.1],
        "Analog pointer needle (1 mg, 5x0.2x0.2 mm^3) displaced transversely by 1 mm",
        M_diff=M_ptr, W1=M_ptr * 1e-3,
    )

    # 9. Human visual perception pathway (Bassi-Deckert-Ferialdi 2010, arXiv:1011.3767)
    # 9a. 6-photon retinal rod cascade (upper bound via W1 and M_diff!)
    # Per photon: 20 transducin alpha (39 kDa each) moved ~2 um; 2000 cGMP (363 Da) moved ~2 um;
    #             300 channels * 1000 Na+ (23 Da) = 3e5 Na+ moved ~10 nm (membrane) to ~2 um (cytoplasm).
    m_trans = 6 * 20 * 39000.0 * M_U
    m_cgmp = 6 * 2000 * 363.0 * M_U
    m_na_rod = 6 * 300 * 1000 * 23.0 * M_U
    M_rod_tot = m_trans + m_cgmp + m_na_rod
    W1_rod = M_rod_tot * 2e-6 # generous: all moved 2 um (entire rod diameter)
    record_criterion(
        "human_eye_6photon_rod_cascade_BDF", "visual_perception",
        lambda r: E_DP_universal_bound(M_rod_tot, W1_rod, r),
        [0.01, 0.1, 1.0],
        "6-photon retinal rod cascade (BDF 2010: transducin + cGMP + 1.8e6 Na+ ions, rigorous M_diff/W1 upper bound)",
        M_diff=M_rod_tot, W1=W1_rod,
    )
    # 9b. Generous rod-cell upper bound: 6 rods, 1e7 Na+ ions each over 200 ms across 50 um length
    M_rod_gen = 6 * 1e7 * 23.0 * M_U
    W1_rod_gen = M_rod_gen * 50e-6
    record_criterion(
        "human_eye_6rods_1e7Na_d50um", "visual_perception",
        lambda r: E_DP_universal_bound(M_rod_gen, W1_rod_gen, r),
        [0.01, 0.1, 1.0],
        "6 retinal rods, 1e7 Na+ ions each moved 50 um (rigorous M_diff/W1 upper bound)",
        M_diff=M_rod_gen, W1=W1_rod_gen,
    )
    # 9c. Cortical neuron ion flux: 1e7 synchronized cortical neurons, each firing 1 spike
    # (~1e7 Na+ ions/neuron crossing a d_m = 5 nm bilayer of area A = 1000 um^2).
    # REALISTIC distributed calculation: incoherent sum of 1e7 separated bilayer double-layers!
    # For a single bilayer (surface mass density sigma = m_Na / A shifted by d_m = 5 nm),
    # exact Gaussian-smeared E_DP^(1)(R_0) uses our exact multilayer formula:
    #   Delta rho = sigma * [delta(z - d_m/2) - delta(z + d_m/2)] on area L_m x L_m (L_m = sqrt(1000 um^2) = 31.6 um)!
    N_neur = 1e7
    m_na_1n = 1e7 * 23.0 * M_U
    L_mem = math.sqrt(1000e-12) # 31.6 um
    d_mem = 5e-9                # 5 nm lipid bilayer
    def E_DP_neuron_ions_distributed(r: float) -> float:
        # Two opposite sheets of mass m_na_1n separated by d_mem, footprint L_mem x L_mem:
        e1, _ = E_DP_multilayer_z(L_mem, L_mem, [(m_na_1n, 0.5*d_mem, 0.0)], [(m_na_1n, -0.5*d_mem, 0.0)], r)
        return N_neur * e1
    record_criterion(
        "human_cortex_1e7neurons_Na_ions_distributed", "visual_perception",
        E_DP_neuron_ions_distributed,
        [0.01, 0.1, 1.0],
        "1e7 separated cortical neurons, 1e7 Na+/neuron crossing 5 nm bilayer (A=1000 um^2 each; exact incoherent sum)",
    )
    # 9d. Cortical axonal mechanical swelling (~1 nm radial displacement of 5 nm bilayer,
    # rho=1000 kg/m^3, 1 mm unmyelinated axon of radius 1 um -> A = 6.28e-9 m^2 per neuron, 1e7 neurons).
    # Modeled as 1e7 separated planar slabs of area A, thickness d_m = 5 nm, displaced by 1 nm!
    L_ax = math.sqrt(2.0 * math.pi * 1e-6 * 1e-3) # sqrt(6.28e-9 m^2) = 79.3 um
    M_bilayer_1n = 1000.0 * (L_ax * L_ax) * d_mem
    record_criterion(
        "human_cortex_1e7neurons_bilayer_swell_1nm", "visual_perception",
        lambda r: N_neur * E_DP_block(M_bilayer_1n, L_ax, L_ax, d_mem, (0.0, 0.0, 1e-9), r)[0],
        [0.01, 0.1, 1.0],
        "1e7 separated cortical neurons: speculative 1 nm swelling of 5 nm lipid bilayer (1 mm x 1 um-radius axon, incoherent sum)",
    )
    # Also keep single-lump universal W1/M_diff upper bound for comparison (explicitly flagged as loose bound!)
    M_cortex_ion = N_neur * m_na_1n
    record_criterion(
        "human_cortex_1e7neurons_Na_SINGLE_LUMP_BOUND", "visual_perception_bound",
        lambda r: E_DP_universal_bound(M_cortex_ion, M_cortex_ion * 1e-8, r),
        [0.01, 0.1, 1.0],
        "Loose single-lump W1/M_diff upper bound if all 1e14 Na+ ions were packed into one point mass shifted 10 nm (NOT realistic)",
        M_diff=M_cortex_ion, W1=M_cortex_ion * 1e-8,
    )
    # 9d. Cortical BOLD hemodynamic blood-volume shift (1 mm^3 voxel, 2% blood volume change -> 20 ug blood moved 0.5 mm;
    #     NOTE: occurs on ~1-2 s timescale, slower than ~0.1 s conscious visual perception!)
    M_bold = 0.02 * 1e-9 * 1060.0  # 2.12e-8 kg (21 ug)
    record_criterion(
        "human_cortex_BOLD_blood_21ug_d0p5mm", "visual_perception_slow",
        lambda r: E_DP_sphere_displaced(M_bold, 0.17e-3, 0.5e-3, r)[0],
        [0.1, 1.0, 2.0],
        "Cortical hemodynamic shift (~21 ug blood in 1 mm^3 V1 voxel shifted 0.5 mm; ~1-2 s timescale, NOT 0.1 s)",
        M_diff=M_bold, W1=M_bold * 0.5e-3,
    )

    results["criteria"] = criteria

    # --- 100-e-fold (Gamma*t=100) & multi-lower-bound sensitivity summary ---
    sens = {}
    key_crit = [
        ("graphene_mono_25um_d100um", lambda r: E_DP_block(sigma_g*(25e-6)**2, 25e-6, 25e-6, 0.0, (100e-6, 0.0, 0.0), r)[0], 0.01),
        ("graphene_mono_246um_d984um", lambda r: E_DP_block(sigma_g*(246e-6)**2, 246e-6, 246e-6, 0.0, (984e-6, 0.0, 0.0), r)[0], 0.01),
        ("speck_3d_25um_water_d100um", lambda r: E_DP_block(1000.0*(25e-6)**3, 25e-6, 25e-6, 25e-6, (100e-6, 0.0, 0.0), r)[0], 0.01),
        ("speck_3d_25um_graphite_d100um", lambda r: E_DP_block(rho_gr*(25e-6)**3, 25e-6, 25e-6, 25e-6, (100e-6, 0.0, 0.0), r)[0], 0.01),
        ("salart2008_mirror_2mg_block", lambda r: E_DP_block(2e-6, 3e-3, 2e-3, 0.15e-3, (0.0, 0.0, 12.6e-9), r)[0], 1e-6),
        ("salart2008_mirror_2mg_block_10ms", lambda r: E_DP_block(2e-6, 3e-3, 2e-3, 0.15e-3, (0.0, 0.0, 12.6e-9), r)[0], 0.01),
        ("QW2026_piezo_mirror_54A_static", lambda r: E_DP_piezo_mirror_disk_exact(1.5e-3, 0.2e-3, 7600.0, 0.1e-3, 2650.0, 54e-10, r)[0], 1e-6),
        ("cloud_droplet_condense_10um", lambda r: E_DP_concentric_sphere(1000.0, 10e-6, 0.0173, 10e-6*(1000.0/0.0173)**(1.0/3.0), r)[0], 0.01),
        ("bubble_LH2_100um_Rch10cm", lambda r: E_DP_bubble_expansion(71.0, 1e-4, 0.1, r)[0], 0.01),
        ("relay_armature_10mg_d0p1mm", lambda r: E_DP_block(10e-6, 3e-3, 1e-3, 0.4e-3, (0.0, 0.0, 1e-4), r)[0], 0.01),
        ("pointer_needle_1mg_d1mm", lambda r: E_DP_block(1e-6, 5e-3, 0.2e-3, 0.2e-3, (0.0, 1e-3, 0.0), r)[0], 0.01),
    ]
    for sname, efn, tobs in key_crit:
        sens[sname] = {
            "tau_obs_s": tobs,
            "R0_max_1efold_XENON95": find_R0_max(efn, tobs, R0_XENON_95),
            "R0_max_1efold_XENON90": find_R0_max(efn, tobs, R0_XENON_90),
            "R0_max_1efold_Maj95": find_R0_max(efn, tobs, R0_MAJORANA_95),
            "R0_max_1efold_LNGS95": find_R0_max(efn, tobs, R0_LNGS_95),
            "R0_max_100efold_XENON95": find_R0_max(efn, tobs / 100.0, R0_XENON_95),
            "R0_max_100efold_XENON90": find_R0_max(efn, tobs / 100.0, R0_XENON_90),
        }
    # Also XENONnT's own 10 keV ER recoil thermal expansion (10 keV heats 1 um LXe sphere; dV = beta * Q / (rho * c_p))
    # LXe: rho=2860 kg/m^3, c_p = 350 J/(kg K), beta_V = 2.3e-3 K^-1; Q = 10 keV = 1.602e-15 J
    # Plus ~730 ionization electrons drifted ~1 m!
    Q_xe = 10e3 * E_CHARGE
    dV_xe = 2.3e-3 * Q_xe / (2860.0 * 350.0)
    m_xe_disp = 2860.0 * dV_xe # ~ 1.05e-20 kg!
    M_xe_e = 730.0 * M_E
    record_criterion(
        "XENONnT_10keV_ER_thermal_and_e", "electronic_detector",
        lambda r: E_DP_universal_bound(m_xe_disp + M_xe_e, m_xe_disp * 1e-6 + M_xe_e * 1.0, r),
        [1e-3, 0.01, 1.0],
        "XENONnT 10 keV electronic recoil: thermal expansion mass (~1e-20 kg shifted ~1 um) + 730 drift electrons shifted 1 m (upper bound)",
        M_diff=m_xe_disp + M_xe_e, W1=m_xe_disp * 1e-6 + M_xe_e * 1.0,
    )
    results["sensitivity_bounds"] = sens

    # --- Atomic lattice vs continuum crossover table ---
    print("\n=== LATTICE / AMORPHOUS GRANULARITY VS CONTINUUM ===")
    lat_table = {}
    R_scan = [5e-12, 1e-11, 3e-11, 5e-11, 1e-10, 2e-10, 3e-10, 4.5e-10, 1e-9]
    for label, lat_key, a_lat, d_sh, direc in [
        ("diamond_Si", "diamond", 5.431e-10, 1e-11, "half"),
        ("fcc_Cu", "fcc", 3.615e-10, 1e-11, "half"),
        ("fcc_Au", "fcc", 4.078e-10, 1e-11, "half"),
        ("graphite_AB", "graphite", 2.46e-10, 1e-11, "half"),
        ("diamond_Si_d12p6nm", "diamond", 5.431e-10, 12.6e-9, "avg"),
    ]:
        rows = []
        for R in R_scan:
            rat, gmin, efac = bragg_3d_ratio_to_slab(lat_key, a_lat, d_sh, R, direc)
            rows.append({"R_eff_m": R, "ratio_Bragg_to_cont_slab": rat, "G_min_inv_m": gmin, "exp_neg_Gmin2_R2": efac})
        lat_table[label] = rows
        r_45 = [x for x in rows if abs(x["R_eff_m"] - 4.5e-10) < 1e-13][0]
        print(f"  {label}: at R_eff=4.5A, G_min={r_45['G_min_inv_m']*1e-10:.3f} A^-1, "
              f"exp(-Gmin^2 R^2)={r_45['exp_neg_Gmin2_R2']:.3e}, Bragg/cont={r_45['ratio_Bragg_to_cont_slab']:.3e}")

    # Liquid water / amorphous SiO2 Percus-Yevick check
    # Water: n = 3.34e28 m^-3, v_mol = 2.99e-29 m^3, a_hs ~ 2.75 A, eta ~ 0.45
    py_water = []
    for R in [1e-10, 2e-10, 3e-10, 4.5e-10, 1e-9]:
        rat = py_liquid_granularity_ratio(2.75e-10, 0.45, 1e-11, R, 2.99e-29)
        py_water.append({"R_eff_m": R, "ratio_PY_to_cont_slab": rat})
    lat_table["water_PY_hs"] = py_water
    print(f"  water_PY_hs: at R_eff=4.5A, PY/cont={py_water[3]['ratio_PY_to_cont_slab']:.3e}")

    # Direct finite graphene lattice vs continuum table (N1=N2=200, 2406.18494 exact sum vs continuum!)
    N1g = 200
    A_g = N1g * N1g * (a_g * a_g * math.sqrt(3.0) / 2.0)
    L_eq = math.sqrt(A_g)
    M_g = 2 * N1g * N1g * M_C12
    g_cross = []
    for R in [1e-11, 3e-11, 5e-11, 1e-10, 1.5e-10, 2e-10, 3e-10, 4.5e-10, 1e-9]:
        el = graphene_lattice_E_DP(N1g, N1g, (4.0 * L_eq, 0.0), R)
        ec, _ = E_DP_block(M_g, L_eq, L_eq, 0.0, (4.0 * L_eq, 0.0, 0.0), R)
        eb = graphene_bragg_bulk_E_DP(L_eq, L_eq, 4.0 * L_eq, 0.0, R)
        g_cross.append({
            "R_eff_m": R, "E_lat_J": el, "E_cont_J": ec, "E_bragg_bulk_J": eb,
            "lat_over_cont": el / ec, "lat_over_cont_plus_bragg": el / (ec + eb),
        })
    lat_table["graphene_N80000_exact_vs_cont"] = g_cross
    results["lattice_vs_continuum"] = lat_table

    # --- Quandt-Wiese Fig. 7 capacitor: full R_0 curve (continuum + Debye-Waller nuclear) ---
    # Al2O3: sigma = 0.053 A, T_DP/hbar = 9.7 MHz/cm^3; Cu: sigma = 0.086 A, T_DP/hbar = 39.3 MHz/cm^3 (300 K)
    # Wait: compute exact Debye-Waller effective width R_eff = sqrt(R_0^2 + sigma^2) and exact Bragg ratio!
    qw_curve = []
    for R0 in np.geomspace(1e-12, 1.0, 25):
        R0 = float(R0)
        ec, _ = E_DP_capacitor_exact(0.07, 0.07, 1e-3, 4000.0, 3e-5, 8960.0, 0.3e-13, R0)
        # Approximate amorphous nuclear term (QW Eq. 30 with sigma -> sqrt(R0^2 + sigma^2)!)
        A_c = 0.07 * 0.07
        dd = 0.3e-13
        sig_d = math.sqrt(R0**2 + (0.053e-10)**2)
        sig_p = math.sqrt(R0**2 + (0.086e-10)**2)
        # Note QW Eq. 17 scales as 1/sigma, Eq. 30 has 1/sigma^3 total -> scale by (sigma_0/sigma_eff)^3
        # Check exact: T_DP/hbar * (sigma_0/sigma_eff)^3 for d_diel, plate.
        # Add hard-core/Bragg cutoff note: exact Bragg kills it for R0 > 1 A; here we show BOTH continuum and QW-amorphous!
        e_nucl_d = HBAR * (9.7e12 * A_c * 1e-3 / 12.0) * (dd / 0.053e-10)**2 / 12.0 * (0.053e-10 / sig_d)**3
        e_nucl_p = HBAR * (39.3e12 * A_c * 3e-5 / 2.0) * (dd / 0.086e-10)**2 / 12.0 * (0.086e-10 / sig_p)**3
        e_nucl_qw = e_nucl_d + e_nucl_p
        qw_curve.append({
            "R0_m": R0,
            "tau_cont_s": HBAR / ec,
            "tau_QW_amorphous_approx_s": HBAR / (ec + e_nucl_qw),
            "tau_cont_plus_bragg_s": HBAR / (ec + e_nucl_qw * math.exp(-((2*math.pi/2.5e-10)*R0)**2)),
        })
    results["QW2026_capacitor_curve"] = qw_curve

    # Also record exact finite-area vs QW37 ratio for piezo mirror, and exact QW2026 Fig. 7 other 3 components
    # Si resistor: r=1 mm, l=13 cm, rho=2340, dr=1.3e-16 m; extended rod Eq (6): pi G V rho^2 dr^2
    # Cu wire: r=0.5 mm, l=100 cm, rho=8960, dr=0.01e-19 m; extended rod Eq (6)
    # Si SPAD: r=250 um, d=70 um, rho=2340, dd=0.7e-13 m; disk extended to right Eq (6): (1/3) 2 pi G V rho^2 dd^2
    V_spad = math.pi * (250e-6)**2 * 70e-6
    V_res = math.pi * (1e-3)**2 * 0.13
    V_wire = math.pi * (0.5e-3)**2 * 1.0
    results["QW2026_Fig7_all_components_continuum_plateau"] = {
        "capacitor_QW31_inf_slab_tau_s": HBAR / (2.0*math.pi*G*0.07*0.07*(1e-3*4000.0**2/12.0 + 0.5*3e-5*8960.0**2)*(0.3e-13)**2),
        "capacitor_exact_4p5A_tau_s": HBAR / E_DP_capacitor_exact(0.07, 0.07, 1e-3, 4000.0, 3e-5, 8960.0, 0.3e-13, R0_XENON_95)[0],
        "capacitor_exact_100nm_tau_s": HBAR / E_DP_capacitor_exact(0.07, 0.07, 1e-3, 4000.0, 3e-5, 8960.0, 0.3e-13, 1e-7)[0],
        "SPAD_disk_QW6_tau_s": HBAR / ((1.0/3.0)*2.0*math.pi*G*V_spad*2340.0**2*(0.7e-13)**2),
        "resistor_rod_QW6_tau_s": HBAR / (math.pi*G*V_res*2340.0**2*(1.3e-16)**2),
        "wire_rod_QW6_tau_s": HBAR / (math.pi*G*V_wire*8960.0**2*(0.01e-19)**2),
        "capacitor_electron_charge_shift_tau_4p5A_s": HBAR / E_DP_point_pair(390e-12*15.0/E_CHARGE*M_E, 1e-3, R0_XENON_95),
    }

    # --- Convergence tables (quadrature epsrel, limit, s_max_factor, AND finite lattice N) ---
    print("\n=== CONVERGENCE TABLES ===")
    conv: Dict[str, object] = {}

    # C1: Quadrature convergence on 4 representative geometries + "one step beyond"
    quad_cases = [
        ("graphene_mono_246um_R0_4p5A", lambda eps, lim, sf: E_DP_block(sigma_g*(246e-6)**2, 246e-6, 246e-6, 0.0, (984e-6, 0.0, 0.0), R0_XENON_95, epsrel=eps, limit=lim, s_max_factor=sf)[0]),
        ("salart_mirror_2mg_R0_0p1mm", lambda eps, lim, sf: E_DP_block(2e-6, 3e-3, 2e-3, 0.15e-3, (0.0, 0.0, 12.6e-9), 1e-4, epsrel=eps, limit=lim, s_max_factor=sf)[0]),
        ("QW_capacitor_R0_1mm", lambda eps, lim, sf: E_DP_capacitor_exact(0.07, 0.07, 1e-3, 4000.0, 3e-5, 8960.0, 0.3e-13, 1e-3, epsrel=eps, limit=lim, s_max_factor=sf)[0]),
        ("QW_piezo_mirror_R0_1mm", lambda eps, lim, sf: E_DP_piezo_mirror_disk_exact(1.5e-3, 0.2e-3, 7600.0, 0.1e-3, 2650.0, 54e-10, 1e-3, epsrel=eps, limit=lim, s_max_factor=sf)[0]),
    ]
    quad_levels = [
        (1e-5, 50, 1e3),
        (1e-7, 100, 1e4),
        (1e-9, 150, 1e5),
        (1e-11, 200, 1e6),   # relied-upon level
        (1e-13, 400, 1e8),   # one step beyond
    ]
    conv_quad = {}
    for cname, fn in quad_cases:
        vals = []
        for eps, lim, sf in quad_levels:
            v = fn(eps, lim, sf)
            vals.append({"epsrel": eps, "limit": lim, "s_max_factor": sf, "E_DP_J": v, "tau_s": HBAR / v})
        ref = vals[-1]["E_DP_J"]
        for row in vals:
            row["rel_err_vs_finest"] = abs(row["E_DP_J"] - ref) / ref
        conv_quad[cname] = vals
        print(f"  quad {cname}: relied-upon rel_err={vals[-2]['rel_err_vs_finest']:.2e}, finest tau={vals[-1]['tau_s']:.12e} s")
    conv["quadrature"] = conv_quad

    # C2: Finite-size graphene honeycomb lattice -> continuum convergence at R_0 = 4.5 A
    # (N1 = N2 = 50, 100, 200, 400, 800; note N1=800 -> N=1.28e6 atoms!)
    lat_conv = []
    for N1 in [50, 100, 200, 400, 800]:
        A_n = N1 * N1 * A_cell
        L_n = math.sqrt(A_n)
        M_n = 2 * N1 * N1 * M_C12
        e_l = graphene_lattice_E_DP(N1, N1, (4.0 * L_n, 0.0), R0_XENON_95)
        e_c, _ = E_DP_block(M_n, L_n, L_n, 0.0, (4.0 * L_n, 0.0, 0.0), R0_XENON_95)
        # Note: exact rhombus vs equal-area square differs by a tiny O(1%) shape factor!
        # Verify shape factor stabilizes to constant as N1 -> inf (scaling out N^2/L):
        lat_conv.append({
            "N1": N1, "N_atoms": 2 * N1 * N1, "L_eq_nm": L_n * 1e9,
            "E_lat_J": e_l, "E_sq_cont_J": e_c, "ratio_lat_over_sq_cont": e_l / e_c,
        })
        print(f"  graphene lat N1={N1:3d} (N={2*N1*N1:7d}, L={L_n*1e9:6.1f} nm): E_lat/E_sq_cont = {e_l/e_c:.6f}")
    conv["graphene_lattice_N_to_continuum_4p5A"] = lat_conv

    # C3: Sphere k-space quadrature convergence (cloud droplet & bubble chamber)
    sph_conv = {}
    for sname, sfn in [
        ("cloud_droplet_10um_R0_1mm", lambda eps, lim: E_DP_concentric_sphere(1000.0, 10e-6, 0.0173, 10e-6*(1000/0.0173)**(1/3), 1e-3, epsrel=eps, limit=lim)[0]),
        ("bubble_LH2_100um_R0_1mm", lambda eps, lim: E_DP_bubble_expansion(71.0, 1e-4, 0.1, 1e-3, epsrel=eps, limit=lim)[0]),
        ("salart_sphere_R0_0p1mm", lambda eps, lim: E_DP_sphere_displaced(2e-6, R_sal_eq, 12.6e-9, 1e-4, epsrel=eps, limit=lim)[0]),
    ]:
        rows = []
        for eps, lim in [(1e-5, 100), (1e-7, 200), (1e-9, 300), (1e-11, 300), (1e-13, 600)]:
            v = sfn(eps, lim)
            rows.append({"epsrel": eps, "limit": lim, "E_DP_J": v, "tau_s": HBAR / v})
        ref = rows[-1]["E_DP_J"]
        for row in rows:
            row["rel_err_vs_finest"] = abs(row["E_DP_J"] - ref) / ref
        sph_conv[sname] = rows
        print(f"  sph {sname}: relied-upon rel_err={rows[-2]['rel_err_vs_finest']:.2e}, finest tau={rows[-1]['tau_s']:.12e} s")
    conv["sphere_kquad"] = sph_conv

    results["convergence"] = conv

    out_path = os.path.join(out_dir, "dp_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path} ({os.path.getsize(out_path)} bytes)")


if __name__ == "__main__":
    main()

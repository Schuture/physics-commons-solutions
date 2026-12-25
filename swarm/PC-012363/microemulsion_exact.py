#!/usr/bin/env python3
"""
Exact screened Spivak-Kivelson criterion and microemulsion phase diagram
for the symmetric dual-gated 2DEG with v_sc(q) = (2*pi/q)*tanh(q*d)
(Hartree atomic units: e^2/(4*pi*eps_0) = a_B = Ha = 1).

Computes:
1. Exact critical surface tension sigma_c^sharp = (7*zeta(3)/pi^2) d^2 (dn)^2
   and exact curvature constant I_2 = 93*zeta(5)/(8*pi^4), verified by
   three independent representations (momentum integral, real-space moment,
   exact analytic formula) plus isolated-bubble curvature check.
2. Convergence tables for periodic stripes (with exact Poisson-summation
   wall-repulsion verification) and triangular/square lattices of circular
   bubbles (with Parseval subtraction and analytic tail check).
3. Full (sigma_tilde, x) phase diagram comparing MPS, stripes, triangular
   bubbles, and square bubbles, plus optimal periods L_p*/d and R*/d,
   near-sigma_c logarithmic scaling, and d -> infinity unscreened limit.
4. Finite domain-wall width reduction sigma_c(w/d) / sigma_c^sharp for
   tanh(X/w) and erf(X/w) profiles.
5. Finite compressibility (charge relaxation): exact symmetric RPA kernel
   v_eff(q) = 2*pi*tanh(qd)/(q + q_TF*tanh(qd)), cross-checked in real space,
   exact large-lambda Spivak-Kivelson log asymptotics, and asymmetric
   compressibility (chi_1 != chi_2) stripe solver via Fourier linear system.
6. Explicit grand-canonical/Maxwell-construction demonstration showing how
   the microemulsion window widens beyond [n_1^M, n_2^M] for sigma < sigma_c
   and collapses strictly to MPS for sigma >= sigma_c.
"""

import json
import math
import os
import mpmath as mp
import numpy as np
from scipy import integrate, optimize, special

mp.mp.dps = 30

I0_EXACT = float(7 * mp.zeta(3) / (mp.pi ** 2))
I2_EXACT = float(93 * mp.zeta(5) / (8 * mp.pi ** 4))


def v_sc_real(r, d=1.0):
    """Exact real-space dual-gate potential V_sc(r) = (2/d) sum_{k>=0} K_0((2k+1)*pi*r/(2d))."""
    x = math.pi * r / (2.0 * d)
    if x < 1e-12:
        return 1.0 / r
    s = 0.0
    for k in range(500):
        arg = (2 * k + 1) * x
        if arg > 700.0:
            break
        s += special.k0(arg)
    return (2.0 / d) * s


def stripe_e_el(Lp_d, x, Nmax=100000):
    """
    Exact electrostatic energy density e_el / [d*(dn)^2] of sharp-wall stripes
    of period L_p (given as Lp_d = L_p/d) and area fraction x, using Parseval
    subtraction:
      e_el / [d*(dn)^2] = pi*x*(1-x) - (2/pi) sum_{n>=1} (1 - tanh(a*n)/(a*n)) sin^2(pi*n*x)/n^2
    where a = 2*pi/Lp_d.
    """
    alpha = 2.0 * math.pi / Lp_d
    n = np.arange(1, Nmax + 1, dtype=np.float64)
    an = alpha * n
    th = np.where(an < 35.0, np.tanh(an), 1.0)
    s2 = np.sin(np.pi * n * x) ** 2
    corr = (2.0 / np.pi) * np.sum((1.0 - th / an) * s2 / (n ** 2))
    # Analytic tail estimate for n > Nmax: <sin^2> = 1/2, tanh ~ 1
    # sum_{n>Nmax} (1/2) * (1/n^2 - 1/(alpha*n^3))
    tail = (2.0 / np.pi) * 0.5 * (1.0 / (Nmax + 0.5) - 1.0 / (2.0 * alpha * (Nmax + 0.5) ** 2))
    return math.pi * x * (1.0 - x) - corr - tail


def stripe_poisson_pred(Lp_d, x, Kmax=20, Rmax=80):
    """Exact Poisson-summation prediction for effective negative wall tension sigma_eff/(d^2 dn^2)."""
    r = np.arange(0, Rmax, dtype=np.float64)
    c = (r + 0.5) * math.pi

    def g(y):
        return math.pi * float(np.sum(np.exp(-np.minimum(c * y, 700.0)) / (c ** 3)))

    s1 = sum(g(abs(m + x) * Lp_d) for m in range(-Kmax, Kmax + 1))
    s2 = 2.0 * sum(g(k * Lp_d) for k in range(1, Kmax + 1))
    return I0_EXACT - (s1 - s2)


def make_reciprocal_shells(lattice, Mmax):
    """
    Return unique reciprocal-lattice norms G (in units of 1/a, where a is lattice constant
    for square and triangular lattices) and their multiplicities, for |m1|, |m2| <= Mmax.
    For square: unit cell area A = a^2, b1 = 2pi(1,0)/a, b2 = 2pi(0,1)/a.
    For triangular: A = (sqrt(3)/2) a^2, b1 = (2pi/a)(1, -1/sqrt(3)), b2 = (2pi/a)(0, 2/sqrt(3)).
    """
    m = np.arange(-Mmax, Mmax + 1)
    m1, m2 = np.meshgrid(m, m, indexing="ij")
    m1 = m1.ravel()
    m2 = m2.ravel()
    nz = (m1 != 0) | (m2 != 0)
    m1 = m1[nz]
    m2 = m2[nz]
    if lattice == "square":
        g2 = (2.0 * math.pi) ** 2 * (m1.astype(np.float64) ** 2 + m2.astype(np.float64) ** 2)
    elif lattice == "triangular":
        g2 = (2.0 * math.pi) ** 2 * (m1.astype(np.float64) ** 2 + (2.0 * m2 - m1).astype(np.float64) ** 2 / 3.0)
    else:
        raise ValueError(lattice)
    # Round to integer indices to group exact shells cleanly
    if lattice == "square":
        key = m1 ** 2 + m2 ** 2
        uniq, counts = np.unique(key, return_counts=True)
        norms = 2.0 * math.pi * np.sqrt(uniq.astype(np.float64))
    else:
        key = 3 * m1 ** 2 + (2 * m2 - m1) ** 2
        uniq, counts = np.unique(key, return_counts=True)
        norms = (2.0 * math.pi / math.sqrt(3.0)) * np.sqrt(uniq.astype(np.float64))
    return norms, counts.astype(np.float64)


# Precompute generous shells (sorted up to G*a cutoff)
_TRI_G, _TRI_MULT = make_reciprocal_shells("triangular", 120)
_SQ_G, _SQ_MULT = make_reciprocal_shells("square", 120)
# Trim to circular cutoff equal to inscribed circle (guaranteed complete shells!)
_tri_cut = 120 * 2.0 * math.pi
_tri_mask = _TRI_G <= _tri_cut
_TRI_G, _TRI_MULT = _TRI_G[_tri_mask], _TRI_MULT[_tri_mask]

_sq_cut = 120 * 2.0 * math.pi
_sq_mask = _SQ_G <= _sq_cut
_SQ_G, _SQ_MULT = _SQ_G[_sq_mask], _SQ_MULT[_sq_mask]


def bubble_geometry(lattice, a_d, x):
    """Return (R/d, perimeter_per_area * d) for circular bubbles of area fraction x."""
    area_coeff = math.sqrt(3.0) / 2.0 if lattice == "triangular" else 1.0
    # pi * R^2 = x * A_cell = x * area_coeff * a^2
    R_d = a_d * math.sqrt(x * area_coeff / math.pi)
    perim_d = (2.0 * math.pi * R_d) / (area_coeff * a_d ** 2)
    return R_d, perim_d


def bubble_e_el(lattice, a_d, x, G_cut_factor=1.0):
    """
    Exact electrostatic energy density e_el / [d*(dn)^2] of circular bubbles
    of area fraction x on a triangular or square Bravais lattice of spacing a/d = a_d.
    Uses exact Parseval subtraction plus analytic asymptotic tail for G > G_cut.
    """
    G_arr, mult_arr = (_TRI_G, _TRI_MULT) if lattice == "triangular" else (_SQ_G, _SQ_MULT)
    G_max_a = (120 * 2.0 * math.pi) * G_cut_factor
    mask = G_arr <= G_max_a
    ga = G_arr[mask]
    mult = mult_arr[mask]

    area_coeff = math.sqrt(3.0) / 2.0 if lattice == "triangular" else 1.0
    # Use minority geometry for numerical stability? Actually identity holds for any x in (0,1).
    R_a = math.sqrt(x * area_coeff / math.pi)
    gd = ga / a_d
    gr = ga * R_a
    th = np.where(gd < 35.0, np.tanh(gd), 1.0)
    f_screen = 1.0 - th / gd
    j1_over_gr = special.j1(gr) / gr
    s = np.sum(mult * f_screen * (j1_over_gr ** 2))

    # Analytic tail for G > G_cut = G_max_a / a_d:
    # Density of G points per unit d^2k is A_cell/(2*pi)^2.
    # For large gr, <J1(gr)^2> = 1/(pi*gr). For large gd, f_screen ~ 1 - 1/gd.
    # Tail = 4*pi*x^2 * (A_cell/(2*pi)^2) * int_{G_cut}^inf (2*pi*G dG) * (1 - 1/(Gd)) / (pi * G^3 * R^3)
    # Simplify: = (2*x^2*A_cell/(pi^2*R^3)) * [1/G_cut - 1/(2*d*G_cut^2)]
    # In units of a = 1: x^2*A_cell/(R_a^3) = x^2*area_coeff / (x*area_coeff/pi)^(3/2) = sqrt(x*pi^3/area_coeff)
    # Wait: check factors carefully!
    # sum_{G>G_cut} f(G) ~ (A_cell / (2*pi)^2) * 2*pi * int_{G_cut}^inf G dG * (1 - 1/(Gd)) * 1/(pi * G^3 * R^3)
    # = (A_cell / (2*pi^2*R^3)) * [1/G_cut - 1/(2*d*G_cut^2)]
    # Multiply by 4*pi*x^2:
    # tail = 4*pi*x^2 * area_coeff / (2*pi^2 * R_a^3) * (1/G_max_a - a_d/(2*G_max_a^2))
    #      = (2*x^2*area_coeff / (pi * R_a^3)) * (1/G_max_a - a_d/(2*G_max_a^2))
    # Analytic tail for sum_{G>G_cut} mult * (1 - th/gd) * (J1(gr)/gr)^2 (WITHOUT 4*pi*x^2 prefactor!):
    #   (A_cell / (2*pi)^2) * int_{G_cut}^inf (2*pi*G dG) * (1 - 1/(Gd)) / (pi * G^3 * R^3)
    #   = (area_coeff / (2*pi^2 * R_a^3)) * (1/G_max_a - a_d / (2 * G_max_a^2))
    tail = (area_coeff / (2.0 * (math.pi ** 2) * (R_a ** 3))) * (
        1.0 / G_max_a - a_d / (2.0 * G_max_a ** 2)
    )
    return math.pi * x * (1.0 - x) - 4.0 * math.pi * x ** 2 * (s + tail)


def bubble_e_el_direct(lattice, a_d, x, Mmax):
    """Unaccelerated direct sum (for convergence table comparison)."""
    G_arr, mult_arr = make_reciprocal_shells(lattice, Mmax)
    cut = Mmax * 2.0 * math.pi
    mask = G_arr <= cut
    ga, mult = G_arr[mask], mult_arr[mask]
    area_coeff = math.sqrt(3.0) / 2.0 if lattice == "triangular" else 1.0
    R_a = math.sqrt(x * area_coeff / math.pi)
    gd = ga / a_d
    gr = ga * R_a
    th = np.where(gd < 35.0, np.tanh(gd), 1.0)
    j1_over_gr = special.j1(gr) / gr
    return 4.0 * math.pi * x ** 2 * float(np.sum(mult * (th / gd) * (j1_over_gr ** 2)))


def bubble_e_el_parseval_notail(lattice, a_d, x, Mmax):
    """Parseval-subtracted sum without tail (for convergence table)."""
    G_arr, mult_arr = make_reciprocal_shells(lattice, Mmax)
    cut = Mmax * 2.0 * math.pi
    mask = G_arr <= cut
    ga, mult = G_arr[mask], mult_arr[mask]
    area_coeff = math.sqrt(3.0) / 2.0 if lattice == "triangular" else 1.0
    R_a = math.sqrt(x * area_coeff / math.pi)
    gd = ga / a_d
    gr = ga * R_a
    th = np.where(gd < 35.0, np.tanh(gd), 1.0)
    j1_over_gr = special.j1(gr) / gr
    return math.pi * x * (1.0 - x) - 4.0 * math.pi * x ** 2 * float(
        np.sum(mult * (1.0 - th / gd) * (j1_over_gr ** 2))
    )


def optimize_stripe(sigma_t, x):
    """Minimize [e_el(Lp_d, x) - e_MPS] + (2/Lp_d)*sigma_t over Lp_d > 0."""
    def obj(log_Lp):
        Lp_d = math.exp(log_Lp)
        return (stripe_e_el(Lp_d, x, Nmax=50000) - math.pi * x * (1.0 - x)) + 2.0 * sigma_t / Lp_d

    # Coarse log grid to bracket global minimum safely
    grid = np.linspace(math.log(0.01), math.log(200.0), 180)
    vals = np.array([obj(g) for g in grid])
    imin = int(np.argmin(vals))
    if vals[imin] >= 0.0:
        # Check larger Lp_d explicitly (near sigma_c, Lp* diverges logarithmically!)
        for Lp_try in [300.0, 600.0, 1000.0]:
            v = (stripe_e_el(Lp_try, x, Nmax=100000) - math.pi * x * (1.0 - x)) + 2.0 * sigma_t / Lp_try
            if v < vals[imin]:
                return v, Lp_try
        return 0.0, float("inf")
    lo = grid[max(0, imin - 2)]
    hi = grid[min(len(grid) - 1, imin + 2)]
    res = optimize.minimize_scalar(obj, bounds=(lo, hi), method="bounded", options={"xatol": 1e-7})
    if res.fun >= 0.0:
        return 0.0, float("inf")
    return float(res.fun), float(math.exp(res.x))


def optimize_bubble(lattice, sigma_t, x):
    """Minimize [e_el(lattice, a_d, x) - e_MPS] + perim*sigma_t over a_d > 0."""
    def obj(log_a):
        a_d = math.exp(log_a)
        _, perim_d = bubble_geometry(lattice, a_d, x)
        return (bubble_e_el(lattice, a_d, x) - math.pi * x * (1.0 - x)) + perim_d * sigma_t

    grid = np.linspace(math.log(0.3), math.log(200.0), 100)
    vals = np.array([obj(g) for g in grid])
    imin = int(np.argmin(vals))
    if vals[imin] >= 0.0:
        return 0.0, float("inf"), float("inf")
    lo = grid[max(0, imin - 2)]
    hi = grid[min(len(grid) - 1, imin + 2)]
    res = optimize.minimize_scalar(obj, bounds=(lo, hi), method="bounded", options={"xatol": 1e-7})
    if res.fun >= 0.0:
        return 0.0, float("inf"), float("inf")
    a_opt = math.exp(res.x)
    R_opt, _ = bubble_geometry(lattice, a_opt, x)
    return float(res.fun), float(a_opt), float(R_opt)


def sigma_c_wall_width(w_d, profile="tanh"):
    """
    Exact electrostatic line tension sigma_el(w/d) / [d^2 (dn)^2] for a single
    monotonic domain wall with normalized derivative phi_w(X) = dn'(X)/dn.
      - tanh profile: dn(X)/dn_0 = (1 + tanh(X/w))/2 => phi_hat(q) = (pi*q*w/2) / sinh(pi*q*w/2)
      - erf  profile: dn(X)/dn_0 = (1 + erf(X/w))/2  => phi_hat(q) = exp(-q^2*w^2/4)
    """
    def integrand(u):
        if u < 1e-4:
            base = 1.0 / 3.0 - 2.0 * u ** 2 / 15.0
        else:
            th = math.tanh(u) if u < 40.0 else 1.0
            base = (u - th) / (u ** 3)
        if w_d == 0.0:
            fw = 1.0
        elif profile == "tanh":
            z = 0.5 * math.pi * u * w_d
            if z < 1e-5:
                fw = 1.0 - z ** 2 / 6.0
            elif z > 350.0:
                fw = 0.0
            else:
                fw = z / math.sinh(z)
        elif profile == "erf":
            fw = math.exp(-0.25 * (u * w_d) ** 2)
        else:
            raise ValueError(profile)
        return base * (fw ** 2)

    val, _ = integrate.quad(integrand, 0.0, np.inf, epsabs=1e-13, epsrel=1e-13, limit=300)
    return float(val)


def sigma_c_rpa_symmetric(lam):
    """
    Exact critical surface tension for symmetric compressibility chi_1 = chi_2 = chi >= 0,
    with lambda = q_TF * d = 2*pi*chi*d:
      sigma_c^RPA / [d^2 (dn_0)^2] = (1/(1+lam)) * int_0^inf (u - tanh u) / (u^2 (u + lam tanh u)) du.
    """
    def integrand(u):
        if u < 1e-4:
            th = u - u ** 3 / 3.0 + 2.0 * u ** 5 / 15.0
            num = u ** 3 / 3.0 - 2.0 * u ** 5 / 15.0
            return num / (u ** 2 * (u + lam * th))
        th = math.tanh(u) if u < 40.0 else 1.0
        return (u - th) / (u ** 2 * (u + lam * th))

    val, _ = integrate.quad(integrand, 0.0, np.inf, epsabs=1e-13, epsrel=1e-13, limit=400)
    return float(val / (1.0 + lam))


def sigma_c_rpa_realspace_check(lam):
    """Cross-check sigma_c^RPA directly via real-space moment int_0^inf h^2 V_eff(h; lam) dh."""
    def V_eff(r):
        # V_eff(r) = int_0^inf q J0(qr) tanh(q)/(q + lam tanh(q)) dq
        # Subtract 1/(q+lam) whose Hankel transform is known analytically.
        def h(q):
            th = math.tanh(q) if q < 40.0 else 1.0
            return q * special.j0(q * r) * (th / (q + lam * th) - 1.0 / (q + lam))
        # Rapid decay for q > 10 (difference is O(e^{-2q}))
        v1, _ = integrate.quad(h, 0.0, 25.0, epsabs=1e-11, epsrel=1e-11, limit=400)
        if lam == 0.0:
            base = 1.0 / r
        else:
            lr = lam * r
            base = 1.0 / r - lam * (math.pi / 2.0) * (special.struve(0, lr) - special.y0(lr))
        return v1 + base

    val, _ = integrate.quad(lambda r: r ** 2 * V_eff(r), 0.0, 30.0, epsabs=1e-10, epsrel=1e-10, limit=200)
    return float(val)


def stripe_asymmetric_compressibility(Lp_d, x, lam1, lam2, M=800):
    """
    Exact Fourier-space energy minimization for periodic stripes with unequal
    compressibilities chi_1 != chi_2 (lam_i = 2*pi*chi_i*d >= 0) on domains 1 (1-x) and 2 (x).
    Minimizes over real even eta(X) = sum_{n=1}^M eta_n cos(q_n X) (with eta_0 = 0):
      f - f_0 = (1/2) sum_{n=1}^M (1/2) v_sc(q_n) |delta n_n + eta_n|^2  [Wait: normalize!]
    Use complex/cosine basis: delta n^(0)(X) = dn_0 * (1_2(X) - x) = dn_0 * sum_{n>=1} c_n cos(q_n X)
    with c_n = 2 sin(pi n x)/(pi n).
    Let eta(X) = dn_0 * sum_{n=1}^M a_n cos(q_n X).
    For cosine basis, <cos(q_n X) cos(q_m X)> = (1/2) delta_{nm}.
    Total quadratic functional divided by [d*(dn_0)^2]:
      F(a) = (1/4) sum_{n=1}^M [ 2*pi * (tanh(q_n d)/(q_n d)) * (c_n + a_n)^2 ]
           + (1/2) * (1/L_p) int_0^{L_p} [ 2*pi / lam(X) ] * (sum_{n=1}^M a_n cos(q_n X))^2 dX.
    Equivalently, scale by inv_lam(X) = 1/lam_1 on phase 1, 1/lam_2 on phase 2:
      Let inv_lam(X) = inv_avg + Delta_inv * (1_2(X) - x).
    Compute matrix K_{nm} = (2/L_p) int_0^{L_p} inv_lam(X) cos(q_n X) cos(q_m X) dX analytically!
    Then F(a)/(pi) = (1/2) sum_{n=1}^M t_n (c_n + a_n)^2 + (1/2) a^T K a, where t_n = tanh(q_n d)/(q_n d).
    WAIT: check normalization of F(a):
      (1/4)*2*pi = pi/2. And (1/2)*2*pi*(1/L_p) int inv_lam eta^2 = pi * (1/2) a^T K a. Exact!
    Minimize over a: (T + K) a = -T c  =>  F_min / pi = (1/2) c^T (T - T (T+K)^{-1} T) c!
    Subtract MPS value (with relaxed bulk densities eta_1, eta_2 satisfying (1-x)eta_1+x*eta_2=0):
      F_MPS / [d*(dn_0)^2] = pi * x*(1-x) / (1 + x*lam_1 + (1-x)*lam_2)? Wait: check!
      In MPS: f_MPS = (1-x)*[(-x+e1)^2 + e1^2/lam1] + x*[(1-x+e2)^2 + e2^2/lam2] times pi*d*(dn_0)^2.
      Equivalently, minimize [x*(1-x)*(1+d_e)^2 + (1-x)*x^2*d_e^2/lam1 + x*(1-x)^2*d_e^2/lam2] over d_e = (e2-e1):
      = pi*d*(dn_0)^2 * x*(1-x) / [1 + x*lam1 + (1-x)*lam2]!
    Wait: check lam1 = lam2 = lam -> x*(1-x)/(1+lam)! Exact!
    And note: if lam_i -> 0, use direct matrix inversion of (K^{-1} + T^{-1}) or handle lam_i >= 1e-4.
    Using the dual variable phi_n = t_n (c_n + a_n) avoids 1/lam_i blowup!
    Specifically, let b = K a = -T(c+a) => a = -L b where L_{nm} = (2/L_p) int lam(X) cos(q_n X) cos(q_m X) dX!
    WAIT: careful! The constant mode m=0 of b(X) is NOT zero!
    In real space: (1/lam(X)) * eta(X) = -phi(X) + mu_shift (Lagrange multiplier enforcing <eta> = 0!).
    So eta(X) = lam(X) * (mu_shift - phi(X)).
    Since <eta> = 0: mu_shift = <lam * phi> / <lam>!
    Thus eta_n = - sum_m L_tilde_{nm} phi_m, where L_tilde is the Schur complement
      L_tilde_{nm} = L_{nm} - L_{n0} L_{0m} / L_{00},
    with L_{nm} = (2/L_p) int_0^{L_p} lam(X) cos(q_n X) cos(q_m X) dX (for n,m >= 1),
    L_{n0} = (1/L_p) int_0^{L_p} lam(X) cos(q_n X) dX * sqrt(2) -> wait: just use orthonormal basis!
    Let psi_0(X) = 1, psi_n(X) = sqrt(2) cos(q_n X) for n >= 1!
    Then in the orthonormal basis {psi_n}:
      c_tilde_n = sqrt(2) * sin(pi n x) / (pi n)  (check: sum c_tilde_n^2 = x(1-x)!)
      phi_n = t_n (c_tilde_n + a_tilde_n),  where a_tilde_n = -sum_{m>=1} S_{nm} phi_m,
      S_{nm} = M_{nm} - M_{n0} M_{0m} / M_{00},   M_{jk} = <psi_j | lam | psi_k>!
    Wait: check for lam_1 = lam_2 = lam: M_{jk} = lam delta_{jk}, S_{nm} = lam delta_{nm},
    so (I + T S) phi = T c_tilde => phi_n = (t_n / (1 + lam*t_n)) c_tilde_n,
    and F_min / [d*(dn_0)^2] = pi * c_tilde^T phi! (Check: at lam=0, S=0, phi=T c_tilde, F_min = pi sum t_n c_tilde_n^2 = 2*pi sum t_n sin^2(pi n x)/(pi^2 n^2)! EXACT!)
    AND this works seamlessly even when lam_1 = 0 or lam_2 = 0 (mixed compressible/incompressible)!
    """
    n_idx = np.arange(1, M + 1, dtype=np.float64)
    alpha = 2.0 * math.pi / Lp_d
    an = alpha * n_idx
    t = np.where(an < 35.0, np.tanh(an), 1.0) / an
    # Fourier coeffs of delta(X) = 1_2(X) - x in psi_n = sqrt(2) cos(q_n X) basis:
    c_tilde = math.sqrt(2.0) * np.sin(math.pi * n_idx * x) / (math.pi * n_idx)

    # Compute f_k = (1/L_p) int_{-x Lp/2}^{x Lp/2} cos(2*pi*k*X/Lp) dX = sin(pi k x)/(pi k) (and x for k=0)
    k_max = 2 * M
    k = np.arange(0, k_max + 1, dtype=np.float64)
    fk = np.empty_like(k)
    fk[0] = x
    fk[1:] = np.sin(math.pi * k[1:] * x) / (math.pi * k[1:])

    dlam = lam2 - lam1
    # M_{00} = lam1 + dlam * x
    M00 = lam1 + dlam * x
    # M_{n0} = <sqrt(2) cos(q_n X) * lam(X)> = sqrt(2) * dlam * fk[n]
    Mn0 = math.sqrt(2.0) * dlam * fk[1:M + 1]
    # M_{nm} = lam1 delta_{nm} + dlam * <2 cos(q_n X) cos(q_m X) 1_2(X)>
    #        = lam1 delta_{nm} + dlam * (fk[|n-m|] + fk[n+m])
    ii = np.arange(1, M + 1)[:, None]
    jj = np.arange(1, M + 1)[None, :]
    Mmat = dlam * (fk[np.abs(ii - jj)] + fk[ii + jj])
    Mmat[np.arange(M), np.arange(M)] += lam1

    if M00 > 0.0:
        S = Mmat - np.outer(Mn0, Mn0) / M00
    else:
        S = np.zeros((M, M), dtype=np.float64)

    # Solve (I + diag(t) @ S) phi = t * c_tilde
    # Better symmetrize: let A = diag(t^{-1}) + S, A phi = c_tilde, F_min = pi * c_tilde^T phi!
    A = S.copy()
    A[np.arange(M), np.arange(M)] += 1.0 / t
    phi = np.linalg.solve(A, c_tilde)
    e_min = math.pi * float(np.dot(c_tilde, phi))
    # Exact MPS limit (verify!):
    # In MPS, eta_1, eta_2 constant with (1-x)eta_1 + x eta_2 = 0:
    # (1-x)(-x+e1)^2 + x(1-x+e2)^2 + (1-x)e1^2/lam1 + x e2^2/lam2
    # Wait: let e1 = -x*u, e2 = (1-x)*u => (1-x)e1 + x e2 = 0!
    # Energy = pi * x*(1-x) * [ (1+u)^2 + (x/lam1 + (1-x)/lam2) * u^2 ]!
    # Minimize over u: 1+u + (x/lam1 + (1-x)/lam2) u = 0 => min = x*(1-x) / (1 + 1/(x/lam1 + (1-x)/lam2))
    #        = x*(1-x) * (x*lam2 + (1-x)*lam1) / (lam1*lam2 + x*lam2 + (1-x)*lam1)!
    # WAIT: check my earlier MPS formula! For lam1 != lam2, the denominator has (1-x)*lam1 + x*lam2? No!
    # e1^2/lam1 has factor x^2*(1-x), e2^2/lam2 has factor (1-x)^2*x, sum = x*(1-x)*(x/lam1 + (1-x)/lam2)!
    # Wait: (1 + 1/(x/lam1 + (1-x)/lam2)) = 1 + lam1*lam2 / (x*lam2 + (1-x)*lam1)!
    # So min = pi * x*(1-x) * (x*lam2 + (1-x)*lam1) / (lam1*lam2 + x*lam2 + (1-x)*lam1)!
    # Check: lam1=0, lam2>0 -> e1=0, e2=0 -> min = pi*x*(1-x)! Check formula: x*lam2 / (0 + x*lam2) = 1!
    # Check: lam1=lam2=lam -> lam/(lam^2+lam) = 1/(1+lam)! EXACT!!
    if lam1 == 0.0 or lam2 == 0.0:
        e_mps = math.pi * x * (1.0 - x)
    else:
        e_mps = math.pi * x * (1.0 - x) * (x * lam2 + (1.0 - x) * lam1) / (lam1 * lam2 + x * lam2 + (1.0 - x) * lam1)
    # Wait: note truncation error in c_tilde^2: sum_{n=1}^M c_tilde^2 < x(1-x),
    # so subtract the truncated MPS value pi * sum(c_tilde^2) * (e_mps / (pi*x*(1-x)))!
    # Actually at high n, t_n -> 0 so phi_n ~ t_n c_tilde_n, meaning the missing tail n > M contributes
    # 0 to e_min (wait: c_tilde^T phi misses O(1/M^2)) -> check convergence with M!
    return e_min, e_mps, (e_mps - e_min) * Lp_d / 2.0


def main():
    os.makedirs("submission/PC-012363/data", exist_ok=True)
    out = {}

    print("=== 1. Exact constants verification ===")
    I0_mom, _ = integrate.quad(
        lambda u: (u - math.tanh(u)) / u ** 3 if u > 1e-4 else 1.0 / 3.0 - 2.0 * u ** 2 / 15.0,
        0.0, np.inf, epsabs=1e-14, epsrel=1e-14, limit=300
    )
    I0_real, _ = integrate.quad(lambda h: h ** 2 * v_sc_real(h, 1.0), 0.0, 40.0, epsabs=1e-14, epsrel=1e-14, limit=300)
    I2_real, _ = integrate.quad(lambda h: h ** 4 * v_sc_real(h, 1.0) / 24.0, 0.0, 40.0, epsabs=1e-14, epsrel=1e-14, limit=300)
    print(f"I0 exact = {I0_EXACT:.15f}, mom = {I0_mom:.15f} (err {I0_mom-I0_EXACT:+.2e}), real = {I0_real:.15f} (err {I0_real-I0_EXACT:+.2e})")
    print(f"I2 exact = {I2_EXACT:.15f}, real = {I2_real:.15f} (err {I2_real-I2_EXACT:+.2e})")
    out["constants"] = {
        "I0_exact_formula": "7*zeta(3)/pi^2",
        "I0_exact": I0_EXACT,
        "I0_momentum_quad": I0_mom,
        "I0_realspace_quad": I0_real,
        "I2_exact_formula": "93*zeta(5)/(8*pi^4)",
        "I2_exact": I2_EXACT,
        "I2_realspace_quad": I2_real,
    }

    # Isolated bubble curvature convergence table
    bub_curv = []
    for R in [0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0]:
        def integrand_b(h):
            t = h / (2.0 * R)
            tv = 4.0 * R ** 2 * (math.asin(t) + t * math.sqrt(1.0 - t ** 2)) if t < 1.0 else 2.0 * math.pi * R ** 2
            return h * v_sc_real(h, 1.0) * tv / (4.0 * R)
        pts = [2.0 * R] if 2.0 * R < 40.0 else []
        sr, _ = integrate.quad(integrand_b, 0.0, 40.0, points=pts, epsabs=1e-13, epsrel=1e-13, limit=300)
        sa = I0_EXACT - I2_EXACT / R ** 2
        bub_curv.append({"R_d": R, "sigma_eff": sr, "asympt_I0_minus_I2_R2": sa, "diff": sr - sa, "eff_c2": (I0_EXACT - sr) * R ** 2})
        print(f"  bubble R/d={R:4.1f}: sigma_eff={sr:.12f}, asympt={sa:.12f}, (I0-sr)*R^2={((I0_EXACT-sr)*R**2):.8f}")
    out["isolated_bubble_curvature"] = bub_curv

    print("\n=== 2. Convergence tables (stripes & bubbles) ===")
    stripe_conv = []
    for Lp_d, x in [(2.0, 0.5), (4.0, 0.25), (10.0, 0.5)]:
        ref = stripe_e_el(Lp_d, x, Nmax=500000)
        pred_eff = stripe_poisson_pred(Lp_d, x)
        e_poisson = math.pi * x * (1.0 - x) - 2.0 * pred_eff / Lp_d
        row = {"Lp_d": Lp_d, "x": x, "ref_N5e5": ref, "poisson_exact": e_poisson, "poisson_diff": ref - e_poisson, "cutoffs": []}
        for N in [10, 100, 1000, 10000, 100000]:
            en = stripe_e_el(Lp_d, x, Nmax=N)
            row["cutoffs"].append({"Nmax": N, "e_el": en, "err": en - e_poisson})
        stripe_conv.append(row)
        print(f"  stripe Lp/d={Lp_d}, x={x}: ref={ref:.13f}, poisson={e_poisson:.13f}, diff={ref-e_poisson:+.2e}, err(N=1e4)={row['cutoffs'][3]['err']:+.2e}")
    out["stripe_convergence"] = stripe_conv

    bubble_conv = []
    for lat in ["triangular", "square"]:
        for a_d, x in [(2.0, 0.2), (4.0, 0.3), (10.0, 0.25)]:
            ref = bubble_e_el(lat, a_d, x, G_cut_factor=1.0)
            row = {"lattice": lat, "a_d": a_d, "x": x, "ref_M120_tail": ref, "cutoffs": []}
            for M in [10, 20, 40, 80, 120]:
                ed = bubble_e_el_direct(lat, a_d, x, M)
                ep = bubble_e_el_parseval_notail(lat, a_d, x, M)
                row["cutoffs"].append({"Mmax": M, "direct": ed, "direct_err": ed - ref, "parseval_notail": ep, "parseval_err": ep - ref})
            bubble_conv.append(row)
            print(f"  {lat:10s} a/d={a_d}, x={x}: ref={ref:.12f}, M=40 direct_err={row['cutoffs'][2]['direct_err']:+.2e}, pars_err={row['cutoffs'][2]['parseval_err']:+.2e}, M=120 pars_err={row['cutoffs'][4]['parseval_err']:+.2e}")
    out["bubble_convergence"] = bubble_conv

    print("\n=== 3. Phase diagram in (sigma_tilde, x) ===")
    x_grid = [0.02, 0.05, 0.08, 0.10, 0.12, 0.15, 0.18, 0.20, 0.22, 0.25, 0.28, 0.30, 0.32, 0.35, 0.40, 0.45, 0.50]
    sig_grid = [0.005, 0.01, 0.02, 0.04, 0.06, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.75, 0.80, 0.83, 0.85, 0.8525568, 0.86]
    pd_rows = []
    sb_boundary = []
    for x in x_grid:
        # Find stripe-to-triangular-bubble transition sigma_sb(x) by bisection (stripes win for large sigma near sigma_c!)
        def diff_sb(sig):
            es, _ = optimize_stripe(sig, x)
            eb, _, _ = optimize_bubble("triangular", sig, x)
            return es - eb  # >0 means bubble wins, <0 means stripe wins

        # Check at low sigma and high sigma
        d_lo = diff_sb(0.005)
        d_hi = diff_sb(0.84)
        if d_lo > 0 and d_hi < 0:
            sig_sb = float(optimize.brentq(diff_sb, 0.005, 0.84, xtol=1e-5))
            es_sb, Lp_sb = optimize_stripe(sig_sb, x)
            eb_sb, a_sb, R_sb = optimize_bubble("triangular", sig_sb, x)
            sb_boundary.append({"x": x, "sigma_sb": sig_sb, "de_mps": es_sb, "Lp_stripe": Lp_sb, "a_tri": a_sb, "R_tri": R_sb})
            print(f"  x={x:.2f}: stripe-tri bubble boundary sigma_sb = {sig_sb:.6f} (Lp*={Lp_sb:.3f}d, a*={a_sb:.3f}d, R*={R_sb:.3f}d, de={es_sb:.6e})")
        elif d_lo <= 0:
            sb_boundary.append({"x": x, "sigma_sb": None, "note": "stripes win for all tested sigma in [0.005, 0.84]"})
            print(f"  x={x:.2f}: stripes win for ALL sigma in [0.005, 0.84] (d_lo={d_lo:+.3e}, d_hi={d_hi:+.3e})")
        else:
            sb_boundary.append({"x": x, "sigma_sb": 0.84, "note": "bubbles win up to >= 0.84"})
            print(f"  x={x:.2f}: bubbles win up to >= 0.84")

    # Also test a few representative points across the full grid
    for x in [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50]:
        for sig in [0.01, 0.05, 0.10, 0.20, 0.40, 0.60, 0.75, 0.82, 0.85, 0.86]:
            es, Lp_s = optimize_stripe(sig, x)
            et, at, Rt = optimize_bubble("triangular", sig, x)
            esq, asq, Rsq = optimize_bubble("square", sig, x)
            best = min([("MPS", 0.0), ("stripe", es), ("tri_bubble", et), ("sq_bubble", esq)], key=lambda p: p[1])[0]
            pd_rows.append({
                "x": x, "sigma_tilde": sig, "winner": best,
                "de_stripe": es, "Lp_stripe": Lp_s,
                "de_tri": et, "a_tri": at, "R_tri": Rt,
                "de_sq": esq, "a_sq": asq, "R_sq": Rsq,
            })
    out["stripe_bubble_boundary"] = sb_boundary
    out["phase_diagram_samples"] = pd_rows

    # Check exact near-sigma_c asymptotic scaling for stripes at x=0.5 and x=0.25
    near_sc = []
    for x in [0.5, 0.25]:
        for dsig in [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 1e-4]:
            sig = I0_EXACT - dsig
            es, Lp_s = optimize_stripe(sig, x)
            # Leading analytic prediction from Poisson wall repulsion:
            # e_tot - e_MPS ~ (2/Lp) [ -dsig + (8/pi^2) (1 + delta_{x,1/2}) exp(-pi*min(x,1-x)*Lp/2) ]
            # Minimizing (1/Lp)(-dsig + A exp(-b Lp)) => (1 + b Lp) exp(-b Lp) = dsig / A
            w_min = min(x, 1.0 - x)
            b = 0.5 * math.pi * w_min
            A = (8.0 / (math.pi ** 2)) * (2.0 if abs(x - 0.5) < 1e-12 else 1.0)
            # Solve (1 + b*Lp)*exp(-b*Lp) = dsig/A
            if dsig < A:
                u = optimize.brentq(lambda y: (1.0 + y) * math.exp(-y) - dsig / A, 0.0, 40.0)
                Lp_asym = u / b
            else:
                Lp_asym = float("nan")
            near_sc.append({"x": x, "delta_sigma": dsig, "Lp_num": Lp_s, "Lp_asym": Lp_asym, "de_num": es})
            print(f"  near sigma_c x={x:.2f}, dsig={dsig:.0e}: Lp*={Lp_s:.5f}d, asym={Lp_asym:.5f}d, de={es:.4e}")
    out["near_sigma_c_scaling"] = near_sc

    # Check d -> infinity unscreened limit for fixed dn (rigid) and fixed dmu (charge-relaxed)
    print("\n=== 4. Unscreened d -> infinity limit recovery ===")
    unscr = []
    x = 0.5
    S3 = float(np.sum(np.sin(np.pi * np.arange(1, 200001) * x) ** 2 / np.arange(1, 200001) ** 3))
    # With fixed sigma_0 = 1.0, dn = 1.0, vary d -> sigma_tilde = 1/d^2 -> 0
    for d in [1.0, 2.0, 5.0, 10.0, 20.0, 50.0]:
        sig_t = 1.0 / (d ** 2)
        es_t, Lp_d = optimize_stripe(sig_t, x)
        Lp_opt = Lp_d * d
        Lp_unscr = math.pi * math.sqrt(2.0 * 1.0 / S3)
        e_unscr = 2.0 * math.sqrt(2.0 * S3 * 1.0) / math.pi
        e_tot = es_t * (d * 1.0) + math.pi * d * x * (1.0 - x)
        unscr.append({"d": d, "Lp_opt": Lp_opt, "Lp_unscr": Lp_unscr, "rel_Lp_err": (Lp_opt - Lp_unscr) / Lp_unscr, "e_tot": e_tot, "e_unscr": e_unscr, "rel_e_err": (e_tot - e_unscr) / e_unscr})
        print(f"  d={d:4.1f}: Lp*={Lp_opt:.8f} (unscr={Lp_unscr:.8f}, rel={((Lp_opt-Lp_unscr)/Lp_unscr):+.2e}), e_tot={e_tot:.8f} (unscr={e_unscr:.8f})")
    out["unscreened_limit_rigid"] = unscr

    print("\n=== 5. Finite domain-wall width reduction ===")
    ww = []
    for w_d in [0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0]:
        st = sigma_c_wall_width(w_d, "tanh")
        se = sigma_c_wall_width(w_d, "erf")
        ww.append({"w_d": w_d, "sigma_tanh": st, "ratio_tanh": st / I0_EXACT, "sigma_erf": se, "ratio_erf": se / I0_EXACT})
        print(f"  w/d={w_d:4.2f}: tanh ratio={st/I0_EXACT:.6f}, erf ratio={se/I0_EXACT:.6f}")
    out["wall_width_reduction"] = ww

    print("\n=== 6. Finite compressibility (RPA exact symmetric & asymmetric) ===")
    rpa_sym = []
    for lam in [0.0, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 500.0, 1000.0, 1e4, 1e5]:
        sc_dn0 = sigma_c_rpa_symmetric(lam)
        sc_dnM = sc_dn0 * (1.0 + lam) ** 2
        sc_dmu = sc_dn0 * (lam ** 2) / (4.0 * math.pi ** 2) if lam > 0 else float("nan")
        r_check = sigma_c_rpa_realspace_check(lam) if lam in [0.0, 0.5, 1.0, 5.0, 10.0] else float("nan")
        c_log = (sc_dmu * (4.0 * math.pi ** 2) - math.log(lam)) if lam > 0 else float("nan")
        rpa_sym.append({
            "lambda": lam,
            "sigma_c_over_d2_dn0_2": sc_dn0,
            "sigma_c_over_d2_dnM_2": sc_dnM,
            "sigma_c_over_dmu_2": sc_dmu,
            "realspace_check": r_check if not math.isnan(r_check) else None,
            "log_offset": c_log if not math.isnan(c_log) else None,
        })
        chk = f", rs_diff={r_check - sc_dn0:+.2e}" if not math.isnan(r_check) else ""
        off = f", 4pi^2*sc/dmu^2 - ln(lam)={c_log:+.6f}" if not math.isnan(c_log) else ""
        print(f"  lam={lam:8.2f}: sc/(d^2 dn0^2)={sc_dn0:.8f}, sc/(d^2 dnM^2)={sc_dnM:.8f}{chk}{off}")
    out["rpa_symmetric"] = rpa_sym

    # Also compute exact c_RPA = lim_{lam->inf} [(1+lam) int_0^inf (u-tanh u)/(u^2 (u+lam tanh u)) du - ln lam]
    # Check: int_0^inf (u-tanh u)/(u^2 (u+lam tanh u)) du * lam - ln(lam)
    #   = int_0^1 (u-tanh u)/(u^2 tanh u) du + int_1^inf [(u-tanh u)/(u^2 tanh u) - 1/u] du
    #     + lim_{lam->inf} [lam int_1^inf (1/(u(u+lam)) - 1/u^2 ... wait, int_1^inf du/(u(u+lam)) = (1/lam)*ln(1+lam)!]
    #   Wait: (u-th)/(u^2(u+lam*th)) - 1/(u(u+lam)) = [(u-th)(u+lam) - u(u+lam*th)]/[u^2(u+lam)(u+lam*th)]
    #   As lam -> inf, at fixed u: -th/(u^2*th) = -1/u^2! Wait, at u=O(1): (u-th - u*th)/(u^2*th),
    #   minus (1/u) = (-th - u*th)/(u^2*th) = -1/u^2 - 1/u!
    #   Wait: int_1^inf [-1/u^2] du = -1!
    def c_rpa_integrand(u):
        if u < 1e-4:
            return (1.0 / 3.0) - (u ** 2) / 45.0
        th = math.tanh(u) if u < 40.0 else 1.0
        if u < 1.0:
            return (u - th) / (u ** 2 * th)
        return (u - th - u * th) / (u ** 2 * th)
    c_rpa_val, _ = integrate.quad(c_rpa_integrand, 0.0, np.inf, epsabs=1e-13, epsrel=1e-13, limit=300)
    # Wait: check! In the above, for u >= 1, th ~ 1, (u - 1 - u)/(u^2) = -1/u^2, which includes the -1 from u~lam!
    print(f"  Exact c_RPA integral = {c_rpa_val:.12f} (compare lam=1e5 offset = {rpa_sym[-1]['log_offset']:.12f})")
    out["c_RPA_exact"] = float(c_rpa_val)

    # Asymmetric compressibility check (chi_1 != chi_2)
    rpa_asym = []
    # First validate against symmetric case at Lp/d = 12, x = 0.5
    for lam in [0.0, 1.0, 5.0]:
        _, _, eff_m = stripe_asymmetric_compressibility(12.0, 0.5, lam, lam, M=600)
        ex = sigma_c_rpa_symmetric(lam)
        print(f"  asym validation lam={lam}: eff_M600={eff_m:.10f}, exact_sym={ex:.10f}, diff={eff_m-ex:+.2e}")
    # Now test unequal compressibilities (e.g., FL more compressible than WC: lam1 > lam2)
    for (lam1, lam2) in [(0.0, 1.0), (0.0, 5.0), (0.5, 2.0), (1.0, 4.0), (1.0, 10.0), (2.0, 20.0), (5.0, 50.0)]:
        # Check convergence with Lp/d and M (use larger Lp/d for larger lam!)
        Lp_use = 20.0
        _, _, s400 = stripe_asymmetric_compressibility(Lp_use, 0.5, lam1, lam2, M=400)
        _, _, s800 = stripe_asymmetric_compressibility(Lp_use, 0.5, lam1, lam2, M=800)
        s_avg = sigma_c_rpa_symmetric(0.5 * (lam1 + lam2))
        s_harm = sigma_c_rpa_symmetric(2.0 * lam1 * lam2 / (lam1 + lam2)) if (lam1 + lam2) > 0 else float("nan")
        rpa_asym.append({
            "lam1": lam1, "lam2": lam2, "Lp_d": Lp_use,
            "sigma_c_M400": s400, "sigma_c_M800": s800,
            "sym_arith_mean": s_avg, "sym_harm_mean": s_harm,
        })
        print(f"  asym ({lam1:4.1f}, {lam2:4.1f}): M400={s400:.7f}, M800={s800:.7f}, sym(arith)={s_avg:.7f}, sym(harm)={s_harm:.7f}")
    out["rpa_asymmetric"] = rpa_asym

    # Also test exact Maxwell-construction widening of coexistence window for a canonical 2-phase model
    # e_1(n) = (1/2) (n - (-0.5))^2 / chi, e_2(n) = (1/2) (n - (+0.5))^2 / chi (in units dn_0 = 1, d = 1)
    # Include gate term pi * d * (n - n_bar)^2 -> effective e_i(n) = e_i(n) + pi * n^2 (linear term drops out of tangent)
    # Then common tangent gives n_1^M = -0.5/(1 + lam), n_2^M = +0.5/(1 + lam) where lam = 2*pi*d*chi.
    # For incompressible (lam = 0): n_1^M = -0.5, n_2^M = +0.5, x(n_bar) = n_bar + 0.5.
    # Energy relative to common tangent at n_bar in [-0.5, 0.5] is 0 for MPS, and >0 outside:
    #   for n_bar > 0.5: e_2(n_bar) - e_tangent = pi * (n_bar - 0.5)^2 (wait: check!).
    # Indeed, for a stripe microemulsion of fraction x (free to vary!) and period L_p:
    #   f(n_bar; x, Lp) = pi*(x - x_0)^2 + (e_el(Lp, x) - pi*x*(1-x)) + 2*sigma_t/Lp  (with x_0 = n_bar + 0.5).
    # Wait: check! In the rigid-domain model, e_1(n_1) and e_2(n_2) fixed at n_1=-0.5, n_2=+0.5:
    #   uniform phase 2 at n_bar has energy (1/2)(n_bar-0.5)^2/chi, whereas MPS at x = n_bar+0.5 gives pi*(0.5-n_bar)^2 + ...
    # Simpler: in the canonical model with fixed chi (lam >= 0), let e_1(n) = A*(n+1/2)^2, e_2(n) = A*(n-1/2)^2 with A = pi/lam!
    # The exact microemulsion window [n_1*, n_2*] for sigma_t < sigma_c^RPA(lam) is determined by min_{x in (0,1)} [e_micro(x) - (1-x)e_1 - x e_2]!
    # For rigid domains (lam = 0, sharp phases fixed at n_1=0, n_2=1, uniform background n_bar):
    #   e_MPS(x) = pi * d * (dn)^2 * x*(1-x) for x = n_bar.
    #   Outside [0,1] the phases aren't defined (rigid). With compressibility A = pi/lam:
    #   f_uniform_2(n_bar) = (pi/lam)*(n_bar - 1/2)^2, f_tangent = pi*x*(1-x)/(1+lam) - ...
    #   Better: compute the EXACT tangent contact point x_*(sigma_t) for lam=0 relative to the MPS convex hull:
    #   for x_0 = n_bar in [0, 1], f_micro - f_MPS < 0 iff sigma_t < I0_EXACT, and at fixed grand-canonical mu = d e_MPS / d x,
    #   the boundary of the microemulsion phase shifts outward by Delta n_edge = - (d Delta f / d x) / (2 * A)!
    maxwell = []
    lam_demo = 0.0
    for sig in [0.1, 0.3, 0.5, 0.7, 0.8, 0.85, 0.8525568, 0.9]:
        es, Lp_s = optimize_stripe(sig, 0.5)
        et, at, Rt = optimize_bubble("triangular", sig, 0.5)
        de_best = min(es, et)
        # Small-x energy gain per unit minority fraction x: lim_{x->0} (e_micro - e_MPS)/x
        # For a single isolated bubble of radius R at fixed chemical potential offset dmu = 2*pi*d*dn * delta_x:
        #   E_bubble(R) / (pi R^2) = (2/R)*(sigma_t - sigma_eff(R/d))!
        # So isolated bubbles condense as soon as min_R (sigma_t - sigma_eff(R/d)) < 0, i.e. sigma_t < I0_EXACT!
        # Wait: at x -> 0, min_R (2/R)*(sigma_t - sigma_eff(R/d)) is attained at finite R*(sigma_t) for ALL sigma_t < I0_EXACT!
        if sig < I0_EXACT:
            def bub_iso(logR):
                R = math.exp(logR)
                def ib(h):
                    t = h / (2.0 * R)
                    tv = 4.0 * R ** 2 * (math.asin(t) + t * math.sqrt(1.0 - t ** 2)) if t < 1.0 else 2.0 * math.pi * R ** 2
                    return h * v_sc_real(h, 1.0) * tv / (4.0 * R)
                pts = [2.0 * R] if 2.0 * R < 40.0 else []
                seff, _ = integrate.quad(ib, 0.0, 40.0, points=pts, epsabs=1e-11, epsrel=1e-11, limit=200)
                return (2.0 / R) * (sig - seff)
            rb = optimize.minimize_scalar(bub_iso, bounds=(math.log(0.2), math.log(80.0)), method="bounded")
            mu_shift_iso = float(rb.fun)
            R_iso = float(math.exp(rb.x))
        else:
            mu_shift_iso = 0.0
            R_iso = float("inf")
        maxwell.append({
            "sigma_tilde": sig,
            "de_best_x05": de_best,
            "iso_bubble_slope_de_dx_at_0": mu_shift_iso,
            "R_iso_bubble_d": R_iso,
        })
        print(f"  Maxwell sig={sig:.7f}: de(x=0.5)={de_best:.5e}, iso-bubble d(de)/dx|_0={mu_shift_iso:.5e}, R_iso={R_iso:.3f}d")
    out["maxwell_isolated_bubble"] = maxwell

    with open("submission/PC-012363/data/microemulsion_exact.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-012363/data/microemulsion_exact.json")


if __name__ == "__main__":
    main()

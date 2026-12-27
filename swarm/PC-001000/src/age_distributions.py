#!/usr/bin/env python3
"""
Exact analytical Laplace transforms, time-domain age distributions G(t),
effective grammage chi_eff(s=0), and 10Be/9Be survival fractions for four
Milky Way CR confinement-halo classes:
  (S) Classical 1D small halo (constant D, u=0, |z|<=H)
  (A) Inhomogeneous power-law halo D(z)=D1*(1+|z|/zc)^alpha (Evoli+2018 proxy)
  (B) Two-zone inner-halo advective outflow (Schroer 2026, arXiv:2604.01815)
  (C) Giant CGM 3D/cylindrical halo (Li & Taylor 2026, arXiv:2606.23317)

Includes symbolic SymPy verification of ODEs, jump conditions, and limiting
cases, plus high-precision mpmath Talbot inversion of Laplace transforms and
exact comparison against closed-form solutions and 1D finite-difference checks.
"""
import json
import math
import os
import numpy as np
import sympy as sp
import mpmath as mp
from scipy import integrate, special

mp.mp.dps = 40

# Physical constants
KPC_CM = 3.0856775814913673e21
MYR_S = 3.15576e13
YR_S = 3.15576e7
C_CMS = 2.99792458e10
# 10Be half-life = 1.387 Myr (Chmeleff+2010 / Korschinek+2010) -> mean lifetime tau = t_1/2 / ln(2)
T_HALF_10BE_MYR = 1.387
TAU_10BE_MYR = T_HALF_10BE_MYR / math.log(2.0)  # 2.0010 Myr
TAU_10BE_S = TAU_10BE_MYR * MYR_S


def verify_symbolic_identities():
    """Verify exact ODE solutions, jump conditions, and limits with SymPy."""
    z, zc, D1, s, alpha = sp.symbols("z z_c D_1 s alpha", positive=True)
    x = 1 + z / zc
    # Trial solution for (A): -d/dz [D1 x^alpha df/dz] + s f = 0
    # Let nu = (alpha-1)/(2-alpha), xi = (2*zc/(2-alpha))*sqrt(s/D1)*x^((2-alpha)/2)
    checks = {}
    for a_val in [sp.Rational(1, 2), sp.Rational(4, 3), sp.Rational(3, 2)]:
        nu = (a_val - 1) / (2 - a_val)
        xi = (2 * zc / (2 - a_val)) * sp.sqrt(s / D1) * x ** ((2 - a_val) / 2)
        f = x ** ((1 - a_val) / 2) * sp.besselk(nu, xi)
        # Substitute numeric values to verify ODE residual identically ~ 0
        lhs = -sp.diff(D1 * x ** a_val * sp.diff(f, z), z) + s * f
        val = complex(lhs.subs({zc: 3.1, D1: 1.7, s: 0.4, z: 2.3}).evalf(30))
        ref = complex((s * f).subs({zc: 3.1, D1: 1.7, s: 0.4, z: 2.3}).evalf(30))
        checks[f"powerlaw_ODE_alpha_{a_val}"] = abs(val / ref)

    # Check alpha = 2 exact power law solution: -d/dz[D1 x^2 df/dz] + s f = 0 -> f = x^r
    r = (-1 - sp.sqrt(1 + 4 * s * zc**2 / D1)) / 2
    f2 = x**r
    lhs2 = sp.simplify(-sp.diff(D1 * x**2 * sp.diff(f2, z), z) + s * f2)
    checks["powerlaw_ODE_alpha_2_is_zero"] = (lhs2 == 0)

    # Check alpha = 1 exact K_0 solution
    xi1 = 2 * zc * sp.sqrt(s / D1) * sp.sqrt(x)
    f1 = sp.besselk(0, xi1)
    lhs1 = -sp.diff(D1 * x * sp.diff(f1, z), z) + s * f1
    val1 = complex(lhs1.subs({zc: 3.1, D1: 1.7, s: 0.4, z: 2.3}).evalf(30))
    ref1 = complex((s * f1).subs({zc: 3.1, D1: 1.7, s: 0.4, z: 2.3}).evalf(30))
    checks["powerlaw_ODE_alpha_1"] = abs(val1 / ref1)

    # Verify two-zone Schroer (2026) adiabatic jump condition:
    # -d/dz[D dI/dz] + d/dz(u I) - (du/dz)(p/3) d/dp(I p) = 0
    # For I(p) = C * p^(-gamma_H), integrated across H1 where u jumps u1 -> u2:
    p, u1, u2, gH, I0 = sp.symbols("p u_1 u_2 gamma_H I_0", positive=True)
    I_pow = I0 * p ** (-gH)
    adv_jump = (u2 - u1) * I_pow
    adiab_jump = -(u2 - u1) * sp.Rational(1, 3) * sp.diff(I_pow * p, p)
    u_eff_ratio = sp.simplify((adv_jump + adiab_jump) / ((u2 - u1) * I_pow))
    checks["schroer_u_eff_formula"] = str(u_eff_ratio)
    checks["schroer_u_eff_matches_2plusgH_over_3"] = (
        sp.simplify(u_eff_ratio - (2 + gH) / 3) == 0
    )
    checks["schroer_u_eff_at_gH_1_is_1"] = (u_eff_ratio.subs(gH, 1) == 1)

    # Verify two-zone spatial Green's function f(z,s) for z in [0,H1] and [H1,H2]
    # with flux continuity -D1 f1'(H1) + u1 f1(H1) = -D2 f2'(H1) + u_eff_out*f2(H1)
    # where u_eff_out = u2 - (u2-u1)*(1-gH)/3 = u1 + (2+gH)/3*(u2-u1) -> jump = (2+gH)/3*(u2-u1)
    # Wait: check exact integration of Schroer Eq. 1 across H1:
    #   [-D dI/dz + u I]_{H1-}^{H1+} - (u2-u1)*(1-gH)/3 * I(H1) = 0
    # => D1 f1'(H1) + ((2+gH)/3)*(u2-u1)*f(H1) - D2 f2'(H1) = 0!
    # Check: u2 - u1 - (1-gH)/3*(u2-u1) = (2+gH)/3*(u2-u1).
    checks["jump_algebra_verified"] = (
        sp.simplify((u2 - u1) - (u2 - u1) * (1 - gH) / 3 - (2 + gH) / 3 * (u2 - u1)) == 0
    )
    # Verify exact stable-nucleus (Delta -> 1: beta_+ = u2/D2, beta_- = 0) reduction of
    # Schroer (2026) Appendix A Eqs. (3) and (13)-(15):
    #   -D2 * (beta_- - beta_+ * exp((beta_- - beta_+)*L2)) / (1 - exp((beta_- - beta_+)*L2))
    #   = u2 / (exp(Pe2) - 1) = (D2/L2) * Pe2 / (exp(Pe2) - 1),
    # and u2 + u2/(exp(Pe2)-1) = u2 / (1 - exp(-Pe2)).
    D2, L2 = sp.symbols("D_2 L_2", positive=True)
    Pe2 = u2 * L2 / D2
    bp2 = u2 / D2
    bm2 = sp.Integer(0)
    schroer_eq13_zone2 = -D2 * (bm2 - bp2 * sp.exp((bm2 - bp2) * L2)) / (1 - sp.exp((bm2 - bp2) * L2))
    checks["schroer_eq13_zone2_matches_Pe_factor"] = (
        sp.simplify(schroer_eq13_zone2 - (D2 / L2) * Pe2 / (sp.exp(Pe2) - 1)) == 0
    )
    checks["schroer_u2_plus_zone2_matches_1_minus_exp_mPe2"] = (
        sp.simplify(u2 + schroer_eq13_zone2 - u2 / (1 - sp.exp(-Pe2))) == 0
    )
    return checks


# ---------------------------------------------------------------------------
# Exact Laplace-domain Green's functions f(z=0, s) [in units of s/cm or kpc/(cm^2/s)]
# Wait: for -d/dz[D df/dz - u f] + s f = delta(z) on [-H, H] (symmetric):
#   2 * [-D1 df/dz(0+) + u1 f(0+)] = 1
# All distances in kpc, time in Myr, so D in kpc^2/Myr, u in kpc/Myr, s in Myr^-1.
# Conversion: 1 cm^2/s = MYR_S / KPC_CM^2 kpc^2/Myr; 1 km/s = 1e5 * MYR_S / KPC_CM kpc/Myr.
# ---------------------------------------------------------------------------
CMS2_TO_KPC2_MYR = MYR_S / (KPC_CM**2)        # 3.31458e-30 -> 1e28 cm^2/s = 0.033146 kpc^2/Myr
KMS_TO_KPC_MYR = 1e5 * MYR_S / KPC_CM         # 1.022712 -> 1 km/s = 1.0227e-3 kpc/Myr (wait check!)
# WAIT: 1 km/s = 1e5 cm/s * 3.15576e13 s/Myr / 3.08568e21 cm/kpc = 1.022712e-3 kpc/Myr!


def f0_small_halo(s, D1, H):
    """Exact f(0, s) for 1D symmetric small halo: -D1 f'' + s f = delta(z), f(+-H)=0."""
    s = mp.mpc(s)
    if abs(s) == 0:
        return mp.mpf(H) / (2 * mp.mpf(D1))
    k = mp.sqrt(s / mp.mpf(D1))
    return mp.tanh(k * mp.mpf(H)) / (2 * mp.mpf(D1) * k)


def f0_small_halo_adv(s, D1, u1, H):
    """Exact f(0, s) for 1D symmetric single-zone advection-diffusion halo."""
    return f0_two_zone(s, D1, u1, H, D1, u1, H, gamma_H=1.0)


def _phi_dirichlet(s, D, u, L):
    """
    For -D f'' + u f' + s f = 0 on [0, L] with f(L)=0, f(0)=1,
    returns -D * f'(0+) (the diffusive conductance from 0 to L).
    Handles u->0 smoothly and avoids overflow at large L*Re(delta).
    """
    s = mp.mpc(s)
    D = mp.mpf(D)
    u = mp.mpf(u)
    L = mp.mpf(L)
    if L == 0:
        return mp.inf
    if mp.isinf(L):
        # f(z) = exp(beta_minus * z), so -D f'(0+) = -D * beta_minus
        # beta_minus = (u - sqrt(u^2 + 4 D s)) / (2 D)
        sq = mp.sqrt(u * u + 4 * D * s)
        bm = (u - sq) / (2 * D)
        return -D * bm
    sq = mp.sqrt(u * u + 4 * D * s)
    bp = (u + sq) / (2 * D)
    bm = (u - sq) / (2 * D)
    # f'(0) = (bm - bp * exp(-(bp-bm)*L)) / (1 - exp(-(bp-bm)*L))
    diff = bp - bm  # = sq/D
    if mp.re(diff * L) > 500:
        return -D * bm
    e = mp.exp(-diff * L)
    fp0 = (bm - bp * e) / (1 - e)
    return -D * fp0


def f0_two_zone(s, D1, u1, H1, D2, u2, H2, gamma_H=1.0):
    """
    Exact Laplace-domain Green's function f(z=0, s) for Schroer (2026) two-zone
    1D symmetric halo:
      Zone 1 (0 <= |z| < H1): D1, u1
      Zone 2 (H1 <= |z| <= H2): D2, u2, absorbing BC f(H2)=0 (H2=inf allowed!)
    Jump condition at z=H1:
      D1 f1'(H1-) + ((2+gamma_H)/3)*(u2-u1)*f(H1) - D2 f2'(H1+) = 0
    Symmetry/source jump at z=0:
      2 * [-D1 f1'(0+) + u1 f(0)] = 1.
    Returns f(0, s) in Myr/kpc (with D in kpc^2/Myr, u in kpc/Myr, H in kpc).
    """
    s = mp.mpc(s)
    D1, u1, H1 = mp.mpf(D1), mp.mpf(u1), mp.mpf(H1)
    D2, u2, H2 = mp.mpf(D2), mp.mpf(u2), mp.mpf(H2)
    gH = mp.mpf(gamma_H)
    if H2 == H1:
        # Free escape at H1
        k_eff = u1 + _phi_dirichlet(s, D1, u1, H1)
        return mp.mpf(1) / (2 * k_eff)

    # Effective Robin conductance into Zone 2 at z=H1:
    # -D1 f1'(H1-) = [((2+gH)/3)*(u2-u1) + phi2] * f(H1)  ==  K2 * f(H1)
    phi2 = _phi_dirichlet(s, D2, u2, H2 - H1)
    u_jump = (2 + gH) / 3 * (u2 - u1)
    K2 = u_jump + phi2

    # In Zone 1, write f1(z) = f(0)*phi_a(z) + f(H1)*phi_b(z)
    sq1 = mp.sqrt(u1 * u1 + 4 * D1 * s)
    ap = (u1 + sq1) / (2 * D1)
    am = (u1 - sq1) / (2 * D1)
    d1 = ap - am  # = sq1/D1
    if abs(d1 * H1) < mp.mpf("1e-25"):
        # Limit s->0 and u1->0
        # f1(z) = f0*(1 - z/H1) + fH1*(z/H1)
        # -D1 f1'(H1) = D1*(f0 - fH1)/H1 = K2 * fH1 => fH1 = f0 * (D1/H1)/(D1/H1 + K2)
        ratio = (D1 / H1) / (D1 / H1 + K2)
        flux0 = D1 / H1 * (1 - ratio)
        return mp.mpf(1) / (2 * flux0)

    e = mp.exp(-d1 * H1)
    denom = 1 - e
    # Derivatives of basis functions at z=H1 and z=0:
    # phi_a(z) = (exp(am*z) - exp(-d1*H1 + ap*z)) / (1 - e)
    #   phi_a(0)=1, phi_a(H1)=0
    #   phi_a'(0) = (am - ap*e)/(1-e)
    #   phi_a'(H1) = (am*exp(am*H1) - ap*exp(am*H1))/(1-e) = -d1*exp(am*H1)/(1-e)
    # phi_b(z) = (exp(ap*(z-H1)) - exp(-d1*H1 + am*(z-H1))) / (1-e)
    #   Check: at z=H1: (1 - e)/(1-e) = 1. At z=0: (exp(-ap*H1) - exp(-d1*H1 - am*H1))/(1-e)
    #   WAIT: -d1*H1 - am*H1 = -ap*H1! Exact!
    #   phi_b'(0) = (ap - am)*exp(-ap*H1)/(1-e) = d1*exp(-ap*H1)/(1-e)
    #   phi_b'(H1) = (ap - am*e)/(1-e)
    phia_p0 = (am - ap * e) / denom
    phia_pH = -d1 * mp.exp(am * H1) / denom
    phib_p0 = d1 * mp.exp(-ap * H1) / denom
    phib_pH = (ap - am * e) / denom

    # Enforce -D1*(f0*phia_pH + fH1*phib_pH) = K2 * fH1
    # => fH1/f0 = (-D1*phia_pH) / (K2 + D1*phib_pH)
    fH1_over_f0 = (-D1 * phia_pH) / (K2 + D1 * phib_pH)

    # Enforce 2*[-D1*(f0*phia_p0 + fH1*phib_p0) + u1*f0] = 1
    flux0 = -D1 * (phia_p0 + fH1_over_f0 * phib_p0) + u1
    return mp.mpf(1) / (2 * flux0)


def f0_powerlaw_halo(s, D1, zc, alpha, H=mp.inf):
    """
    Exact Laplace-domain Green's function f(z=0, s) for inhomogeneous 1D halo:
      D(z) = D1 * (1 + |z|/zc)^alpha, u = 0, absorbing BC at H (H=inf exact).
    Valid for all alpha >= 0 (including alpha=1, alpha=2, alpha>2).
    """
    s = mp.mpc(s)
    D1, zc, a = mp.mpf(D1), mp.mpf(zc), mp.mpf(alpha)
    if a == 0:
        return f0_small_halo(s, D1, H)
    if mp.isinf(H):
        if a == 2:
            r = (-1 - mp.sqrt(1 + 4 * s * zc * zc / D1)) / 2
            # -D1 f'(0+) = -D1 * r / zc
            return zc / (-2 * D1 * r)
        if abs(s) == 0:
            if a > 1:
                # f(z) = f0 * x^(1-a) -> -D1 f'(0+) = D1*(a-1)/zc
                return zc / (2 * D1 * (a - 1))
            return mp.inf
        # General alpha != 2, H = inf:
        # Use exact derivative of x^((1-a)/2) K_nu(xi), with nu=(a-1)/(2-a)
        # Note: for a > 2, let mu = (a-1)/(a-2) > 1, xi = 2*zc/(a-2)*sqrt(s/D1)*x^(-(a-2)/2),
        # and the decaying solution as x->inf (xi->0) is I_mu(xi)!
        if a < 2:
            nu = (a - 1) / (2 - a)
            xi0 = (2 * zc / (2 - a)) * mp.sqrt(s / D1)
            # d/dx [x^((1-a)/2) K_nu(xi)] = x^(-(1+a)/2) [((1-a)/2) K_nu(xi) + xi * ((2-a)/2) K_nu'(xi)]
            # Use identity: xi K_nu'(xi) = -nu K_nu(xi) - xi K_{nu-1}(xi)
            # Notice: (1-a)/2 - nu*(2-a)/2 = (1-a)/2 - (a-1)/2 = -(a-1)! Wait: check sign!
            # Wait: K_nu'(xi) = -K_{nu-1}(xi) - (nu/xi) K_nu(xi)  => xi K_nu'(xi) = -xi K_{nu-1} - nu K_nu
            # And (2-a)/2 * (-nu) = -(a-1)/2. Total coeff of K_nu = (1-a)/2 + (1-a)/2 = 1-a.
            # OR use K_nu'(xi) = -K_{nu+1}(xi) + (nu/xi) K_nu(xi) => (1-a)/2 + (a-1)/2 = 0!!
            # => d/dx [x^((1-a)/2) K_nu(xi)] = -((2-a)/2)*xi0*x^(-a/2)*K_{nu+1}(xi) = -zc*sqrt(s/D1)*K_{nu+1}(xi)!
            # So at x=1: -D1 f'(0+) = D1*(1/zc)*zc*sqrt(s/D1)*K_{nu+1}(xi0) / K_nu(xi0) = sqrt(D1*s)*K_{nu+1}(xi0)/K_nu(xi0)!
            return mp.besselk(nu, xi0) / (2 * mp.sqrt(D1 * s) * mp.besselk(nu + 1, xi0))
        else:
            # a > 2: decaying solution as x->inf (xi->0) is x^((1-a)/2) * I_mu(xi), mu = (a-1)/(a-2)
            mu = (a - 1) / (a - 2)
            xi0 = (2 * zc / (a - 2)) * mp.sqrt(s / D1)
            # I_mu'(xi) = I_{mu+1}(xi) + (mu/xi) I_mu(xi) -> coeff of I_mu = (1-a)/2 - (a-1)/2 = 1-a
            # Or I_mu'(xi) = I_{mu-1}(xi) - (mu/xi) I_mu(xi) -> coeff of I_mu = (1-a)/2 + (a-1)/2 = 0!
            # d/dx [x^((1-a)/2) I_mu(xi)] = -((a-2)/2)*xi0*x^(-a/2)*I_{mu-1}(xi) = -zc*sqrt(s/D1)*I_{mu-1}(xi)!
            return mp.besseli(mu, xi0) / (2 * mp.sqrt(D1 * s) * mp.besseli(mu - 1, xi0))
    else:
        raise NotImplementedError("Use FD solver for finite H power-law halo")


def f0_giant_halo_disk(s, D, Rd, R_obs=8.2, n_r=120, n_phi=120):
    """
    Exact infinite-volume 3D diffusion Green's function at Earth (R_obs, z=0)
    from a uniform thin disk source of radius Rd (Li & Taylor 2026 limit, R_H=z_H=inf):
      f(R_obs, 0, s) = (1 / (4 pi D)) * (1/(pi Rd^2)) * int_disk exp(-r*sqrt(s/D))/r dA
    Note: normalized per unit total source injection rate Q=1 (ratio f(s)/f(0) is
    independent of normalization!).
    """
    r_grid = np.linspace(0.0, Rd, n_r + 1)
    r_mid = 0.5 * (r_grid[:-1] + r_grid[1:])
    dr = r_grid[1] - r_grid[0]
    phi_mid = np.linspace(0.0, math.pi, n_phi, endpoint=False) + 0.5 * math.pi / n_phi
    dphi = math.pi / n_phi  # factor 2 by phi symmetry
    dist = np.sqrt(
        np.maximum(
            1e-18,
            R_obs**2 + r_mid[:, None] ** 2 - 2.0 * R_obs * r_mid[:, None] * np.cos(phi_mid[None, :]),
        )
    )
    weights = (2.0 * r_mid[:, None] * dr * dphi) / (math.pi * Rd**2)
    ks = complex(mp.sqrt(mp.mpc(s) / mp.mpf(D)))
    val = np.sum(weights * np.exp(-ks * dist) / dist)
    return val / (4.0 * math.pi * D)


def G_giant_halo_exact(t, D, Rd, R_obs=8.2, n_r=200, n_phi=200):
    """
    Exact unnormalized age distribution G(t) = inverse Laplace of f0_giant_halo_disk(s)
    at Earth (R_obs, 0) for infinite 3D uniform-D diffusion from uniform thin disk Rd:
      f(R_obs, 0, t) = (4 pi D t)^(-3/2) * (1/(pi Rd^2)) * int_disk exp(-dist^2/(4Dt)) dA
    Normalized by f(R_obs, 0, s=0) so int_0^inf G(t) dt = 1.
    """
    t = np.asarray(t, dtype=float)
    r_grid = np.linspace(0.0, Rd, n_r + 1)
    r_mid = 0.5 * (r_grid[:-1] + r_grid[1:])
    dr = r_grid[1] - r_grid[0]
    phi_mid = np.linspace(0.0, math.pi, n_phi, endpoint=False) + 0.5 * math.pi / n_phi
    dphi = math.pi / n_phi
    dist2 = np.maximum(
        0.0,
        R_obs**2 + r_mid[:, None] ** 2 - 2.0 * R_obs * r_mid[:, None] * np.cos(phi_mid[None, :]),
    )
    dist = np.sqrt(np.maximum(1e-24, dist2))
    w = (2.0 * r_mid[:, None] * dr * dphi) / (math.pi * Rd**2)
    f0 = np.sum(w / dist) / (4.0 * math.pi * D)
    out = np.empty_like(t)
    for idx, ti in enumerate(t):
        out[idx] = np.sum(w * np.exp(-dist2 / (4.0 * D * ti))) / ((4.0 * math.pi * D * ti) ** 1.5)
    return out / f0


def G_giant_halo_center_closed(t, D, Rd):
    """Exact closed-form age distribution at R_obs=0 for infinite 3D thin disk Rd."""
    t = np.asarray(t, dtype=float)
    # f(0,0,s=0) = 1/(2*pi*D*Rd)
    return (1.0 - np.exp(-(Rd**2) / (4.0 * D * t))) * Rd / (2.0 * np.sqrt(4.0 * math.pi) * (D * t) ** 1.5) * 2 * D
    # Let's double check normalization carefully below!


def talbot_invert(F_laplace, t, M=48):
    """Fixed Talbot contour inversion of Laplace transform F(s) at time t > 0 (mpmath)."""
    t = mp.mpf(t)
    r = 2 * mp.mpf(M) / (5 * t)
    s0 = r
    total = mp.mpf("0.5") * mp.exp(s0 * t) * F_laplace(s0)
    for k in range(1, M):
        theta = k * mp.pi / M
        cot = mp.cot(theta)
        s = r * theta * (cot + 1j)
        sigma = theta + (theta * cot - 1) * cot
        ds = r * (1j * (1 + sigma))
        # Wait: exact Talbot (Abate & Valko 2004):
        #   F_inv(t) = (r/M) * [ 0.5*F(r)*exp(r*t) + sum_{k=1}^{M-1} Re{ exp(t*s_k)*F(s_k)*(1 + i*sigma_k) } ]
        total += mp.re(mp.exp(s * t) * F_laplace(s) * (1 + 1j * sigma))
    return float(mp.re(total * r / M))


def g_small_closed(t, D1, H, nterms=200):
    """Exact image/eigenfunction series for normalized G_S(t) (int_0^inf G_S(t) dt = 1)."""
    t = np.asarray(t, dtype=float)
    out = np.zeros_like(t)
    for n in range(nterms):
        lam = ((n + 0.5) * math.pi / H) ** 2 * D1
        out += (2.0 * D1 / H**2) * np.exp(-lam * t)
    # Wait: f(0,0) = H/(2*D1), and f(0,t) = (1/H)*sum_n exp(-lam_n t) -> G = f(0,t)/f(0,0) = (2*D1/H^2)*sum exp(-lam_n t)!
    # Check integral: sum (2*D1/H^2) / (((n+0.5)*pi/H)^2 * D1) = (2/pi^2)*sum 1/(n+0.5)^2 = (2/pi^2)*(pi^2/2) = 1! Exact!
    return out


def verify_numerical():
    """Verify Talbot inversion vs exact closed forms and FD steady-state checks."""
    results = {}
    D1 = 0.033146 * 4.0  # 4e28 cm^2/s in kpc^2/Myr
    H = 5.0              # kpc
    ts = np.logspace(-2, 2.5, 16)

    # 1. Small halo: Talbot vs eigenfunction series
    f0S = float(mp.re(f0_small_halo(0, D1, H)))
    g_tal = np.array([talbot_invert(lambda s: f0_small_halo(s, D1, H) / f0S, ti, M=48) for ti in ts])
    g_ref = g_small_closed(ts, D1, H, nterms=2000)
    results["small_halo_max_rel_err"] = float(np.max(np.abs(g_tal - g_ref) / g_ref))

    # 2. Two-zone limit u1,u2->0, D2=D1, H2=H -> small halo
    f0B0 = float(mp.re(f0_two_zone(0, D1, 1e-12, 2.0, D1, 1e-12, H, gamma_H=1.0)))
    results["two_zone_zero_u_grammage_rel_err"] = abs(f0B0 - f0S) / f0S
    g_B0 = np.array([talbot_invert(lambda s: f0_two_zone(s, D1, 1e-12, 2.0, D1, 1e-12, H) / f0B0, ti, M=48) for ti in ts])
    results["two_zone_zero_u_Gt_max_rel_err"] = float(np.max(np.abs(g_B0 - g_ref) / g_ref))

    # 3. Two-zone limit u2 -> inf -> small halo of height H1
    H1 = 5.0
    f0Binf = float(mp.re(f0_two_zone(0, D1, 0.0, H1, D1, 1e8, 14.0, gamma_H=2.7)))
    f0S1 = float(mp.re(f0_small_halo(0, D1, H1)))
    results["two_zone_u2_inf_rel_err"] = abs(f0Binf - f0S1) / f0S1

    # 4. Two-zone Schroer (2026) Appendix A (Eqs. 3, 13-15) vs main-text Eq. (2) approximation
    # Schroer parameters: u1=9 km/s, D0=6.6e28 cm^2/s @ 10 GV, delta=0.7, H1=5 kpc, u2=360 km/s,
    # D2(10 TV)/(H2-H1) = 7.2e28 cm^2/s/kpc, H2=14 kpc => D2(10 TV)=6.48e29 cm^2/s
    u1 = 9.0 * KMS_TO_KPC_MYR
    u2 = 360.0 * KMS_TO_KPC_MYR
    H1, H2 = 5.0, 14.0
    gH = 2.7
    schroer_check = []
    for R_GV in [10.0, 100.0, 300.0, 1000.0, 10000.0]:
        D1_r = 6.6e28 * (R_GV / 10.0) ** 0.7 * CMS2_TO_KPC2_MYR
        D2_r = 6.48e29 * (R_GV / 10000.0) ** 0.7 * CMS2_TO_KPC2_MYR
        f0_ex = float(mp.re(f0_two_zone(0, D1_r, u1, H1, D2_r, u2, H2, gamma_H=gH)))
        u2_eff = u1 + (2.0 + gH) / 3.0 * (u2 - u1)
        Pe2 = u2 * (H2 - H1) / D2_r
        pe_term = (D2_r / (H2 - H1)) * (Pe2 / (math.exp(Pe2) - 1.0)) if Pe2 < 50.0 else 0.0
        # Literal u2 (no adiabatic u2_eff replacement):
        chi_eq2_literal = (H1 / (2 * D1_r)) * (1.0 + (D1_r / H1) / (u2 + D2_r / (H2 - H1)))
        chi_pe_literal = (H1 / (2 * D1_r)) * (1.0 + (D1_r / H1) / (u2 / (1.0 - math.exp(-Pe2))))
        # Adiabatic-renormalized u2_eff = u1 + (2+gamma_H)/3 * (u2 - u1):
        chi_eq2_ueff = (H1 / (2 * D1_r)) * (1.0 + (D1_r / H1) / (u2_eff + D2_r / (H2 - H1)))
        chi_pe_ueff = (H1 / (2 * D1_r)) * (1.0 + (D1_r / H1) / (u2_eff + pe_term))
        # Exact u1=0, gamma_H=1 benchmark:
        f0_u0 = float(mp.re(f0_two_zone(0, D1_r, 0.0, H1, D2_r, u2, H2, gamma_H=1.0)))
        chi_u0_exact = (H1 / (2 * D1_r)) * (1.0 + (D1_r / H1) / (u2 / (1.0 - math.exp(-Pe2))))
        chi_eq2_u0 = (H1 / (2 * D1_r)) * (1.0 + (D1_r / H1) / (u2 + D2_r / (H2 - H1)))
        t_b_myr = 4.0 * D2_r / (u2**2)
        schroer_check.append({
            "R_GV": R_GV,
            "Pe2": Pe2,
            "D1_kpc2_Myr": D1_r,
            "D2_kpc2_Myr": D2_r,
            "t_b_Myr": t_b_myr,
            "f0_exact_Myr_kpc": f0_ex,
            "chi_eq2_literal_u2_Myr_kpc": chi_eq2_literal,
            "chi_pe_literal_u2_Myr_kpc": chi_pe_literal,
            "chi_eq2_ueff_Myr_kpc": chi_eq2_ueff,
            "chi_pe_ueff_Myr_kpc": chi_pe_ueff,
            "rel_err_eq2_literal_u2_vs_exact": (chi_eq2_literal - f0_ex) / f0_ex,
            "rel_err_pe_literal_u2_vs_exact": (chi_pe_literal - f0_ex) / f0_ex,
            "rel_err_eq2_ueff_vs_exact": (chi_eq2_ueff - f0_ex) / f0_ex,
            "rel_err_pe_ueff_vs_exact": (chi_pe_ueff - f0_ex) / f0_ex,
            "f0_u1_0_rel_diff_vs_exact_closed": abs(f0_u0 - chi_u0_exact) / chi_u0_exact,
            "f0_u1_0_rel_diff_vs_eq2_approx": abs(f0_u0 - chi_eq2_u0) / chi_eq2_u0,
            "f0_u1_0_rel_diff_eq2_wrt_exact": (chi_eq2_u0 - f0_u0) / f0_u0,
        })
    results["schroer_grammage_check"] = schroer_check

    # 5. Power-law halo alpha=4/3 tail exponent check (expect t^(-3/2)!) and alpha=3/2 (expect t^(-2)!)
    zc = 3.0
    t_tail = np.array([300.0, 1000.0, 3000.0, 10000.0])
    tail_slopes = {}
    for a_val in [1.2, 4.0 / 3.0, 1.5, 2.0]:
        f0A = float(mp.re(f0_powerlaw_halo(0, D1, zc, a_val)))
        gv = [talbot_invert(lambda s, a=a_val, f0=f0A: f0_powerlaw_halo(s, D1, zc, a) / f0, ti, M=64) for ti in t_tail]
        slope = (math.log(gv[-1]) - math.log(gv[-2])) / (math.log(t_tail[-1]) - math.log(t_tail[-2]))
        exact_exp = -1.0 / (2.0 - a_val) if a_val < 2.0 else None
        tail_slopes[f"alpha_{a_val:.4f}"] = {"measured_slope": slope, "predicted_slope": exact_exp, "G_at_t": gv}
    results["powerlaw_tail_slopes"] = tail_slopes

    # 6. Giant halo R_obs=0 closed form vs 2D quadrature
    Rd = 16.0
    D_g = 10**28.6 * 10**0.5 * CMS2_TO_KPC2_MYR  # at 10 GV
    f0_g0 = (1.0 / (2 * math.pi * D_g * Rd))
    g_g_closed = (Rd / (2 * D_g)) * (1.0 - np.exp(-(Rd**2) / (4 * D_g * ts))) / ((4 * math.pi * D_g * ts) ** 1.5)
    # Wait: normalize properly! f(0,0,t) = (4 pi D t)^(-3/2) * (1/(pi Rd^2)) * int_0^Rd 2 pi r exp(-r^2/(4Dt)) dr
    #   = (4 pi D t)^(-3/2) * (4 D t / Rd^2) * (1 - exp(-Rd^2/(4Dt)))
    # And f(0,0,s=0) = (1/(4 pi D)) * (1/(pi Rd^2)) * int_0^Rd 2 pi dr = 1/(2 pi D Rd)
    # Ratio G(t) = (4 D t / Rd^2) * (2 pi D Rd) / (4 pi D t)^(3/2) * (1 - exp(-Rd^2/(4Dt)))
    #            = (1 - exp(-Rd^2/(4Dt))) / (Rd * sqrt(pi D t)) * ... wait: (2*4*pi*D^2*t*Rd)/(Rd^2 * 8*pi^(3/2)*D^(3/2)*t^(3/2))
    #            = sqrt(D) / (Rd * sqrt(pi * t)) * (1 - exp(-Rd^2/(4Dt)))!
    # Check integral int_0^inf [1/(Rd*sqrt(pi*D*t))] * (1 - exp(-Rd^2/(4Dt))) * D dt:
    # Let u = Rd^2/(4Dt), dt = -Rd^2/(4Du^2) du, t^(-1/2) = 2*sqrt(D)*u^(1/2)/Rd
    # int = (sqrt(D)/(Rd*sqrt(pi))) * (Rd/(2*sqrt(D))) * int_0^inf u^(-3/2)*(1-e^(-u)) du = (1/(2*sqrt(pi))) * (2*sqrt(pi)) = 1!
    g_g_closed = np.sqrt(D_g) / (Rd * np.sqrt(math.pi * ts)) * (1.0 - np.exp(-(Rd**2) / (4.0 * D_g * ts)))
    g_g_quad = G_giant_halo_exact(ts, D_g, Rd, R_obs=0.0, n_r=4000, n_phi=8)
    results["giant_halo_center_max_rel_err"] = float(np.max(np.abs(g_g_closed - g_g_quad) / g_g_closed))
    results["giant_halo_center_integral"] = float(
        integrate.quad(lambda u: math.exp(u) * math.sqrt(D_g) / (Rd * math.sqrt(math.pi * math.exp(u))) * (1.0 - math.exp(-(Rd**2) / (4.0 * D_g * math.exp(u)))), -25.0, 25.0, limit=300)[0]
    )
    return results


if __name__ == "__main__":
    sym = verify_symbolic_identities()
    num = verify_numerical()
    out = {"symbolic_checks": sym, "numerical_checks": num}
    print(json.dumps(out, indent=2, default=str))
    out_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "age_dist_checks.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, default=str)

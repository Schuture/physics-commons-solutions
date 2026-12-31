#!/usr/bin/env python3
"""
Part I: 2+1D Landau-level large-N field theory of a bidirectional charge-2e
pair-density wave (PDW) in a perpendicular magnetic field B.

Computes and verifies:
  1. Exact Hurwitz-zeta & Schwinger proper-time renormalization of the 2+1D
     bosonic tadpole, axial 2P-CDW bubble, charge-4e pairing bubble, diagonal
     (Px +- Py) MDW/CDW bubble, and CDW stiffness c_CDW(B), with full
     convergence tables against explicit finite-N_LL Landau-level sums and
     analytical B -> 0 and LLL limiting checks.
  2. Exact anisotropic charge-4e LLL eigenvalue (rank-2 separable Landau-gauge
     proof) and exact all-LL particle-hole asymmetry kappa / Landau-damping
     gamma bounds separating vestigial 2P-CDW from charge-4e SC and 2e PDW
     condensation (including pure-CDW light-branch closing kappa_2e^CDW(B) at
     gamma = 0 and logarithmic stabilization for gamma > 0).
  3. Self-consistent large-N pure-2P-CDW baseline across B = 0..60 T for
     underdoped YBCO parameters (Models A, B, C) together with exact field-
     dependent symmetric-state and CDW-saddle linearized charge-4e bounds.
  4. Self-consistent coupled (2P-CDW sigma, charge-4e Abrikosov vortex-lattice
     Delta_4e) large-N free-energy minimization across Model B (B = 5..60 T,
     g_4e/g_cdw in [0.01, 1.50]), comparing rigid triangular/square vortex
     lattices, the flat-band (melted vortex-liquid) limit, and a first-shell
     spatially inhomogeneous (m^2(r), sigma(r)) check at B = 20 T, mapping pure
     2P-CDW, purely vestigial CDW+4e coexistence (rho_2e = 0), and secondary
     2e-PDW condensation (rho_2e > 0).
"""
import json
import math
import os
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize
from scipy.special import eval_hermite, gammaln
import mpmath as mp

# Physical constants
HBAR = 1.054571817e-34   # J s
E_CHG = 1.602176634e-19  # C
MEV_TO_J = 1e-3 * E_CHG
KB_MEV = 0.08617333262   # meV / K
A0_YBCO = 3.85e-10       # m (average in-plane lattice spacing of YBCO)


# =============================================================================
# 1. Exact All-Landau-Level Integrals (dimensionless units v_b = hbar = 1)
# =============================================================================

def tadpole_ren_exact(M0, wB):
    """Exact dim-reg / Hurwitz-zeta renormalized 2+1D tadpole at T=0 (vb=1)."""
    a = M0**2 / (2.0 * wB**2)
    return (wB / (4.0 * np.pi * np.sqrt(2.0))) * float(mp.zeta(0.5, a))


def pi_cdw_exact(M0, wB):
    """Exact all-LL neutral 2P-CDW (and nematic) bubble at q=0, T=0 (vb=1)."""
    a = M0**2 / (2.0 * wB**2)
    return float(mp.zeta(1.5, a)) / (16.0 * np.pi * np.sqrt(2.0) * wB)


def pi_cdw_finite_N(M0, wB, N_LL):
    """Direct sum over lowest N_LL Landau levels (n=0..N_LL-1) for Pi_CDW(0)."""
    ns = np.arange(N_LL, dtype=np.float64)
    En = np.sqrt(M0**2 + 2.0 * ns * wB**2)
    return (wB**2 / (8.0 * np.pi)) * np.sum(1.0 / (En**3))


def tadpole_finite_N(M0, wB, N_LL):
    """Direct sum with UV subtraction -2*sqrt(N_LL) for renormalized tadpole."""
    ns = np.arange(N_LL, dtype=np.float64)
    a = M0**2 / (2.0 * wB**2)
    return (wB / (4.0 * np.pi * np.sqrt(2.0))) * (np.sum((ns + a)**(-0.5)) - 2.0 * np.sqrt(N_LL))


def pi_4e_exact(M0, wB):
    """
    Exact all-LL charge-4e pairing bubble in the N_cm=0 charge-4e Landau level
    (isotropic case, vb=1, T=0), using the exact closed-form x-integral:
      int_0^1 2 dx / [(1 - e^-2u) + (1 - e^-2ux)(1 - e^-2u(1-x))]
        = [u + ln(1 + sqrt(1 - e^-2u))] / [u * sqrt(1 - e^-2u)].
    Change variable u = t^2 removes the integrable 1/sqrt(u) singularity at u=0.
    """
    a = M0**2 / (wB**2)

    def integrand_t(t):
        u = t * t
        if u < 1e-13:
            return 2.0 * np.exp(-u * a)
        s = np.sqrt(-np.expm1(-2.0 * u))
        xint = (u + np.log1p(s)) / (u * s)
        return 2.0 * u * np.exp(-u * a) * xint

    t_max = max(6.0, np.sqrt(50.0 / a))
    val1, _ = quad(integrand_t, 0.0, 3.0, epsabs=1e-12, epsrel=1e-11, limit=200)
    val2, _ = quad(integrand_t, 3.0, t_max, epsabs=1e-12, epsrel=1e-11, limit=200)
    return (val1 + val2) / (8.0 * np.pi**1.5 * wB)


def pi_4e_finite_N(M0, wB, N_LL):
    """Direct double Landau-level sum over n1, n2 = 0..N_LL-1 for Pi_4e^(0)."""
    ns = np.arange(N_LL, dtype=np.float64)
    E = np.sqrt(M0**2 + 2.0 * ns * wB**2)
    n1 = ns[:, None]
    n2 = ns[None, :]
    logw = gammaln(n1 + n2 + 1.0) - gammaln(n1 + 1.0) - gammaln(n2 + 1.0) - (n1 + n2) * np.log(2.0)
    W = np.exp(logw)
    K = 1.0 / (2.0 * E[:, None] * E[None, :] * (E[:, None] + E[None, :]))
    return (wB**2 / (4.0 * np.pi)) * np.sum(W * K)


def pi_mdw_exact(M0, wB, alpha_v=2.0):
    """
    Exact all-LL neutral diagonal (Px +- Py) MDW / CDW bubble for stiffness
    anisotropy alpha_v = v_perp / v_parallel (with geometric mean v_b = 1).
    """
    a = M0**2 / (wB**2)
    xs, ws = np.polynomial.legendre.leggauss(48)
    # Map Gauss-Legendre onto [0, 1] using symmetric sinh-like clustering near 0,1
    # Use u = t^2 and exact coordinate transform x = 0.5*(1 + tanh(...)) or split
    xs = 0.5 * (xs + 1.0)
    ws = 0.5 * ws
    # Use tanh-sinh-like clustering y = x^2/(x^2 + (1-x)^2) to resolve boundary layers at large u
    num = xs**2
    den = xs**2 + (1.0 - xs)**2
    xc = num / den
    jac = 2.0 * xs * (1.0 - xs) / (den**2)
    wc = ws * jac

    def integrand_t(t):
        u = t * t
        if u < 1e-13:
            # At u->0, e1 ~ 1-2ux, e2 ~ 1-2u(1-x)
            # t1 ~ 4u*(alpha*(1-x) + x/alpha), t2 ~ 4u*((1-x)/alpha + alpha*x)
            t1 = alpha_v * (1.0 - xc) + xc / alpha_v
            t2 = (1.0 - xc) / alpha_v + alpha_v * xc
            xint = np.sum(wc / np.sqrt(t1 * t2))
            return 2.0 * np.exp(-u * a) * xint
        e1 = np.exp(-2.0 * u * xc)
        e2 = np.exp(-2.0 * u * (1.0 - xc))
        t1 = alpha_v * (1.0 + e1) * (1.0 - e2) + (1.0 / alpha_v) * (1.0 - e1) * (1.0 + e2)
        t2 = (1.0 / alpha_v) * (1.0 + e1) * (1.0 - e2) + alpha_v * (1.0 - e1) * (1.0 + e2)
        denom = 0.25 * np.sqrt(t1 * t2)
        xint = np.sum(wc / denom)
        return 2.0 * u * np.exp(-u * a) * xint

    t_max = max(6.0, np.sqrt(50.0 / a))
    val, _ = quad(integrand_t, 0.0, t_max, epsabs=1e-12, epsrel=1e-11, limit=400)
    return val / (8.0 * np.pi**1.5 * wB)


def c_cdw_exact(M0, wB):
    """
    Exact all-LL CDW gradient stiffness c_CDW(B) = -1/2 nabla_q^2 Pi_CDW(0; B)
    (in units vb=1, so ell_2e^2 = 1/wB^2).
    Uses exact closed-form x-integral:
      int_0^1 dx sinh(u x) sinh(u(1-x)) / sinh(u) = 0.5 * (coth(u) - 1/u).
    """
    a = M0**2 / (wB**2)

    def integrand_t(t):
        u = t * t
        if u < 1e-7:
            # (coth(u) - 1/u) / (1 - e^-2u) ~ (u/3) / (2u) = 1/6
            return 2.0 * u * np.exp(-u * a) * (1.0 / 6.0)
        denom = -np.expm1(-2.0 * u)
        coth_u = (1.0 + np.exp(-2.0 * u)) / denom
        return 2.0 * u * np.exp(-u * a) * (coth_u - 1.0 / u) / denom

    t_max = max(6.0, np.sqrt(50.0 / a))
    val, _ = quad(integrand_t, 0.0, t_max, epsabs=1e-12, epsrel=1e-11, limit=400)
    return val / (8.0 * np.pi**1.5 * (wB**3))


def xi_pdw_exact(M0, wB):
    """
    Exact gauge-invariant PDW correlation length xi_PDW(B) defined as the
    second-moment length sqrt(<r^2>/4) of the equal-time/static gauge-invariant
    correlator |G_tilde(r; omega=0)| (in units vb=1):
      |G_tilde(r; 0)| = int_0^inf ds e^{-s m^2} / (4 pi l^2 sinh(s wB^2)) * exp(-r^2 coth(s wB^2)/(4 l^2))
    Int d^2r G_tilde(r; 0) = int_0^inf ds e^{-s m^2} / cosh(s wB^2)
    Int d^2r r^2 G_tilde(r; 0) = 4 l^2 int_0^inf ds e^{-s m^2} tanh(s wB^2) / cosh(s wB^2)
    Check B -> 0: xi_PDW = sqrt(<r^2>/4) -> 1/M0!
    Check LLL (M0 << wB): coth -> 1, G_tilde ~ exp(-r^2/(4 l^2)), <r^2>/4 -> l^2 = 1/wB^2 -> xi_PDW = l_2e!
    Wait: check B->0! At B=0, G(r, w=0) = K0(M0 r)/(2pi), int d^2r G = 1/M0^2,
    int d^2r r^2 G = 4/M0^4, so sqrt(<r^2>/4) = 1/M0 EXACTLY!
    """
    a = M0**2 / (wB**2)

    def num_fn(u):
        # e^{-u(a-1)} * tanh(u) / cosh(u) = 2 * e^{-u*a} * (1 - e^-2u) / (1 + e^-2u)^2
        e2 = np.exp(-2.0 * u)
        return 2.0 * np.exp(-u * a) * (1.0 - e2) / ((1.0 + e2)**2)

    def den_fn(u):
        # e^{-u(a-1)} / cosh(u) = 2 * e^{-u*a} / (1 + e^-2u)
        e2 = np.exp(-2.0 * u)
        return 2.0 * np.exp(-u * a) / (1.0 + e2)

    I_num, _ = quad(num_fn, 0.0, np.inf, epsabs=1e-13, epsrel=1e-12, limit=400)
    I_den, _ = quad(den_fn, 0.0, np.inf, epsabs=1e-13, epsrel=1e-12, limit=400)
    return np.sqrt((I_num / I_den) / (wB**2))


# =============================================================================
# 2. Exact Anisotropic Charge-4e LLL Operator Verification (Landau-gauge GH grid)
# =============================================================================

def verify_anisotropic_4e_eigenvalues():
    """
    Numerically diagonalize the exact Landau-gauge 1D integral operator
      (1/2)(K_x + K_y)(x1, x2)
    on uniform real-space grids on [-8, 8] with M = 4*N_g points (N_g = 8, 16, 32, 64),
    and compare against the exact analytical rank-2 theorem:
      lambda_+ / Pi_CDW^LLL = (1/4) * (1 + sqrt(2*alpha/(1 + alpha^2))).
    """
    results = []
    for alpha in [1.0, 1.5, 2.0, 3.0]:
        exact_s = 0.5 * (1.0 + np.sqrt(2.0 * alpha / (1.0 + alpha**2))) / 2.0
        exact_d_inter = 0.5 * np.sqrt(2.0 * alpha / (1.0 + alpha**2))
        conv = {}
        for N_g in [8, 16, 32, 64]:
            L = 8.0
            M = 4 * N_g
            xg = np.linspace(-L, L, M)
            dx = xg[1] - xg[0]
            # Exact kernel K_a(x1, x2) / (1/(2pi)) = 0.5 * phi_a(x1) * phi_a(x2)
            phi_x = (2.0 * alpha / np.pi)**0.25 * np.exp(-alpha * xg**2)
            phi_y = (2.0 / (alpha * np.pi))**0.25 * np.exp(-(1.0 / alpha) * xg**2)
            # Unfactorized K_x(x1, x2) / (1/(2pi)) = sqrt(alpha/(2pi)) * exp(-alpha*((x1-x2)^2 + (x1+x2)^2)/2)
            X1, X2 = np.meshgrid(xg, xg, indexing='ij')
            Kx = np.sqrt(alpha / (2.0 * np.pi)) * np.exp(-0.5 * alpha * ((X1 - X2)**2 + (X1 + X2)**2))
            Ky = np.sqrt(1.0 / (2.0 * np.pi * alpha)) * np.exp(-0.5 / alpha * ((X1 - X2)**2 + (X1 + X2)**2))
            M_op = 0.5 * (Kx + Ky) * dx
            evals = np.linalg.eigvalsh(M_op)
            lam_max = float(evals[-1])
            S_num = float(np.sum(phi_x * phi_y) * dx)
            conv[str(N_g)] = {'M_grid': M, 'lam_max': lam_max, 'S_xy': S_num, 'err': abs(lam_max - exact_s)}
        results.append({
            'alpha_v': alpha,
            'exact_ratio_4e_sym': exact_s,
            'exact_ratio_4e_inter': exact_d_inter,
            'exact_ratio_mdw_LLL': 2.0 * alpha / (1.0 + alpha**2),
            'convergence': conv
        })
    return results


# =============================================================================
# 3. Exact Particle-Hole Asymmetry (kappa) and Landau Damping (gamma) Effects
# =============================================================================

def lll_bubbles_kappa_gamma(M0, kappa=0.0, gamma=0.0):
    """
    Compute exact LLL frequency integrals (divided by 1/(2pi ell_2e^2)):
      J_neut = int (dw/2pi) [G0(iw)]^2
      J_4e   = 0.5 * int (dw/2pi) |G0(iw)|^2   (includes exact LLL 1/2 factor)
    where G0(iw) = (w^2 - i*kappa*w + gamma*|w| + M0^2)^{-1}.
    """
    def f_neut(w):
        g = 1.0 / (w**2 - 1j * kappa * w + gamma * abs(w) + M0**2)
        return np.real(g * g)

    def f_4e(w):
        g = 1.0 / (w**2 - 1j * kappa * w + gamma * abs(w) + M0**2)
        return np.real(g * np.conj(g))

    # Even in w (Re(g^2) and |g|^2 are even in w) -> 2 * int_0^inf dw / (2pi) = (1/pi) int_0^inf
    Jn, _ = quad(f_neut, 0.0, np.inf, epsabs=1e-13, epsrel=1e-12, limit=400)
    J4, _ = quad(f_4e, 0.0, np.inf, epsabs=1e-13, epsrel=1e-12, limit=400)
    Jn /= np.pi
    J4 = 0.5 * J4 / np.pi
    return Jn, J4, J4 / Jn


# =============================================================================
# 4. Self-Consistent 2+1D Large-N Field Theory Across B = 0..60 T (YBCO Scale)
# =============================================================================

def solve_largeN_field_sweep():
    """
    Physical YBCO calibration (consistent with Dai-Senthil-Lee 1906.01656):
      v_b = 1.15e5 m/s -> hbar*v_b / a0 = 197 meV (comparable to antinodal v_F).
      w_B(B) = v_b * sqrt(2*e*hbar*B) in meV:
        at B = 1 T: w_B(1 T) = 4.172 meV; at B = 25 T: w_B = 20.86 meV.
    We work in dimensionless energy units E_0 = 20 meV and length units L_0 = hbar*v_b / E_0:
      L_0 = 3.79 nm = 9.83 a_0 (at E_0 = 20 meV, v_b = 1.15e5 m/s).
      Then in units (E_0 = 1, hbar*v_b = 1):
        w_B_dimless(B) = w_B(B)[meV] / E_0.
      All dimensionless couplings u0_hat = u0 / (E_0 * (hbar*v_b)^2), g_hat = g / (E_0 * (hbar*v_b)^2)
      are O(1) numbers!
    Large-N saddle-point equations (4 complex PDW components, per flavor a=1..N):
      In the symmetric (uncondensed CDW) phase:
        M_0^2(B) - w_B^2(B) = r_eff(B) + 4 * u_0 * I_1^ren(M_0(B), w_B(B))
      with vestigial 2P-CDW instability when:
        g_cdw * Pi_CDW(M_0(B), w_B(B)) = 1.
      In the vestigial 2P-CDW ordered phase (rho_2P != 0, bidirectional |rho_x|=|rho_y|=rho):
        The quadratic kernel splits into two symmetric eigenmodes per axis:
          M_+^2 = M_0^2 + sigma_cdw,   M_-^2 = M_0^2 - sigma_cdw   (with M_- > 0!)
        where sigma_cdw = g_cdw * rho_2P > 0 satisfies the exact large-N gap equations:
          (i)  Mass equation:
               M_0^2 - w_B^2 = r_eff(B) + 2*u_0*[I_1^ren(M_+, w_B) + I_1^ren(M_-, w_B)]
          (ii) Vestigial CDW order equation (sigma_cdw > 0):
               sigma_cdw / g_cdw = (1/2) * [I_1^ren(M_-, w_B) - I_1^ren(M_+, w_B)]
               Wait: check derivative! Free energy per flavor (2 axes x 2 modes):
               F = 2 * [f_bos(M_+) + f_bos(M_-)] - (m^2 - r_eff)^2 / (8 u_0) + sigma_cdw^2 / g_cdw
               Check d/d(m^2) f_bos(M) = I_1^ren(M), so:
                 dF/d(m^2) = 2 [I_1(M_+) + I_1(M_-)] - (m^2 - r_eff)/(4 u_0) = 0
                   => m^2 = r_eff + 8 u_0 * (1/2)[I_1(M_+) + I_1(M_-)] = r_eff + 4 u_0 * [I_1(M_+)+I_1(M_-)]/2...
               CAREFUL WITH FACTORS OF 2! Let's check exact derivation right here:
               There are 4 complex fields (Phi_{+x}, Phi_{-x}, Phi_{+y}, Phi_{-y}).
               Action per flavor: sum_{j=1}^4 Phi_j^* (D^2 + m^2) Phi_j - sigma_x (Phi_{+x}^* Phi_{-x} + h.c.) - sigma_y (Phi_{+y}^* Phi_{-y} + h.c.)
                                  - (m^2 - r_eff)^2 / (2 u_0) + (sigma_x^2 + sigma_y^2) / (2 g_cdw) ... wait!
               Let's check Hubbard-Stratonovich decoupling of:
                 + (u_0 / 2) (sum_{j=1}^4 |Phi_j|^2)^2  ->  + i*lam*(sum |Phi_j|^2) + lam^2 / (2 u_0)
                   saddle: m^2 = r_eff + u_0 * sum_{j=1}^4 <|Phi_j|^2>
                 - (g_cdw / 2) (|Phi_{+x}^* Phi_{-x}|^2 + |Phi_{+y}^* Phi_{-y}|^2)
                   -> - sigma_x (Phi_{+x}^* Phi_{-x} + h.c.) + 2 * sigma_x^2 / g_cdw
                   WAIT: check integrating out real sigma_x from:
                     - sigma_x (Phi_+^* Phi_- + Phi_-^* Phi_+) + (2 / g_cdw) sigma_x^2
                   Completing square: -(g_cdw/8)(Phi_+^* Phi_- + h.c.)^2.
                   For complex field Sigma_x = |Sigma_x| e^{i phi}:
                     - (Sigma_x Phi_+^* Phi_- + Sigma_x^* Phi_-^* Phi_+) + (2 / g_cdw) |Sigma_x|^2
                   Integrating out Sigma_x gives: -(g_cdw / 2) |Phi_+^* Phi_-|^2!
                   Check! Set Sigma_x = sigma (real):
                     Quadratic term for (Phi_{+x}, Phi_{-x}) has eigenvalues (m^2 + sigma) and (m^2 - sigma)!
                     Free energy from (Phi_{+x}, Phi_{-x}) is f_B(M_+) + f_B(M_-) + 2 sigma^2 / g_cdw!
                     Differentiate w.r.t. sigma:
                       d/d(sigma) [f_B(M_+) + f_B(M_-)] + 4 sigma / g_cdw = 0
                       => I_1^ren(M_+) - I_1^ren(M_-) + 4 sigma / g_cdw = 0
                       => 4 sigma / g_cdw = I_1^ren(M_-) - I_1^ren(M_+)!!
                     CHECK LINEARIZATION AS sigma -> 0!
                       I_1^ren(M_-) - I_1^ren(M_+) = I_1(m^2 - sigma) - I_1(m^2 + sigma)
                       = -2 sigma * dI_1/d(m^2) = +2 sigma * Pi_CDW(0; B)!!
                       Wait: check dI_1/d(m^2) = -Pi_CDW(0; B)!
                       Check: I_1 = (1/(4pi l^2)) sum_n 1/E_n -> dI_1/d(m^2) = -(1/(8pi l^2)) sum_n 1/E_n^3 = -Pi_CDW(0; B)! YES!!
                       So 4 sigma / g_cdw = 2 sigma * Pi_CDW  =>  (g_cdw / 2) * Pi_CDW = 1!!
                       WAIT A SECOND! Check why there's a factor of 2:
                       In V_4 = -(g_cdw/2) |Phi_+^* Phi_-|^2, the susceptibility of rho_x = Phi_+^* Phi_- has bubble
                       <rho_x rho_x^*> = <|Phi_+|^2 <|Phi_-|^2>> = Pi_CDW(0; B) (with 1! not 2!).
                       Check completing the square again:
                       - (Sigma Phi_+^* Phi_- + Sigma^* Phi_-^* Phi_+) + (2 / g_cdw) |Sigma|^2:
                       Minimum is at Sigma = (g_cdw / 2) Phi_-^* Phi_+, value = -(g_cdw / 2) |Phi_+^* Phi_-|^2!
                       Wait: for complex Sigma, Sigma Phi_+^* Phi_- + c.c. = 2 Re(Sigma Phi_+^* Phi_-),
                       so if Sigma = sigma (real), the eigenvalues of [[m^2, -sigma], [-sigma, m^2]] are m^2 +- sigma!
                       Then d/d(sigma) [f_B(m^2+sigma) + f_B(m^2-sigma)] = I_1(m^2+sigma) - I_1(m^2-sigma) = -2 sigma * (-Pi_CDW) = +2 sigma Pi_CDW?
                       NO! f_B(m^2) = +int (dw/2pi) sum_n ln(w^2 + E_n^2) has d f_B / d(m^2) = +I_1(m^2) (with a +1 for COMPLEX boson, not 1/2!).
                       CHECK THAT!!
                       For a COMPLEX boson Phi, Z = int DPhi^* DPhi exp(-Phi^* G^{-1} Phi) = det(G^{-1})^{-1} = exp(-Tr ln G^{-1}),
                       so free energy F = +Tr ln G^{-1} = + (1/(2pi l^2)) sum_n int (dw/2pi) ln(w^2 + E_n^2),
                       and dF/d(m^2) = +(1/(2pi l^2)) sum_n int (dw/2pi) 1/(w^2 + E_n^2) = +(1/(4pi l^2)) sum_n 1/E_n = +I_1(m^2)!
                       AND dI_1/d(m^2) = -(1/(8pi l^2)) sum_n 1/E_n^3 = -Pi_CDW(0; B)!
                       Then at sigma -> 0:
                         F(sigma) = f_B(m^2+sigma) + f_B(m^2-sigma) + (2/g_cdw) sigma^2
                         = 2 f_B(m^2) + [I_1'(m^2) + 2/g_cdw] sigma^2 + O(sigma^4)
                         = 2 f_B(m^2) + [2/g_cdw - Pi_CDW(0; B)] sigma^2!
                       AHA!! Look! The bare RPA instability of -(g_cdw/2) |Phi_+^* Phi_-|^2 is (g_cdw / 2) * Pi_CDW = 1,
                       equivalently if we write V_4 = -g_cdw (|rho_x|^2 + |rho_y|^2) (with NO 1/2, since |rho|^2 is complex!),
                       then F(sigma) = f_B(m^2+sigma) + f_B(m^2-sigma) + sigma^2 / g_cdw,
                       and the instability condition is g_cdw * Pi_CDW(0; B) = 1, and saddle equation is:
                         2 * sigma / g_cdw = I_1^ren(M_-) - I_1^ren(M_+)!!
                       CHECK LINEARIZATION: 2 sigma / g_cdw = 2 sigma * Pi_CDW => g_cdw * Pi_CDW = 1!
                       CHECK MASS EQUATION:
                       Sum over all 4 complex fields = 2*(I_1(M_+) + I_1(M_-)), so:
                         m^2 = r_eff + 2 * u_0 * [I_1^ren(M_+) + I_1^ren(M_-)]!
                       Check sigma = 0: m^2 = r_eff + 4 * u_0 * I_1^ren(M_0)! EXACT!!
    """
    vb = 1.15e5  # m/s
    E0_meV = 20.0
    L0_m = (HBAR * vb) / (E0_meV * MEV_TO_J)
    L0_a0 = L0_m / A0_YBCO  # in units of YBCO lattice constant a0
    wB_1T_meV = (vb * np.sqrt(2.0 * E_CHG * HBAR)) / MEV_TO_J  # meV at 1 T

    def wB_dim(B_T):
        if B_T <= 0.0:
            return 0.0
        return (wB_1T_meV * np.sqrt(B_T)) / E0_meV

    # Thermodynamically stable parameters (axis-separated potential bounded below for g_cdw + g_4e < 4*u0 = 32.0):
    # In dimensionless units E0 = 20 meV, hbar*vb = 1 (vb = 1.15e5 m/s, L0 = 9.83 a0):
    #   u0 = 8.0, g_cdw = 12.5 (4*u0 = 32.0, bounding g_4e < 19.5 = 1.56*g_cdw),
    #   r0 = -2.20 (bare PDW pairing scale corresponding to B_pair > 60 T once d-wave SC is quenched),
    #   lam_dP = 5.40 (competing uniform d-wave SC pushes r_eff(0) = +3.20 > 0 at B=0,
    #                  yielding short-range 2D CDW at B=0 and vestigial CDW onset at B_CDW ~ 14-15 T!),
    #   Hc2_d = 24.0 T (uniform d-wave upper critical field scale in underdoped YBCO p~0.11).
    u0 = 8.0
    g_cdw = 12.5
    r0 = -2.20
    lam_dP = 5.40
    Hc2_d = 24.0  # T

    def free_energy_boson_ren(M0, wB):
        """
        Exact dim-reg renormalized free energy f_B(M0, wB) per complex 2+1D boson
        such that d f_B / d(M0^2) = I_1^ren(M0, wB) = (wB/(4pi sqrt(2))) zeta(1/2, a).
        Integrating w.r.t. a = M0^2 / (2 wB^2) (da = d(M0^2)/(2 wB^2)):
          f_B(M0, wB) = -(wB^3 / (3 pi sqrt(2))) * zeta(-1/2, a) ... wait check derivative!
          d/da zeta(s, a) = -s * zeta(s+1, a) => d/da zeta(-1/2, a) = +1/2 * zeta(1/2, a)!
          So d/d(M0^2) [ (wB^3 / (pi sqrt(2))) * zeta(-1/2, a) ]
            = (wB^3 / (pi sqrt(2))) * (1 / (2 wB^2)) * (1/2) * zeta(1/2, a)
            = (wB / (4 pi sqrt(2))) * zeta(1/2, a) = I_1^ren(M0, wB)!!
          Check B->0 limit: zeta(-1/2, a) ~ -(2/3) a^(3/2) ->
            f_B ~ -(2 wB^3 / (3 pi sqrt(2))) * (M0^3 / (2 sqrt(2) wB^3)) = -M0^3 / (6 pi),
            and d/d(M0^2) (-M0^3 / (6 pi)) = -M0 / (4 pi) = I_1^ren(B=0)!! EXACT!
        """
        if wB == 0.0:
            return -(M0**3) / (6.0 * np.pi)
        a = M0**2 / (2.0 * wB**2)
        return (wB**3 / (np.pi * np.sqrt(2.0))) * float(mp.zeta(-0.5, a))

    def solve_point(B_T, r_eff):
        wB = wB_dim(B_T)
        # 1. Symmetric phase (sigma = 0):
        # M0^2 - wB^2 - r_eff - 4 * u0 * I_1^ren(M0, wB) = 0
        def f_sym(M0):
            I1 = (-M0 / (4.0 * np.pi)) if B_T == 0.0 else tadpole_ren_exact(M0, wB)
            return M0**2 - wB**2 - r_eff - 4.0 * u0 * I1

        if B_T == 0.0:
            disc = (u0 / np.pi)**2 + 4.0 * r_eff
            M0_sym = 0.5 * (-(u0 / np.pi) + np.sqrt(disc)) if r_eff >= 0.0 else 1e-6
        else:
            lo = 1e-5
            while f_sym(lo) > 0:
                lo *= 0.1
            hi = max(2.0, np.sqrt(abs(r_eff) + wB**2) + 5.0)
            while f_sym(hi) < 0:
                hi *= 2.0
            M0_sym = brentq(f_sym, lo, hi, xtol=1e-11)

        if B_T == 0.0:
            Pi_cdw = 1.0 / (8.0 * np.pi * M0_sym)
            Pi_4e = Pi_cdw
            Pi_mdw = pi_mdw_exact(M0_sym, 1e-3, alpha_v=2.0)
            c_cdw = 1.0 / (96.0 * np.pi * M0_sym**3)
            xi_pdw = 1.0 / M0_sym
        else:
            Pi_cdw = pi_cdw_exact(M0_sym, wB)
            Pi_4e = pi_4e_exact(M0_sym, wB)
            Pi_mdw = pi_mdw_exact(M0_sym, wB, alpha_v=2.0)
            c_cdw = c_cdw_exact(M0_sym, wB)
            xi_pdw = xi_pdw_exact(M0_sym, wB)

        st_cdw = g_cdw * Pi_cdw

        # Exact free energy density (per flavor) for the axis-separated quartic potential:
        #   V_4 = (u0/N)[(|Phi_{+x}|^2+|Phi_{-x}|^2)^2 + (|Phi_{+y}|^2+|Phi_{-y}|^2)^2]
        #         - (g_cdw/N)(|Phi_{+x}^* Phi_{-x}|^2 + |Phi_{+y}^* Phi_{-y}|^2)
        #         - (g_4e/(2N))|Phi_{+x} Phi_{-x} +- Phi_{+y} Phi_{-y}|^2
        # which includes the repulsive B1g-nematic term +(u0/(2N))(rho_x - rho_y)^2 and is
        # globally bounded below for g_cdw + g_4e < 4*u0 = 32. Because the x and y axes
        # decouple in the CDW saddle, F_bi = F_x(sigma) + F_y(sigma) = 2*F_axis(sigma) while
        # the unidirectional stripe has F_uni = F_axis(sigma) + F_axis(0), proving
        #   delta_F_bi = 2 * delta_F_uni < delta_F_uni < 0
        # so bidirectional 2P-CDW is strictly the global minimum over unidirectional stripe.
        def F_total(Mm, sig):
            Mp = np.sqrt(Mm**2 + 2.0 * sig)
            m2 = Mm**2 + sig - wB**2
            return (2.0 * (free_energy_boson_ren(Mp, wB) + free_energy_boson_ren(Mm, wB))
                    - (m2 - r_eff)**2 / (2.0 * u0)
                    + 2.0 * (sig**2) / g_cdw)

        F_sym = F_total(M0_sym, 0.0)
        ordered_cdw = False
        sigma_cdw = 0.0
        M_minus = M0_sym
        M_plus = M0_sym
        delta_F = 0.0

        # Check BOTH continuous (st_cdw > 1) and potential first-order ordered saddle (Mm < M_crit)!
        if B_T > 0.0:
            M_crit = brentq(lambda m: g_cdw * pi_cdw_exact(m, wB) - 1.0, 1e-5, max(5.0, M0_sym * 3.0), xtol=1e-11)

            def sigma_of_Mm(Mm):
                if Mm >= M_crit - 1e-12:
                    return 0.0
                I1_m = tadpole_ren_exact(Mm, wB)

                def h(sig):
                    Mp = np.sqrt(Mm**2 + 2.0 * sig)
                    return 2.0 * sig / g_cdw - (I1_m - tadpole_ren_exact(Mp, wB))

                s_lo = 1e-10
                while h(s_lo) > 0 and s_lo > 1e-15:
                    s_lo *= 0.1
                s_hi = 1.0
                while h(s_hi) < 0:
                    s_hi *= 2.0
                return brentq(h, s_lo, s_hi, xtol=1e-11)

            def res_mass(Mm):
                sig = sigma_of_Mm(Mm)
                Mp = np.sqrt(Mm**2 + 2.0 * sig)
                return (Mm**2 + sig - wB**2 - r_eff
                        - 2.0 * u0 * (tadpole_ren_exact(Mp, wB) + tadpole_ren_exact(Mm, wB)))

            # Scan Mm in (1e-3, M_crit) to locate any ordered-phase saddle point(s)
            grid_m = np.geomspace(1e-3, M_crit * 0.999, 60)
            vals_r = [res_mass(m) for m in grid_m]
            roots = []
            for k in range(len(grid_m) - 1):
                if vals_r[k] * vals_r[k + 1] <= 0:
                    rt = brentq(res_mass, grid_m[k], grid_m[k + 1], xtol=1e-10)
                    roots.append(rt)
            best_F = F_sym
            for rt in roots:
                sig_rt = sigma_of_Mm(rt)
                F_rt = F_total(rt, sig_rt)
                if F_rt < best_F - 1e-12:
                    best_F = F_rt
                    ordered_cdw = True
                    M_minus = rt
                    sigma_cdw = sig_rt
                    M_plus = np.sqrt(rt**2 + 2.0 * sig_rt)
                    delta_F = F_rt - F_sym

        if ordered_cdw:
            xi_pdw = xi_pdw_exact(M_minus, wB)
            xi_cdw = float('inf')
        else:
            xi_cdw = np.sqrt(c_cdw * g_cdw / max(1e-12, 1.0 - st_cdw)) if st_cdw < 1.0 else float('inf')

        rho_2P = sigma_cdw / g_cdw
        # Evaluate both symmetric-state and CDW-saddle linearized charge-4e bounds!
        if B_T > 0.0:
            Pi_cdw_phys = pi_cdw_exact(M_minus, wB)
            Pi_4e_phys = pi_4e_exact(M_minus, wB)
            Pi_4e_plus = pi_4e_exact(M_plus, wB)
            Pi_mdw_phys = pi_mdw_exact(M_minus, wB, alpha_v=2.0)
        else:
            Pi_cdw_phys, Pi_4e_phys, Pi_4e_plus, Pi_mdw_phys = Pi_cdw, Pi_4e, Pi_4e, Pi_mdw
        Pi_4e_cdw_saddle = 0.5 * (Pi_4e_phys + Pi_4e_plus)
        r_dom_sym = float(Pi_cdw / Pi_4e)
        r_lin4e_sym = float(1.0 / (g_cdw * Pi_4e))
        r_crit_cdw = float(1.0 / (g_cdw * Pi_4e_cdw_saddle))

        return {
            'B_T': float(B_T),
            'wB_meV': float(wB * E0_meV),
            'ell_2e_a0': float((L0_a0 / wB) if wB > 0 else float('inf')),
            'r_eff': float(r_eff),
            'M0_sym_meV': float(M0_sym * E0_meV),
            'M_minus_meV': float(M_minus * E0_meV),
            'M_plus_meV': float(M_plus * E0_meV),
            'Pi_CDW_sym': float(Pi_cdw),
            'Pi_4e_sym': float(Pi_4e),
            'Pi_CDW': float(Pi_cdw_phys),
            'Pi_4e': float(Pi_4e_phys),
            'Pi_4e_CDW_saddle': float(Pi_4e_cdw_saddle),
            'Pi_MDW_a2': float(Pi_mdw_phys),
            'ratio_4e_over_CDW_sym': float(Pi_4e / Pi_cdw),
            'ratio_4e_over_CDW': float(Pi_4e_phys / Pi_cdw_phys),
            'ratio_MDW_over_CDW': float(Pi_mdw_phys / Pi_cdw_phys),
            'r_dom_sym': r_dom_sym,
            'r_lin4e_sym': r_lin4e_sym,
            'r_crit_CDW_saddle': r_crit_cdw,
            'gPi_CDW_sym': float(st_cdw),
            'ordered_CDW': bool(ordered_cdw),
            'delta_F': float(delta_F),
            'delta_F_uni': float(0.5 * delta_F),
            'sigma_cdw_dimless': float(sigma_cdw),
            'rho_2P_dimless': float(rho_2P),
            'xi_PDW_a0': float(xi_pdw * L0_a0),
            'xi_CDW_a0': float(xi_cdw * L0_a0) if np.isfinite(xi_cdw) else None,
        }

    B_grid = [0.0, 2.0, 5.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0, 22.0, 24.0,
              26.0, 28.0, 30.0, 35.0, 40.0, 45.0, 50.0, 60.0]

    # Model A: Sharp suppression of uniform d-wave SC at Hc2^d = 24 T
    sweep_A = []
    for B in B_grid:
        d2 = max(0.0, 1.0 - B / Hc2_d)
        r_eff = r0 + lam_dP * d2
        sweep_A.append(solve_point(B, r_eff))

    # Model B: Smooth quantum-vortex-matter tail above 24 T (Hsu et al. 2102.04927)
    # |Delta_d(B)/Delta_d(0)|^2 = exp(-(B / B_sc)^2) or 1/(1 + (B/16)^3)
    sweep_B = []
    for B in B_grid:
        d2 = 1.0 / (1.0 + (B / 16.0)**3)
        r_eff = r0 + lam_dP * d2
        sweep_B.append(solve_point(B, r_eff))

    # Model C: Pure PDW (no uniform d-wave, starting from condensed r0 = -2.20 at B=0)
    sweep_C = []
    for B in B_grid:
        if B == 0.0:
            continue
        sweep_C.append(solve_point(B, r0))

    # Also compute exact critical field B_* where B flips vestigial charge-4e -> 2P-CDW
    # for g_4e / g_cdw in [1.05, 1.10, 1.20, 1.40, 1.60, 1.80] (at fixed M0/wB)!
    flip_curve = []
    for ratio_g in [1.02, 1.05, 1.10, 1.20, 1.35, 1.50, 1.70, 1.90]:
        target = 1.0 / ratio_g  # need Pi_4e/Pi_CDW = 1/ratio_g
        # Solve Pi_4e(M0, 1) / Pi_CDW(M0, 1) = target for M0/wB
        x_star = brentq(lambda x: pi_4e_exact(x, 1.0) / pi_cdw_exact(x, 1.0) - target, 1e-4, 20.0, xtol=1e-10)
        flip_curve.append({
            'g4e_over_gcdw': ratio_g,
            'critical_M0_over_wB': float(x_star),
            'critical_wB_over_M0': float(1.0 / x_star),
        })

    return {
        'calibration': {'vb_m_s': vb, 'E0_meV': E0_meV, 'L0_a0': L0_a0, 'wB_1T_meV': wB_1T_meV,
                        'u0': u0, 'g_cdw': g_cdw, 'r0': r0, 'lam_dP': lam_dP, 'Hc2_d_T': Hc2_d},
        'sweep_A_sharp_Hc2': sweep_A,
        'sweep_B_quantum_vortex_tail': sweep_B,
        'sweep_C_pure_PDW': sweep_C,
        'vestigial_flip_curve_4e_to_CDW': flip_curve,
    }


# =============================================================================
# 5. Exact All-Landau-Level Particle-Hole Asymmetry (kappa) & Coupling Bounds
# =============================================================================

_GL_X48, _GL_W48 = np.polynomial.legendre.leggauss(48)
_Y48 = 0.5 * (_GL_X48 + 1.0)
_WY48 = 0.5 * _GL_W48


def _pi_4e_and_deriv_fast(M0, wB):
    """14-digit Gauss-Legendre evaluation of Pi_4e^(0)(M0, wB) and dPi_4e/d(M0^2)."""
    a = (M0 * M0) / (wB * wB)
    scale = 1.0 / np.sqrt(max(0.05, a))
    t = 2.0 * scale * _Y48 / (1.0 - _Y48)
    dt = 2.0 * scale / ((1.0 - _Y48)**2)
    u = t * t
    s = np.sqrt(-np.expm1(-2.0 * u))
    xint = np.where(u < 1e-13, 1.0, (u + np.log1p(s)) / (u * s))
    exp_ua = np.exp(-u * a)
    val = float(np.sum(2.0 * u * exp_ua * xint * _WY48 * dt))
    dval = float(np.sum(2.0 * (u**2) * exp_ua * xint * _WY48 * dt))
    return val / (8.0 * np.pi**1.5 * wB), -dval / (8.0 * np.pi**1.5 * (wB**3))


def _zeta_half_mhalf_fast(a):
    """15-digit Euler-Maclaurin evaluation of Hurwitz zeta(1/2, a) and zeta(-1/2, a)."""
    K = 16
    ns = np.arange(K, dtype=np.float64)
    x = ns + a
    N = K + a

    def z_em(s):
        tot = np.sum(x**(-s)) + (N**(1.0 - s)) / (s - 1.0) + 0.5 * (N**(-s))
        tot += (1.0 / 12.0) * s * (N**(-s - 1.0))
        tot += (-1.0 / 720.0) * s * (s + 1.0) * (s + 2.0) * (N**(-s - 3.0))
        tot += (1.0 / 30240.0) * s * (s + 1.0) * (s + 2.0) * (s + 3.0) * (s + 4.0) * (N**(-s - 5.0))
        tot += (-1.0 / 1209600.0) * s * (s + 1.0) * (s + 2.0) * (s + 3.0) * (s + 4.0) * (s + 5.0) * (s + 6.0) * (N**(-s - 7.0))
        return float(tot)

    return z_em(0.5), z_em(-0.5)


def _tad_and_fB_fast(M0, wB):
    a = (M0 * M0) / (2.0 * wB * wB)
    zh, zm = _zeta_half_mhalf_fast(a)
    return (wB / (4.0 * np.pi * np.sqrt(2.0))) * zh, ((wB**3) / (np.pi * np.sqrt(2.0))) * zm


def pi_cdw_allLL_kappa(M0, wB, kappa):
    """Exact all-LL CDW bubble with kappa*Phi^* d_tau Phi (gamma=0): shifts M0 -> sqrt(M0^2 + kappa^2/4)."""
    Meff = np.sqrt(M0**2 + 0.25 * kappa**2)
    if wB == 0.0:
        return 1.0 / (8.0 * np.pi * Meff)
    return pi_cdw_exact(Meff, wB)


def pi_4e_allLL_kappa(M0, wB, kappa, M_cut=300, _tri_cache={}):
    """
    Exact all-LL charge-4e pairing bubble with particle-hole asymmetry kappa (gamma=0):
      int (dw/2pi) Re[G_{n1}(iw) G_{n2}(-iw)] = (R1 + R2) / [2 R1 R2 ((R1 + R2)^2 - kappa^2)],
    where R_n = sqrt(M0^2 + kappa^2/4 + 2 n wB^2). Uses exact Pi_4e(M_eff, wB) plus
    the triangular-cutoff sum over n1 + n2 < M_cut (preserving exact sum_{n1+n2=m} W = 1)
    and the closed-form Euler-Maclaurin continuum UV tail above R_cut = sqrt(M_eff^2 + (M_cut - 1/2) wB^2).
    """
    Meff = np.sqrt(M0**2 + 0.25 * kappa**2)
    if wB == 0.0:
        if abs(kappa) < 1e-12:
            return 1.0 / (8.0 * np.pi * M0)
        return float(np.arcsinh(abs(kappa) / (2.0 * M0)) / (4.0 * np.pi * abs(kappa)))
    if M_cut not in _tri_cache:
        i1 = []
        i2 = []
        for m in range(M_cut):
            for n1 in range(m + 1):
                i1.append(n1)
                i2.append(m - n1)
        i1 = np.array(i1, dtype=np.int32)
        i2 = np.array(i2, dtype=np.int32)
        ma = i1 + i2
        W = np.exp(gammaln(ma + 1.0) - gammaln(i1 + 1.0) - gammaln(i2 + 1.0) - ma * np.log(2.0))
        _tri_cache[M_cut] = (i1, i2, W)
    i1, i2, W = _tri_cache[M_cut]
    R = np.sqrt(Meff**2 + 2.0 * np.arange(M_cut, dtype=np.float64) * wB**2)
    R1 = R[i1]
    R2 = R[i2]
    S = R1 + R2
    K_diff = (kappa**2) / (2.0 * R1 * R2 * S * (S**2 - kappa**2))
    p_base, _ = _pi_4e_and_deriv_fast(Meff, wB)
    R_cut = np.sqrt(Meff**2 + (M_cut - 0.5) * wB**2)
    if abs(kappa) > 1e-12:
        tail = np.log((R_cut + 0.5 * abs(kappa)) / (R_cut - 0.5 * abs(kappa))) / (8.0 * np.pi * abs(kappa)) - 1.0 / (8.0 * np.pi * R_cut)
    else:
        tail = 0.0
    return p_base + (wB**2 / (4.0 * np.pi)) * float(np.sum(W * K_diff)) + tail


def analyze_allLL_kappa_and_bounds(field_evol):
    """
    Re-examine |kappa| < 2*M_0 and g_4e < 2*g_cdw across all Landau levels and all
    Model B fields (symmetric state + self-consistent M_0(kappa) + CDW-ordered saddle).
    """
    cal = field_evol['calibration']
    u0 = cal['u0']
    g_cdw = cal['g_cdw']
    r0 = cal['r0']
    lam_dP = cal['lam_dP']
    E0 = cal['E0_meV']
    wB_1T = cal['wB_1T_meV']

    # 1. Verify exact closed-form Matsubara residue formula against direct quad
    residue_checks = []
    for E1, E2, kap in [(0.5, 0.5, 0.7), (0.5, 1.3, 0.7), (0.5, 1.3, 2.5)]:
        ic_num, _ = quad(lambda w: np.real(1.0 / (w**2 - 1j * kap * w + E1**2)**2) / np.pi, 0.0, np.inf, epsabs=1e-13, epsrel=1e-12)
        ic_ex = 1.0 / (4.0 * (E1**2 + 0.25 * kap**2)**1.5)
        i4_num, _ = quad(lambda w: np.real(1.0 / ((w**2 - 1j * kap * w + E1**2) * (w**2 + 1j * kap * w + E2**2))) / np.pi, 0.0, np.inf, epsabs=1e-13, epsrel=1e-12)
        R1 = np.sqrt(E1**2 + 0.25 * kap**2)
        R2 = np.sqrt(E2**2 + 0.25 * kap**2)
        i4_ex = (R1 + R2) / (2.0 * R1 * R2 * ((R1 + R2)**2 - kap**2))
        residue_checks.append({
            'E1': E1, 'E2': E2, 'kappa': kap,
            'cdw_err': float(abs(ic_num - ic_ex)),
            '4e_err': float(abs(i4_num - i4_ex)),
        })

    # 2. Universal all-LL |kappa_c|/M_0 vs M_0/w_B at g_4e/g_cdw = 0.5, 0.8, 1.0, 1.2
    univ_kappa = []
    for x in [0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0, 5.0]:
        r0_val = pi_4e_allLL_kappa(x, 1.0, 0.0) / pi_cdw_allLL_kappa(x, 1.0, 0.0)
        entry = {'M0_over_wB': x, 'ratio_kappa0': float(r0_val), 'kappa_c_over_M0': {}}
        for rg in [0.5, 0.8, 1.0, 1.2]:
            target = 1.0 / rg
            if r0_val >= target:
                entry['kappa_c_over_M0'][str(rg)] = None
            else:
                hi = 1.0
                while pi_4e_allLL_kappa(x, 1.0, hi * x) / pi_cdw_allLL_kappa(x, 1.0, hi * x) < target:
                    hi *= 2.0
                kc = brentq(lambda k: pi_4e_allLL_kappa(x, 1.0, k * x) / pi_cdw_allLL_kappa(x, 1.0, k * x) - target, 0.0, hi, xtol=1e-7)
                entry['kappa_c_over_M0'][str(rg)] = float(kc)
        univ_kappa.append(entry)

    # 3. Model B field-by-field coupling & kappa bounds
    def solve_sym_kappa(wB, r_eff, kap):
        def res(M0):
            Meff = np.sqrt(M0**2 + 0.25 * kap**2)
            t, _ = _tad_and_fB_fast(Meff, wB)
            return M0**2 - wB**2 - r_eff - 4.0 * u0 * t
        if res(1e-7) >= 0.0:
            return 0.0, True
        hi = max(2.0, np.sqrt(abs(r_eff) + wB**2 + kap**2) + 5.0)
        while res(hi) < 0.0:
            hi *= 2.0
        return brentq(res, 1e-7, hi, xtol=1e-10), False

    modelB_bounds = []
    for row in field_evol['sweep_B_quantum_vortex_tail']:
        B = row['B_T']
        if B == 0.0:
            continue
        wB = row['wB_meV'] / E0
        r_eff = row['r_eff']
        M0 = row['M0_sym_meV'] / E0
        # Fixed-M0 all-LL kappa_c at g4e/gcdw = 1.0 and 0.5
        kc_fix_1 = brentq(lambda k: pi_4e_allLL_kappa(M0, wB, k * M0) / pi_cdw_allLL_kappa(M0, wB, k * M0) - 1.0, 0.0, 5.0, xtol=1e-6)
        kc_fix_05 = brentq(lambda k: pi_4e_allLL_kappa(M0, wB, k * M0) / pi_cdw_allLL_kappa(M0, wB, k * M0) - 2.0, 0.0, 10.0, xtol=1e-6)
        # Self-consistent M0(kappa) boundary at g4e = gcdw and M0(kappa) -> 0 condensation point
        def diff_sc(kap):
            m_k, c2e = solve_sym_kappa(wB, r_eff, kap)
            if c2e or m_k < 1e-5:
                return 1e6
            return pi_4e_allLL_kappa(m_k, wB, kap) - pi_cdw_allLL_kappa(m_k, wB, kap)
        kc_sc = brentq(diff_sc, 0.0, 3.0 * M0, xtol=1e-6)
        M0_at_kc, _ = solve_sym_kappa(wB, r_eff, kc_sc)
        kap_2e_sym = brentq(lambda k: -wB**2 - r_eff - 4.0 * u0 * _tad_and_fB_fast(0.5 * k, wB)[0], 1e-5, 10.0, xtol=1e-11)

        # CDW-ordered saddle kappa_2e (where M_-^2 = M_tilde_-^2 - kappa^2/4 hits 0 at gamma=0)
        # Parameterize the pure-CDW trajectory by M_tilde_- in [M_{-,0}, M_crit):
        #   kap^2/4(Mt) = Mt^2 + sig(Mt) - wB^2 - r_eff - 2*u0*[I1(Mp) + I1(Mt)]
        #   M_-^2(Mt)   = Mt^2 - kap^2/4(Mt) = wB^2 + r_eff - sig(Mt) + 2*u0*[I1(Mp) + I1(Mt)]
        # Distinguish genuine light-branch closing (M_- -> 0 with dF < 0) from continuous CDW melting
        # into the gapped symmetric phase (as occurs at B = 60 T, where M_- >= 4.69 meV stays positive).
        kap_2e_cdw = None
        kap_melt_cdw = None
        M_minus_min_cdw = None
        if row['ordered_CDW']:
            M_cr = brentq(lambda m: g_cdw * pi_cdw_exact(m, wB) - 1.0, 1e-4, 5.0, xtol=1e-11)
            def sig_of_Mt(Mt):
                I1m, _ = _tad_and_fB_fast(Mt, wB)
                h = lambda s: 2.0 * s / g_cdw - (I1m - _tad_and_fB_fast(np.sqrt(Mt**2 + 2.0 * s), wB)[0])
                s_lo = 1e-10
                while h(s_lo) > 0 and s_lo > 1e-15:
                    s_lo *= 0.1
                if h(s_lo) >= 0.0:
                    return 0.0
                s_hi = 1.0
                while h(s_hi) < 0:
                    s_hi *= 2.0
                return brentq(h, s_lo, s_hi, xtol=1e-11)

            def Mm2_and_k24(Mt):
                s = sig_of_Mt(Mt)
                Mp = np.sqrt(Mt**2 + 2.0 * s)
                I1m, fbm = _tad_and_fB_fast(Mt, wB)
                I1p, fbp = _tad_and_fB_fast(Mp, wB)
                k24 = Mt**2 + s - wB**2 - r_eff - 2.0 * u0 * (I1p + I1m)
                return Mt**2 - k24, k24, s, fbm, fbp

            Mt_start = row['M_minus_meV'] / E0
            mts = np.linspace(Mt_start, M_cr * (1.0 - 1e-4), 160)
            mm2_arr = []
            k24_arr = []
            for Mt_v in mts:
                mm2_v, k24_v, _, _, _ = Mm2_and_k24(Mt_v)
                mm2_arr.append(mm2_v)
                k24_arr.append(k24_v)
            found_close = False
            for idx_m in range(len(mts) - 1):
                if mm2_arr[idx_m] >= 0.0 and mm2_arr[idx_m + 1] <= 0.0 and k24_arr[idx_m + 1] > 0.0:
                    Mt_star = brentq(lambda m: Mm2_and_k24(m)[0], mts[idx_m], mts[idx_m + 1], xtol=1e-11)
                    _, k24_s, s_s, fbm_s, fbp_s = Mm2_and_k24(Mt_star)
                    kap_s = 2.0 * Mt_star
                    r_sh_s = r_eff + 0.25 * kap_s**2
                    m2_cdw_s = Mt_star**2 + s_s - wB**2
                    F_cdw_s = 2.0 * (fbp_s + fbm_s) - (m2_cdw_s - r_sh_s)**2 / (2.0 * u0) + 2.0 * s_s**2 / g_cdw
                    Meff_sym_s = brentq(lambda m: m**2 - wB**2 - r_sh_s - 4.0 * u0 * _tad_and_fB_fast(m, wB)[0], 1e-5, 10.0, xtol=1e-11)
                    _, fb_sym_s = _tad_and_fB_fast(Meff_sym_s, wB)
                    F_sym_s = 4.0 * fb_sym_s - (Meff_sym_s**2 - wB**2 - r_sh_s)**2 / (2.0 * u0)
                    if F_cdw_s < F_sym_s:
                        kap_2e_cdw = float(kap_s * E0)
                        found_close = True
                    break
            if not found_close:
                valid_mm2 = [mm2_arr[i] for i in range(len(mts)) if k24_arr[i] >= -1e-9]
                if valid_mm2 and min(valid_mm2) > 0.0:
                    M_minus_min_cdw = float(np.sqrt(min(valid_mm2)) * E0)
                I1_cr, _ = _tad_and_fB_fast(M_cr, wB)
                k24_melt = M_cr**2 - wB**2 - r_eff - 4.0 * u0 * I1_cr
                if k24_melt > 0.0:
                    kap_melt_cdw = float(2.0 * np.sqrt(k24_melt) * E0)

        modelB_bounds.append({
            'B_T': B,
            'M0_sym_over_wB': float(M0 / wB),
            'M0_sym_meV': row['M0_sym_meV'],
            'M_minus_meV': row['M_minus_meV'],
            'r_dom_sym': row['r_dom_sym'],
            'r_lin4e_sym': row['r_lin4e_sym'],
            'r_crit_CDW_saddle': row['r_crit_CDW_saddle'],
            'kc_over_M0_fixedM0_g1': float(kc_fix_1),
            'kc_over_M0_fixedM0_g0.5': float(kc_fix_05),
            'kc_sc_meV_g1': float(kc_sc * E0),
            'kc_sc_over_M0_k0_g1': float(kc_sc / M0),
            'kc_sc_over_M0_at_kc_g1': float(kc_sc / M0_at_kc),
            'kappa_2e_sym_meV': float(kap_2e_sym * E0),
            'kappa_2e_CDW_meV': kap_2e_cdw,
            'kappa_melt_CDW_meV': kap_melt_cdw,
            'M_minus_min_CDW_meV': M_minus_min_cdw,
        })

    # Explicit Reviewer Point 2 counterexample at B = 12 T, g_4e = 1.5 * g_cdw, kappa = 0
    row12 = [r for r in field_evol['sweep_B_quantum_vortex_tail'] if abs(r['B_T'] - 12.0) < 1e-6][0]
    counterexample_12T = {
        'B_T': 12.0, 'g4e_over_gcdw': 1.5, 'kappa': 0.0,
        'g_cdw_Pi_CDW_sym': float(g_cdw * row12['Pi_CDW_sym']),
        'g_4e_Pi_4e_sym': float(1.5 * g_cdw * row12['Pi_4e_sym']),
        'r_dom_sym_12T': row12['r_dom_sym'],
        'r_lin4e_sym_12T': row12['r_lin4e_sym'],
    }

    return {
        'residue_formula_checks': residue_checks,
        'universal_allLL_kappa_c': univ_kappa,
        'modelB_field_bounds': modelB_bounds,
        'counterexample_B12T_g1.5': counterexample_12T,
    }


# =============================================================================
# 6. Self-Consistent Coupled (2P-CDW sigma, Charge-4e Delta_4e) Large-N Theory
# =============================================================================

S_MAX_TRI_EXACT = 0.854692484525
S_MAX_SQ_EXACT = 0.913579138156


def _get_vortex_lll_svals(kind='triangular', Nk=32):
    if kind == 'flat':
        return np.array([1.0 / np.sqrt(2.0)]), 1.0 / np.sqrt(2.0), 1.0
    if kind == 'square':
        Qy = 2.0 * np.sqrt(np.pi)
        norm2 = (2.0 / Qy) * np.sqrt(np.pi / 2.0)
        ds = np.arange(-10, 11)
        s_max_ex = float(abs(np.sum(np.exp(-(0.5 * ds * Qy)**2))) / np.sqrt(2.0 * norm2))
        k1s = (np.arange(Nk) + 0.37) * (Qy / (2.0 * Nk))
        kxs = (np.arange(Nk) + 0.37) * (2.0 * np.pi / Nk)
        svals = np.array([
            abs(np.sum(np.exp(-(k1 + 0.5 * ds * Qy)**2) * np.exp(1j * ds * kx))) / np.sqrt(2.0 * norm2)
            for k1 in k1s for kx in kxs
        ])
        beta_A = float(4.0 * np.mean(svals**4))
        return svals, s_max_ex, beta_A
    # Triangular Abrikosov charge-4e vortex lattice
    a_y = np.sqrt(2.0 * np.pi / np.sqrt(3.0))
    Qy = 2.0 * np.pi / a_y
    norm2 = (2.0 / Qy) * np.sqrt(np.pi / 2.0)
    k1s = (np.arange(Nk) + 0.37) * (Qy / (2.0 * Nk))
    kxs = (np.arange(Nk) + 0.37) * (2.0 * np.pi / Nk)
    dj = np.arange(-7, 8)
    svals = []
    for k1 in k1s:
        for kx in kxs:
            H2 = np.zeros((2, 2), dtype=np.complex128)
            for r in (0, 1):
                for rp in (0, 1):
                    c_rr = 1.0 if (r == rp) else 1.0j
                    d_all = 2 * dj + (r - rp)
                    H2[r, rp] = c_rr * np.sum(np.exp(-(k1 + 0.5 * d_all * Qy)**2) * np.exp(1j * dj * kx)) / np.sqrt(2.0 * norm2)
            svals.extend(np.linalg.svd(H2, compute_uv=False))
    svals = np.array(svals)
    beta_A = float(4.0 * np.mean(svals**4))
    return svals, S_MAX_TRI_EXACT, beta_A


def _build_allLL_tri_blocks(N_LL=8, Nk=6):
    a_y = np.sqrt(2.0 * np.pi / np.sqrt(3.0))
    Qy = 2.0 * np.pi / a_y
    norm2 = (2.0 / Qy) * np.sqrt(np.pi / 2.0)
    pref = np.zeros((N_LL, N_LL))
    for n1 in range(N_LL):
        for n2 in range(N_LL):
            logp = -0.5 * np.log(2.0 * norm2) - (n1 + n2) * np.log(2.0) - 0.5 * (gammaln(n1 + 1) + gammaln(n2 + 1))
            pref[n1, n2] = ((-1)**n1) * np.exp(logp)
    dj = np.arange(-6, 7)

    def one_block(k1, kx):
        B = np.zeros((2 * N_LL, 2 * N_LL), dtype=np.complex128)
        for r in (0, 1):
            for rp in (0, 1):
                c_rr = 1.0 if (r == rp) else 1.0j
                d_all = 2 * dj + (r - rp)
                qs = k1 + 0.5 * d_all * Qy
                exps = c_rr * np.exp(-qs**2 + 1j * dj * kx)
                H_vals = np.array([eval_hermite(N, np.sqrt(2.0) * qs) for N in range(2 * N_LL - 1)])
                for n1 in range(N_LL):
                    for n2 in range(N_LL):
                        B[r * N_LL + n1, rp * N_LL + n2] = pref[n1, n2] * np.sum(H_vals[n1 + n2] * exps)
        return B

    B_K = one_block(Qy / 12.0, np.pi)
    k1s = (np.arange(Nk) + 0.37) * (Qy / (2.0 * Nk))
    kxs = (np.arange(Nk) + 0.37) * (2.0 * np.pi / Nk)
    blocks = np.array([one_block(k1, kx) for k1 in k1s for kx in kxs])
    return blocks, B_K


def _pi_4e_deriv_finite_N(M0, wB, N_LL):
    ns = np.arange(N_LL, dtype=np.float64)
    E = np.sqrt(M0**2 + 2.0 * ns * wB**2)
    n1 = ns[:, None]
    n2 = ns[None, :]
    W = np.exp(gammaln(n1 + n2 + 1.0) - gammaln(n1 + 1.0) - gammaln(n2 + 1.0) - (n1 + n2) * np.log(2.0))
    E1 = E[:, None]
    E2 = E[None, :]
    S = E1 + E2
    K = 1.0 / (2.0 * E1 * E2 * S)
    dK = -0.5 * K * (1.0 / (E1**2) + 1.0 / (E2**2) + 1.0 / (E1 * E2))
    pref = wB**2 / (4.0 * np.pi)
    return pref * float(np.sum(W * K)), pref * float(np.sum(W * dK))


def solve_coupled_cdw_4e_phase_diagram(field_evol):
    """
    Self-consistent coupled (2P-CDW sigma, charge-4e Abrikosov vortex lattice Delta_4e)
    large-N free-energy minimization across Model B (B = 5..60 T, g_4e/g_cdw in [0.01, 1.50]).
    Compares triangular Abrikosov vortex lattice, square vortex lattice, and flat-band
    (uniform-|Delta_4e|, melted vortex-liquid) limit, with exact all-LL (N_LL=1,4,8)
    and MBZ grid (Nk=32,64) convergence verification.
    """
    cal = field_evol['calibration']
    u0 = cal['u0']
    g_cdw = cal['g_cdw']
    r0 = cal['r0']
    lam_dP = cal['lam_dP']
    E0 = cal['E0_meV']
    wB_1T = cal['wB_1T_meV']

    s_tri_32, s_max_tri, beta_tri = _get_vortex_lll_svals('triangular', Nk=32)
    s_tri_64, _, _ = _get_vortex_lll_svals('triangular', Nk=64)
    s_sq_32, s_max_sq, beta_sq = _get_vortex_lll_svals('square', Nk=32)
    s_flat, s_max_flat, beta_flat = _get_vortex_lll_svals('flat')

    def dF_dI1_matched(M, delta_bar, wB, s_arr):
        if delta_bar == 0.0:
            return 0.0, 0.0
        M2 = M * M
        ep = np.sqrt(M2 + delta_bar * s_arr)
        em = np.sqrt(np.maximum(1e-16, M2 - delta_bar * s_arr))
        dF_lll = (wB**2 / (4.0 * np.pi)) * float(np.mean(ep + em - 2.0 * M))
        dI1_lll = (wB**2 / (8.0 * np.pi)) * float(np.mean(1.0 / ep + 1.0 / em - 2.0 / M))
        p_ex, dp_ex = _pi_4e_and_deriv_fast(M, wB)
        p_lll = wB**2 / (16.0 * np.pi * M**3)
        dp_lll = -3.0 * wB**2 / (32.0 * np.pi * M**5)
        pi_t = max(1e-15, p_ex - p_lll)
        dpi_t = dp_ex - dp_lll
        L = 1.0 / (8.0 * np.pi * pi_t)
        L2 = L * L
        dL2 = -16.0 * np.pi * (L**3) * dpi_t
        lp = np.sqrt(L2 + delta_bar)
        lm = np.sqrt(max(0.0, L2 - delta_bar))
        dF = dF_lll - (1.0 / (12.0 * np.pi)) * (lp**3 + lm**3 - 2.0 * L**3)
        dI1 = dI1_lll - (1.0 / (8.0 * np.pi)) * (lp + lm - 2.0 * L) * dL2
        return dF, dI1

    def eval_F_coupled(wB, r_eff, g_4e, sig, Delta_bar, s_arr, s_max_ex):
        delta_bar = Delta_bar / np.sqrt(2.0)
        M2_min = delta_bar * s_max_ex

        def res(eps):
            Mm = np.sqrt(M2_min + eps)
            Mp = np.sqrt(M2_min + eps + 2.0 * sig)
            m2 = M2_min + eps + sig - wB**2
            tm, _ = _tad_and_fB_fast(Mm, wB)
            tp, _ = _tad_and_fB_fast(Mp, wB)
            _, dim = dF_dI1_matched(Mm, delta_bar, wB, s_arr)
            _, dip = dF_dI1_matched(Mp, delta_bar, wB, s_arr)
            return (m2 - r_eff) - 2.0 * u0 * ((tm + dim) + (tp + dip))

        r0_val = res(0.0) if (delta_bar > 0.0 and len(s_arr) > 1) else -1e9
        if r0_val >= 0.0:
            eps = 0.0
            c2e = True
            rho2e = r0_val / (2.0 * u0)
        else:
            c2e = False
            rho2e = 0.0
            lo = 0.0 if (delta_bar > 0.0 and len(s_arr) > 1) else 1e-11
            if lo > 0.0:
                while res(lo) > 0.0 and lo > 1e-16:
                    lo *= 0.1
            hi = max(1.0, abs(r_eff) + wB**2 + sig + delta_bar + 10.0)
            while res(hi) < 0.0:
                hi *= 2.0
            eps = brentq(res, lo, hi, xtol=1e-10)
        Mm = np.sqrt(M2_min + eps)
        Mp = np.sqrt(M2_min + eps + 2.0 * sig)
        m2 = M2_min + eps + sig - wB**2
        _, fbm = _tad_and_fB_fast(Mm, wB)
        _, fbp = _tad_and_fB_fast(Mp, wB)
        dfm, _ = dF_dI1_matched(Mm, delta_bar, wB, s_arr)
        dfp, _ = dF_dI1_matched(Mp, delta_bar, wB, s_arr)
        F = (2.0 * (fbp + dfp + fbm + dfm)
             - (m2 - r_eff)**2 / (2.0 * u0)
             + 2.0 * (sig**2) / g_cdw
             + (Delta_bar**2 / g_4e if g_4e > 0 else 0.0))
        return F, Mm, Mp, np.sqrt(eps), c2e, rho2e

    # Cache pure-CDW baseline per B (independent of g_4e and vortex lattice geometry!)
    _cdw_base_cache = {}
    for rowB in field_evol['sweep_B_quantum_vortex_tail']:
        B_v = rowB['B_T']
        if B_v <= 0.0:
            continue
        wB_v = rowB['wB_meV'] / E0
        r_v = rowB['r_eff']
        F_sym_v, M0_v, _, _, _, _ = eval_F_coupled(wB_v, r_v, 1.0, 0.0, 0.0, s_flat, s_max_flat)
        s_cdw_v = rowB['sigma_cdw_dimless'] if rowB['ordered_CDW'] else 0.0
        F_cdw_v = (F_sym_v + rowB['delta_F']) if rowB['ordered_CDW'] else F_sym_v
        _cdw_base_cache[B_v] = (wB_v, r_v, F_sym_v, M0_v, F_cdw_v, s_cdw_v)

    def minimize_coupled(B, rg, s_arr, s_max_ex, compute_pure_4e=True, xatol=1e-5):
        if B in _cdw_base_cache:
            wB, r_eff, F_sym, M0, F_cdw, s_cdw = _cdw_base_cache[B]
        else:
            wB = (wB_1T * np.sqrt(B)) / E0
            r_eff = r0 + lam_dP / (1.0 + (B / 16.0)**3)
            F_sym, M0, _, _, _, _ = eval_F_coupled(wB, r_eff, 1.0, 0.0, 0.0, s_arr, s_max_ex)
            rc = minimize(lambda x: eval_F_coupled(wB, r_eff, 1.0, max(0.0, x[0]), 0.0, s_arr, s_max_ex)[0],
                          [4.0], method='Nelder-Mead', options={'xatol': 1e-6})
            F_cdw, s_cdw = (rc.fun, max(0.0, rc.x[0])) if rc.fun < F_sym - 1e-9 else (F_sym, 0.0)
        g_4e = rg * g_cdw
        # Pure charge-4e (only when requested for tables/assertions)
        F_4e, d_4e = F_sym, 0.0
        if compute_pure_4e:
            b4 = (F_sym, 0.0)
            for d0 in [0.05, 0.3, 1.5, 5.0, 15.0]:
                Ft = eval_F_coupled(wB, r_eff, g_4e, 0.0, d0, s_arr, s_max_ex)[0]
                if Ft < b4[0]:
                    b4 = (Ft, d0)
            if b4[1] > 0.0:
                r4 = minimize(lambda x: eval_F_coupled(wB, r_eff, g_4e, 0.0, max(0.0, x[0]), s_arr, s_max_ex)[0],
                              [b4[1]], method='Nelder-Mead', options={'xatol': xatol})
                F_4e, d_4e = (r4.fun, max(0.0, r4.x[0])) if r4.fun < F_sym - 1e-9 else (F_sym, 0.0)
        # Coupled 2D minimization
        best = (F_cdw, s_cdw, 0.0) if s_cdw > 0.0 else (F_sym, 0.0, 0.0)
        if F_4e < best[0]:
            best = (F_4e, 0.0, d_4e)
        seeds = ([(s_cdw, 0.02), (s_cdw, 0.1), (s_cdw, 0.4), (s_cdw, 1.5), (5.0, 2.5), (12.0, 8.0)]
                 if s_cdw > 0.0 else [(4.0, 1.5), (7.5, 6.0), (12.0, 12.0)])
        if rg > 0.8:
            seeds.append((25.0, 25.0))
        for (s0, d0) in seeds:
            Ft = eval_F_coupled(wB, r_eff, g_4e, s0, d0, s_arr, s_max_ex)[0]
            if Ft < best[0]:
                best = (Ft, s0, d0)
        if best[1] > 0.0 or best[2] > 0.0:
            r2 = minimize(lambda x: eval_F_coupled(wB, r_eff, g_4e, max(0.0, x[0]), max(0.0, x[1]), s_arr, s_max_ex)[0],
                          [best[1], best[2]], method='Nelder-Mead', options={'xatol': xatol, 'fatol': 1e-9, 'maxiter': 250})
            sf, df = max(0.0, float(r2.x[0])), max(0.0, float(r2.x[1]))
        elif s_cdw == 0.0 and rg >= 0.25:
            # First-order coexistence minimum can sit in a basin not caught by raw seed evaluations; optimize directly
            best_opt = (F_sym, 0.0, 0.0)
            for (s0, d0) in [(4.0, 1.5), (8.5, 8.0)]:
                r2 = minimize(lambda x: eval_F_coupled(wB, r_eff, g_4e, max(0.0, x[0]), max(0.0, x[1]), s_arr, s_max_ex)[0],
                              [s0, d0], method='Nelder-Mead', options={'xatol': xatol, 'fatol': 1e-9, 'maxiter': 200})
                if r2.fun < best_opt[0]:
                    best_opt = (r2.fun, max(0.0, float(r2.x[0])), max(0.0, float(r2.x[1])))
            sf, df = best_opt[1], best_opt[2]
        else:
            sf, df = 0.0, 0.0
        Ff, Mm, Mp, Eb, c2e, r2e = eval_F_coupled(wB, r_eff, g_4e, sf, df, s_arr, s_max_ex)
        if Ff > F_sym - 1e-9:
            sf, df, Ff, Mm, Mp, Eb, c2e, r2e = 0.0, 0.0, F_sym, M0, M0, M0, False, 0.0
        if sf > 1e-3 and df > 1e-3:
            phase = 'COEX_2e_cond' if c2e else 'COEX_vestigial'
        elif sf > 1e-3:
            phase = 'pure_CDW'
        elif df > 1e-3:
            phase = 'pure_4e_2e_cond' if c2e else 'pure_4e'
        else:
            phase = 'sym'
        return {
            'B_T': float(B), 'g4e_over_gcdw': float(rg), 'phase': phase,
            'sigma': sf, 'Delta_4e': df, 'M_minus_meV': float(Mm * E0), 'M_plus_meV': float(Mp * E0),
            'E_Bog_min_meV': float(Eb * E0), 'rho_2e': float(r2e),
            'delta_F': float(Ff - F_sym), 'delta_F_pure_CDW': float(F_cdw - F_sym),
            'delta_F_pure_4e': float(F_4e - F_sym),
        }

    # 1. Exact Hermite-Bloch verification & thermodynamic derivative check
    blocks8, B_K8 = _build_allLL_tri_blocks(N_LL=8, Nk=6)
    ns8 = np.tile(np.arange(8, dtype=np.float64), 2)
    E8 = np.sqrt(0.5**2 + 2.0 * ns8)
    denom8 = 2.0 * E8[:, None] * E8[None, :] * (E8[:, None] + E8[None, :])
    pi4e_bloch8 = (1.0 / (2.0 * np.pi)) * float(np.mean([np.sum(np.abs(B)**2 / denom8) / 2.0 for B in blocks8]))
    pi4e_ref8 = pi_4e_finite_N(0.5, 1.0, 8)
    # Derivative check for matched tail at B = 20 T, delta_bar = 0.5
    wB20 = (wB_1T * np.sqrt(20.0)) / E0
    M2_chk = 0.5 * s_max_tri + 0.3
    dm2 = 1e-5
    fp_c, _ = dF_dI1_matched(np.sqrt(M2_chk + dm2), 0.5, wB20, s_tri_32)
    fm_c, _ = dF_dI1_matched(np.sqrt(M2_chk - dm2), 0.5, wB20, s_tri_32)
    _, di_c = dF_dI1_matched(np.sqrt(M2_chk), 0.5, wB20, s_tri_32)
    deriv_rel_err = float(abs((fp_c - fm_c) / (2.0 * dm2) - di_c) / abs(di_c))

    # 2. Exact all-LL (N_LL = 1, 4, 8) & Nk = 32, 64 convergence checks at B = 20 T
    nk_conv_20T = {}
    for rg in [0.02, 0.03, 0.05, 0.06, 0.10]:
        nk_conv_20T[str(rg)] = {
            'Nk_32': minimize_coupled(20.0, rg, s_tri_32, s_max_tri),
            'Nk_64': minimize_coupled(20.0, rg, s_tri_64, s_max_tri),
        }

    r_eff_20 = r0 + lam_dP / (1.0 + (20.0 / 16.0)**3)
    nll_conv_20T = {}
    for N_LL in [1, 4, 8]:
        Nk_use = 16 if N_LL == 1 else (8 if N_LL == 4 else 6)
        blks, B_K = _build_allLL_tri_blocks(N_LL=N_LL, Nk=Nk_use)
        blks_H = np.conj(np.swapaxes(blks, 1, 2))
        B_KH = B_K.conj().T
        ns_r = np.tile(np.arange(N_LL, dtype=np.float64), 2)
        dim_b = 2 * N_LL
        nk_b = len(blks)
        idx_b = np.arange(dim_b)

        def m2min_K(dbar):
            d = dbar / (wB20**2)
            def f_k(x2):
                H = np.zeros((2 * dim_b, 2 * dim_b), dtype=np.complex128)
                E0_sq = x2 + 2.0 * ns_r
                H[idx_b, idx_b] = E0_sq
                H[dim_b + idx_b, dim_b + idx_b] = E0_sq
                H[:dim_b, dim_b:] = -d * B_K
                H[dim_b:, :dim_b] = -d * B_KH
                return float(np.linalg.eigvalsh(H)[0])
            return brentq(f_k, 0.0, d * 1.2 + 1e-4, xtol=1e-10) * (wB20**2)

        def dF_dI1_N(M, dbar):
            if dbar == 0.0:
                return 0.0, 0.0
            x2 = (M / wB20)**2
            d = dbar / (wB20**2)
            E0_sq = x2 + 2.0 * ns_r
            E0_v = np.sqrt(E0_sq)
            H = np.zeros((nk_b, 2 * dim_b, 2 * dim_b), dtype=np.complex128)
            H[:, idx_b, idx_b] = E0_sq
            H[:, dim_b + idx_b, dim_b + idx_b] = E0_sq
            H[:, :dim_b, dim_b:] = -d * blks
            H[:, dim_b:, :dim_b] = -d * blks_H
            ev = np.linalg.eigvalsh(H)
            sq = np.sqrt(np.maximum(1e-16, ev))
            dF_n = (wB20**3 / (8.0 * np.pi)) * float(np.mean(np.sum(sq, axis=1) - 2.0 * np.sum(E0_v)))
            dI1_n = (wB20 / (16.0 * np.pi)) * float(np.mean(np.sum(1.0 / sq, axis=1) - 2.0 * np.sum(1.0 / E0_v)))
            p_ex, dp_ex = _pi_4e_and_deriv_fast(M, wB20)
            p_n, dp_n = _pi_4e_deriv_finite_N(M, wB20, N_LL)
            pi_t = max(1e-15, p_ex - p_n)
            dpi_t = dp_ex - dp_n
            L = 1.0 / (8.0 * np.pi * pi_t)
            L2 = L * L
            dL2 = -16.0 * np.pi * (L**3) * dpi_t
            lp = np.sqrt(L2 + dbar)
            lm = np.sqrt(max(0.0, L2 - dbar))
            return (dF_n - (1.0 / (12.0 * np.pi)) * (lp**3 + lm**3 - 2.0 * L**3),
                    dI1_n - (1.0 / (8.0 * np.pi)) * (lp + lm - 2.0 * L) * dL2)

        sub = {}
        for rg_s in ['0.03', '0.05', '0.06', '0.1']:
            ref_pt = nk_conv_20T[rg_s]['Nk_32']
            s0, d0 = ref_pt['sigma'], ref_pt['Delta_4e']
            dbar = d0 / np.sqrt(2.0)
            m2m = m2min_K(dbar)
            def res_n(eps):
                Mm = np.sqrt(m2m + eps)
                Mp = np.sqrt(m2m + eps + 2.0 * s0)
                m2 = m2m + eps + s0 - wB20**2
                tm, _ = _tad_and_fB_fast(Mm, wB20)
                tp, _ = _tad_and_fB_fast(Mp, wB20)
                _, dim_n = dF_dI1_N(Mm, dbar)
                _, dip_n = dF_dI1_N(Mp, dbar)
                return (m2 - r_eff_20) - 2.0 * u0 * ((tm + dim_n) + (tp + dip_n))
            r0v = res_n(0.0)
            if r0v >= 0.0:
                eps, r2e = 0.0, r0v / (2.0 * u0)
            else:
                eps, r2e = brentq(res_n, 0.0, 10.0, xtol=1e-8), 0.0
            Mm = np.sqrt(m2m + eps)
            Mp = np.sqrt(m2m + eps + 2.0 * s0)
            m2 = m2m + eps + s0 - wB20**2
            _, fbm = _tad_and_fB_fast(Mm, wB20)
            _, fbp = _tad_and_fB_fast(Mp, wB20)
            dfm, _ = dF_dI1_N(Mm, dbar)
            dfp, _ = dF_dI1_N(Mp, dbar)
            F_val = 2.0 * (fbp + dfp + fbm + dfm) - (m2 - r_eff_20)**2 / (2.0 * u0) + 2.0 * s0**2 / g_cdw + d0**2 / (float(rg_s) * g_cdw)
            sub[rg_s] = {'M2_min': float(m2m), 'E_Bog_min_meV': float(np.sqrt(eps) * E0), 'rho_2e': float(r2e), 'F': float(F_val)}
        nll_conv_20T[str(N_LL)] = sub

    # 3. Exact Model B phase boundaries across B = 5..60 T
    def bisect_pred(pred, lo, hi, tol=5e-4):
        while hi - lo > tol:
            mid = 0.5 * (lo + hi)
            if pred(mid):
                hi = mid
            else:
                lo = mid
        return 0.5 * (lo + hi)

    phase_boundaries = []
    for B in [5.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0, 22.0, 24.0, 28.0, 30.0, 35.0, 40.0, 50.0, 60.0]:
        rowB = [r for r in field_evol['sweep_B_quantum_vortex_tail'] if abs(r['B_T'] - B) < 1e-6][0]
        if rowB['ordered_CDW']:
            rc = rowB['r_crit_CDW_saddle']
            r2e_tri = bisect_pred(lambda rg: minimize_coupled(B, rg, s_tri_32, s_max_tri, False, 1e-4)['rho_2e'] > 0.0, rc, min(1.0, rc + 0.5))
            r2e_sq = bisect_pred(lambda rg: minimize_coupled(B, rg, s_sq_32, s_max_sq, False, 1e-4)['rho_2e'] > 0.0, rc, min(1.0, rc + 0.5))
            phase_boundaries.append({
                'B_T': B, 'ordered_CDW_at_g4e0': True,
                'r_dom_sym': rowB['r_dom_sym'], 'r_lin4e_sym': rowB['r_lin4e_sym'],
                'r_crit_CDW': rc, 'r_2e_tri': float(r2e_tri), 'r_2e_sq': float(r2e_sq),
                'r_1st_tri': None, 'r_1st_flat': None,
            })
        else:
            r1_tri = bisect_pred(lambda rg: minimize_coupled(B, rg, s_tri_32, s_max_tri, False, 1e-4)['phase'] != 'sym', 0.1, 1.2)
            r1_flat = bisect_pred(lambda rg: minimize_coupled(B, rg, s_flat, s_max_flat, False, 1e-4)['phase'] != 'sym', 0.1, 1.5)
            phase_boundaries.append({
                'B_T': B, 'ordered_CDW_at_g4e0': False,
                'r_dom_sym': rowB['r_dom_sym'], 'r_lin4e_sym': rowB['r_lin4e_sym'],
                'r_crit_CDW': None, 'r_2e_tri': None, 'r_2e_sq': None,
                'r_1st_tri': float(r1_tri), 'r_1st_flat': float(r1_flat),
            })

    # 4. Representative fixed-coupling Model B field sweeps (g4e/gcdw = 0.05, 0.10, 0.50)
    fixed_coupling_sweeps = {}
    B_sweep_coupled = [5.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0, 22.0, 24.0, 30.0, 35.0, 40.0, 45.0, 50.0, 60.0]
    for rg in [0.05, 0.10, 0.50]:
        fixed_coupling_sweeps[str(rg)] = {
            'triangular': [minimize_coupled(B, rg, s_tri_32, s_max_tri) for B in B_sweep_coupled],
            'flat_band': [minimize_coupled(B, rg, s_flat, s_max_flat) for B in B_sweep_coupled],
        }
    # Exact continuous field boundaries for secondary 2e-PDW condensation at g4e/g_cdw = 0.10 (triangular)
    B_2e_lo_010 = bisect_pred(lambda B: minimize_coupled(B, 0.10, s_tri_32, s_max_tri, False, 1e-4)['rho_2e'] > 0.0, 14.0, 16.0, tol=1e-2)
    B_2e_hi_010 = bisect_pred(lambda B: minimize_coupled(B, 0.10, s_tri_32, s_max_tri, False, 1e-4)['rho_2e'] == 0.0, 35.0, 40.0, tol=1e-2)
    g010_2e_window_tri = {'g4e_over_gcdw': 0.10, 'B_2e_lo_T': float(B_2e_lo_010), 'B_2e_hi_T': float(B_2e_hi_010)}

    # 5. Detailed coupling slices across B = 5..60 T (including g4e/gcdw = 1.50 counterexample)
    slices_by_B = {}
    for B in [5.0, 10.0, 12.0, 14.0, 20.0, 30.0, 60.0]:
        rgs = [0.01, 0.02, 0.03, 0.05, 0.10, 0.20, 0.30, 0.50, 1.00, 1.50]
        slices_by_B[str(int(B))] = {
            'triangular': [minimize_coupled(B, rg, s_tri_32, s_max_tri) for rg in rgs],
            'flat_band': [minimize_coupled(B, rg, s_flat, s_max_flat) for rg in rgs],
        }

    # 6. Bidirectional vs unidirectional coexistence comparison at B = 20 T (g4e/gcdw = 0.05, 0.10)
    wB20_c, r20_c, F_sym_20, _, _, _ = _cdw_base_cache[20.0]

    def eval_single_axis_20(sig, delta_bar):
        M2_min = delta_bar * s_max_tri
        def res_ax(eps):
            Mm = np.sqrt(M2_min + eps)
            Mp = np.sqrt(M2_min + eps + 2.0 * sig)
            m2 = M2_min + eps + sig - wB20_c**2
            tm, _ = _tad_and_fB_fast(Mm, wB20_c)
            tp, _ = _tad_and_fB_fast(Mp, wB20_c)
            _, dim = dF_dI1_matched(Mm, delta_bar, wB20_c, s_tri_32)
            _, dip = dF_dI1_matched(Mp, delta_bar, wB20_c, s_tri_32)
            return (m2 - r20_c) - 2.0 * u0 * ((tm + dim) + (tp + dip))
        r0v = res_ax(0.0) if delta_bar > 0.0 else -1e9
        if r0v >= 0.0:
            eps = 0.0
        else:
            lo = 0.0 if delta_bar > 0.0 else 1e-11
            hi = max(1.0, abs(r20_c) + wB20_c**2 + sig + delta_bar + 10.0)
            while res_ax(hi) < 0.0:
                hi *= 2.0
            eps = brentq(res_ax, lo, hi, xtol=1e-11)
        Mm = np.sqrt(M2_min + eps)
        Mp = np.sqrt(M2_min + eps + 2.0 * sig)
        m2 = M2_min + eps + sig - wB20_c**2
        _, fbm = _tad_and_fB_fast(Mm, wB20_c)
        _, fbp = _tad_and_fB_fast(Mp, wB20_c)
        dfm, _ = dF_dI1_matched(Mm, delta_bar, wB20_c, s_tri_32)
        dfp, _ = dF_dI1_matched(Mp, delta_bar, wB20_c, s_tri_32)
        return (fbp + dfp + fbm + dfm) - (m2 - r20_c)**2 / (4.0 * u0) + (sig**2) / g_cdw

    bi_vs_uni_20T = {}
    for rg in [0.05, 0.10]:
        g_4e = rg * g_cdw
        bi_pt = nk_conv_20T[str(rg)]['Nk_32']
        r_uni = minimize(
            lambda x: eval_single_axis_20(abs(x[0]), abs(x[1]) / np.sqrt(2.0))
                      + eval_single_axis_20(0.0, abs(x[1]) / np.sqrt(2.0))
                      + (x[1]**2) / g_4e - F_sym_20,
            [bi_pt['sigma'], bi_pt['Delta_4e'] * 0.4],
            method='Nelder-Mead', options={'xatol': 1e-8, 'fatol': 1e-11},
        )
        bi_vs_uni_20T[str(rg)] = {
            'delta_F_bi': float(bi_pt['delta_F']),
            'delta_F_uni': float(r_uni.fun),
            'sigma_uni': float(abs(r_uni.x[0])),
            'Delta_4e_uni': float(abs(r_uni.x[1])),
            'ratio_bi_over_uni': float(bi_pt['delta_F'] / r_uni.fun),
        }

    # 7. Exact first-shell spatially inhomogeneous (m^2(r), sigma(r)) vortex-lattice check at B = 20 T
    #    Resolves the uniform-(m^2, sigma) caveat: verifies F_tri < F_sq in vestigial coexistence and shifts r_2e upward.
    a_y_i = np.sqrt(2.0 * np.pi / np.sqrt(3.0))
    Qy_tri_i = 2.0 * np.pi / a_y_i
    norm2_tri_i = (2.0 / Qy_tri_i) * np.sqrt(np.pi / 2.0)
    tri_sh1 = [((0, 1), 1.0), ((0, -1), 1.0), ((1, 0), -1.0), ((-1, 0), -1.0), ((1, 1), 1.0), ((-1, -1), 1.0)]

    def _tri_PW_pt(k1, kx):
        dj = np.arange(-7, 8)
        H2 = np.zeros((2, 2), dtype=np.complex128)
        for r1 in (0, 1):
            for r2 in (0, 1):
                c_rr = 1.0 if (r1 == r2) else 1.0j
                d_all = 2 * dj + (r1 - r2)
                H2[r1, r2] = c_rr * np.sum(np.exp(-(k1 + 0.5 * d_all * Qy_tri_i)**2) * np.exp(1j * dj * kx)) / np.sqrt(2.0 * norm2_tri_i)
        W = np.zeros((2, 2), dtype=np.complex128)
        for (n1, n2), sG in tri_sh1:
            Gx = (2 * n2 - n1) * a_y_i
            Gy = n1 * Qy_tri_i
            damp = np.exp(-0.25 * (Gx**2 + Gy**2))
            for r1 in (0, 1):
                for r2 in (0, 1):
                    if (r1 - r2 - n1) % 2 == 0:
                        dj0 = (n1 - (r1 - r2)) // 2
                        ph = np.exp(1j * dj0 * kx) * np.exp(1j * Gx * k1) * np.exp(1j * np.pi * (2 * n2 - n1) * (2 * r2 + n1))
                        W[r1, r2] += (sG / np.sqrt(6.0)) * damp * ph
        return H2, W

    def _make_tri_inhom(Nk_i):
        k1s = (np.arange(Nk_i) + 0.37) * (Qy_tri_i / (2.0 * Nk_i))
        kxs = (np.arange(Nk_i) + 0.37) * (2.0 * np.pi / Nk_i)
        Ps, Ws = [], []
        for k1 in k1s:
            for kx in kxs:
                p_, w_ = _tri_PW_pt(k1, kx)
                Ps.append(p_)
                Ws.append(w_)
        Ps = np.array(Ps)
        Ws = np.array(Ws)
        W4 = np.zeros((len(Ps), 4, 4), dtype=np.complex128)
        W4[:, :2, :2] = Ws
        W4[:, 2:, 2:] = Ws
        return Ps, Ws, W4

    P_tri_10, W_tri_10, W4_tri_10 = _make_tri_inhom(10)
    P_tri_16, W_tri_16, W4_tri_16 = _make_tri_inhom(16)
    P_K_i, W_K_i = _tri_PW_pt(Qy_tri_i / 12.0, np.pi)
    W4_K_i = np.block([[W_K_i, np.zeros((2, 2))], [np.zeros((2, 2)), W_K_i]])

    Qy_sq_i = 2.0 * np.sqrt(np.pi)
    norm2_sq_i = (2.0 / Qy_sq_i) * np.sqrt(np.pi / 2.0)
    ds_sq_i = np.arange(-10, 11)
    k1s_sq_i = (np.arange(16) + 0.37) * (Qy_sq_i / 32.0)
    kxs_sq_i = (np.arange(16) + 0.37) * (2.0 * np.pi / 16.0)
    s_sq_i = np.array([abs(np.sum(np.exp(-(k1 + 0.5 * ds_sq_i * Qy_sq_i)**2) * np.exp(1j * ds_sq_i * kx))) / np.sqrt(2.0 * norm2_sq_i)
                       for k1 in k1s_sq_i for kx in kxs_sq_i])
    w_sq_i = np.array([np.exp(-np.pi) * (np.cos(kx) + np.cos(Qy_sq_i * k1)) for k1 in k1s_sq_i for kx in kxs_sq_i])
    w_sq_K_i = 2.0 * np.exp(-np.pi)

    def _eval_inhom_at_m1s1(kind, sig0, D4, g_4e, m1, s1, tri_grid=(P_tri_10, W_tri_10, W4_tri_10)):
        dbar = D4 / np.sqrt(2.0)
        Vm = m1 - s1
        Vp = m1 + s1
        if kind == 'sq':
            lam_m = np.concatenate([Vm * w_sq_i + dbar * s_sq_i, Vm * w_sq_i - dbar * s_sq_i])
            lam_p = np.concatenate([Vp * w_sq_i + dbar * s_sq_i, Vp * w_sq_i - dbar * s_sq_i])
            wv_m = np.concatenate([w_sq_i, w_sq_i])
            wv_p = wv_m
            lam_min_K = Vm * w_sq_K_i - dbar * s_max_sq
            cK = w_sq_K_i
            facF, facI = wB20_c**2 / (4.0 * np.pi), wB20_c**2 / (8.0 * np.pi)
            nk_m, n_el = len(s_sq_i), 2.0
        else:
            Pt, Wt, W4t = tri_grid
            nk_m, n_el = len(Pt), 4.0
            Hm = np.zeros((nk_m, 4, 4), dtype=np.complex128)
            Hm[:, :2, :2] = Vm * Wt
            Hm[:, 2:, 2:] = Vm * Wt
            Hm[:, :2, 2:] = -dbar * Pt
            Hm[:, 2:, :2] = -dbar * np.conj(np.swapaxes(Pt, 1, 2))
            lam_m, vec_m = np.linalg.eigh(Hm)
            wv_m = np.einsum('kia,kij,kja->ka', np.conj(vec_m), W4t, vec_m).real
            Hp = np.zeros((nk_m, 4, 4), dtype=np.complex128)
            Hp[:, :2, :2] = Vp * Wt
            Hp[:, 2:, 2:] = Vp * Wt
            Hp[:, :2, 2:] = -dbar * Pt
            Hp[:, 2:, :2] = -dbar * np.conj(np.swapaxes(Pt, 1, 2))
            lam_p, vec_p = np.linalg.eigh(Hp)
            wv_p = np.einsum('kia,kij,kja->ka', np.conj(vec_p), W4t, vec_p).real
            HK = np.zeros((4, 4), dtype=np.complex128)
            HK[:2, :2] = Vm * W_K_i
            HK[2:, 2:] = Vm * W_K_i
            HK[:2, 2:] = -dbar * P_K_i
            HK[2:, :2] = -dbar * P_K_i.conj().T
            evK, vecK = np.linalg.eigh(HK)
            lam_min_K = float(evK[0])
            cK = float(np.real(vecK[:, 0].conj() @ W4_K_i @ vecK[:, 0]))
            facF, facI = wB20_c**2 / (8.0 * np.pi), wB20_c**2 / (16.0 * np.pi)
        M2_min = max(1e-12, -lam_min_K)

        def _tail(M0):
            if dbar == 0.0:
                return 0.0, 0.0
            p_ex, dp_ex = _pi_4e_and_deriv_fast(M0, wB20_c)
            p_lll = wB20_c**2 / (16.0 * np.pi * M0**3)
            dp_lll = -3.0 * wB20_c**2 / (32.0 * np.pi * M0**5)
            pi_t = max(1e-15, p_ex - p_lll)
            dpi_t = dp_ex - dp_lll
            L = 1.0 / (8.0 * np.pi * pi_t)
            L2 = L * L
            dL2 = -16.0 * np.pi * (L**3) * dpi_t
            lp = np.sqrt(L2 + dbar)
            lm = np.sqrt(max(0.0, L2 - dbar))
            return -(1.0 / (12.0 * np.pi)) * (lp**3 + lm**3 - 2.0 * L**3), -(1.0 / (8.0 * np.pi)) * (lp + lm - 2.0 * L) * dL2

        def _res(eps):
            Mm2 = M2_min + eps
            Mp2 = Mm2 + 2.0 * sig0
            Mm, Mp = np.sqrt(Mm2), np.sqrt(Mp2)
            m2 = Mm2 + sig0 - wB20_c**2
            tm, _ = _tad_and_fB_fast(Mm, wB20_c)
            tp, _ = _tad_and_fB_fast(Mp, wB20_c)
            sqm = np.sqrt(np.maximum(1e-16, Mm2 + lam_m))
            sqp = np.sqrt(np.maximum(1e-16, Mp2 + lam_p))
            dim_lll = facI * (float(np.sum(1.0 / sqm)) / nk_m - n_el / Mm)
            dip_lll = facI * (float(np.sum(1.0 / sqp)) / nk_m - n_el / Mp)
            _, dim_t = _tail(Mm)
            _, dip_t = _tail(Mp)
            return (m2 - r20_c) - 2.0 * u0 * ((tm + dim_lll + dim_t) + (tp + dip_lll + dip_t))

        r0v = _res(0.0)
        if r0v >= 0.0:
            eps, rho2e = 0.0, r0v / (2.0 * u0)
        else:
            eps, rho2e = brentq(_res, 0.0, 10.0, xtol=1e-10), 0.0
        Mm2 = M2_min + eps
        Mp2 = Mm2 + 2.0 * sig0
        Mm, Mp = np.sqrt(Mm2), np.sqrt(Mp2)
        m2 = Mm2 + sig0 - wB20_c**2
        sqm = np.sqrt(np.maximum(1e-16, Mm2 + lam_m))
        sqp = np.sqrt(np.maximum(1e-16, Mp2 + lam_p))
        rm1 = facI * (float(np.sum(wv_m / sqm)) / nk_m) + rho2e * cK
        rp1 = facI * (float(np.sum(wv_p / sqp)) / nk_m)
        _, fbm = _tad_and_fB_fast(Mm, wB20_c)
        _, fbp = _tad_and_fB_fast(Mp, wB20_c)
        dfm_lll = facF * (float(np.sum(sqm)) / nk_m - n_el * Mm)
        dfp_lll = facF * (float(np.sum(sqp)) / nk_m - n_el * Mp)
        dfm_t, _ = _tail(Mm)
        dfp_t, _ = _tail(Mp)
        F_tot = (2.0 * (fbp + dfp_lll + dfp_t + fbm + dfm_lll + dfm_t)
                 - (m2 - r20_c)**2 / (2.0 * u0) - (m1**2) / (2.0 * u0)
                 + 2.0 * (sig0**2) / g_cdw + 2.0 * (s1**2) / g_cdw
                 + (D4**2) / g_4e)
        return F_tot, float(np.sqrt(eps) * E0), float(rho2e), float(rm1), float(rp1)

    def _solve_inhom_sd(kind, sig0, D4, g_4e, tri_grid=(P_tri_10, W_tri_10, W4_tri_10)):
        m1, s1 = 0.0, 0.0
        for _ in range(25):
            F_tot, Eb, r2e, rm1, rp1 = _eval_inhom_at_m1s1(kind, sig0, D4, g_4e, m1, s1, tri_grid)
            m1_n = 2.0 * u0 * (rp1 + rm1)
            s1_n = 0.5 * g_cdw * (rm1 - rp1)
            if abs(m1_n - m1) + abs(s1_n - s1) < 1e-9:
                m1, s1 = m1_n, s1_n
                break
            m1, s1 = 0.7 * m1_n + 0.3 * m1, 0.7 * s1_n + 0.3 * s1
        F_tot, Eb, r2e, _, _ = _eval_inhom_at_m1s1(kind, sig0, D4, g_4e, m1, s1, tri_grid)
        return F_tot, Eb, r2e, m1, s1

    # Stationarity & Nk=10 vs Nk=16 verification at B=20 T, g4e/gcdw = 0.05 (fixed tri optimal sig0, D4)
    ref_005 = nk_conv_20T['0.05']['Nk_32']
    F_st10, Eb_st10, _, m1_st10, s1_st10 = _solve_inhom_sd('tri', ref_005['sigma'], ref_005['Delta_4e'], 0.05 * g_cdw, (P_tri_10, W_tri_10, W4_tri_10))
    F_st16, Eb_st16, _, m1_st16, s1_st16 = _solve_inhom_sd('tri', ref_005['sigma'], ref_005['Delta_4e'], 0.05 * g_cdw, (P_tri_16, W_tri_16, W4_tri_16))
    h_st = 1e-5
    dF_dm1 = (_eval_inhom_at_m1s1('tri', ref_005['sigma'], ref_005['Delta_4e'], 0.05 * g_cdw, m1_st10 + h_st, s1_st10)[0]
              - _eval_inhom_at_m1s1('tri', ref_005['sigma'], ref_005['Delta_4e'], 0.05 * g_cdw, m1_st10 - h_st, s1_st10)[0]) / (2.0 * h_st)
    dF_ds1 = (_eval_inhom_at_m1s1('tri', ref_005['sigma'], ref_005['Delta_4e'], 0.05 * g_cdw, m1_st10, s1_st10 + h_st)[0]
              - _eval_inhom_at_m1s1('tri', ref_005['sigma'], ref_005['Delta_4e'], 0.05 * g_cdw, m1_st10, s1_st10 - h_st)[0]) / (2.0 * h_st)

    # Full 2D optimization over (sig0, D4) for triangular vs square at B=20 T, rg = 0.03, 0.05, 0.06, 0.10
    inhom_pts = {}
    for rg in [0.03, 0.05, 0.06, 0.10]:
        g4e_i = rg * g_cdw
        entry = {}
        for kind in ('tri', 'sq'):
            opt_i = minimize(lambda x: _solve_inhom_sd(kind, abs(x[0]), abs(x[1]), g4e_i)[0],
                             [4.3, 0.12], method='Nelder-Mead', options={'xatol': 1e-4, 'fatol': 1e-8})
            sf_i, df_i = abs(float(opt_i.x[0])), abs(float(opt_i.x[1]))
            F_i, Eb_i, r2e_i, m1_i, s1_i = _solve_inhom_sd(kind, sf_i, df_i, g4e_i)
            entry[kind] = {
                'F': float(F_i), 'delta_F': float(F_i - F_sym_20),
                'sigma_0': sf_i, 'Delta_4e': df_i,
                'm1_sq': float(m1_i), 'sigma_1': float(s1_i), 'V_minus_1': float(m1_i - s1_i),
                'E_Bog_min_meV': float(Eb_i), 'rho_2e': float(r2e_i),
            }
        entry['F_tri_minus_F_sq'] = float(entry['tri']['F'] - entry['sq']['F'])
        inhom_pts[str(rg)] = entry

    # Exact inhomogeneous r_2e thresholds at B = 20 T
    r2e_inhom_20T = {}
    for kind in ('tri', 'sq'):
        def _is_2e_inhom(rg_v):
            g4e_v = rg_v * g_cdw
            opt_v = minimize(lambda x: _solve_inhom_sd(kind, abs(x[0]), abs(x[1]), g4e_v)[0],
                             [4.35, 0.15], method='Nelder-Mead', options={'xatol': 1e-4, 'fatol': 1e-7})
            return _solve_inhom_sd(kind, abs(float(opt_v.x[0])), abs(float(opt_v.x[1])), g4e_v)[2] > 0.0
        r2e_inhom_20T[kind] = float(bisect_pred(_is_2e_inhom, 0.04, 0.10, tol=5e-4))

    # Verify first-shell Bloch projection W trace-squared identity: mean(Tr(W^2)/2) = exp(-G1^2 / 2), G1^2 = 8*pi/sqrt(3)
    w_tr2_mean = float(np.mean([np.trace(w @ w).real / 2.0 for w in W_tri_16]))
    w_tr2_exact = float(np.exp(-0.5 * (8.0 * np.pi / np.sqrt(3.0))))
    w_herm_err = float(np.max(np.abs(W_tri_16 - np.conj(np.swapaxes(W_tri_16, 1, 2)))))

    inhom_vortex_20T = {
        'B_T': 20.0,
        'bloch_W_verification': {'hermiticity_err': w_herm_err, 'tr2_err': float(abs(w_tr2_mean - w_tr2_exact))},
        'stationarity_check_rg0.05': {'dF_dm1': float(dF_dm1), 'dF_ds1': float(dF_ds1)},
        'Nk_convergence_tri_rg0.05': {
            'Nk_10': {'F': float(F_st10), 'E_Bog_min_meV': float(Eb_st10), 'm1_sq': float(m1_st10), 'sigma_1': float(s1_st10)},
            'Nk_16': {'F': float(F_st16), 'E_Bog_min_meV': float(Eb_st16), 'm1_sq': float(m1_st16), 'sigma_1': float(s1_st16)},
        },
        'tri_vs_sq_optimized': inhom_pts,
        'r_2e_tri_inhom': r2e_inhom_20T['tri'],
        'r_2e_sq_inhom': r2e_inhom_20T['sq'],
    }

    return {
        'vortex_lattice_verification': {
            'beta_A_triangular': beta_tri,
            'beta_A_square': beta_sq,
            'beta_A_flat': beta_flat,
            's_max_triangular': s_max_tri,
            's_max_square': s_max_sq,
            'pi4e_allLL_N8_bloch_vs_exact_diff': float(abs(pi4e_bloch8 - pi4e_ref8)),
            'matched_tail_deriv_rel_err': deriv_rel_err,
        },
        'convergence_Nk_B20T': nk_conv_20T,
        'convergence_NLL_B20T': nll_conv_20T,
        'bidirectional_vs_unidirectional_B20T': bi_vs_uni_20T,
        'inhomogeneous_vortex_lattice_B20T': inhom_vortex_20T,
        'modelB_phase_boundaries': phase_boundaries,
        'modelB_g0.10_2e_window_tri': g010_2e_window_tri,
        'modelB_fixed_coupling_sweeps': fixed_coupling_sweeps,
        'modelB_coupling_slices': slices_by_B,
    }


def main():
    out = {}

    # 1. Convergence table in N_LL (plus B -> 0 and LLL limits)
    conv_table = []
    for M0, wB in [(0.1, 1.0), (0.5, 1.0), (1.0, 1.0), (2.0, 1.0), (0.5, 0.05)]:
        row = {
            'M0': M0, 'wB': wB, 'M0_over_wB': M0 / wB,
            'Pi_CDW_exact': pi_cdw_exact(M0, wB),
            'Pi_4e_exact': pi_4e_exact(M0, wB),
            'ratio_4e_CDW': pi_4e_exact(M0, wB) / pi_cdw_exact(M0, wB),
            'Pi_MDW_a2_exact': pi_mdw_exact(M0, wB, alpha_v=2.0),
            'ratio_MDW_a2_CDW': pi_mdw_exact(M0, wB, alpha_v=2.0) / pi_cdw_exact(M0, wB),
            'c_CDW_exact': c_cdw_exact(M0, wB),
            'xi_PDW_exact': xi_pdw_exact(M0, wB),
            'Tad_exact': tadpole_ren_exact(M0, wB),
            'B0_limit_Pi': 1.0 / (8.0 * np.pi * M0),
            'B0_limit_c_CDW': 1.0 / (96.0 * np.pi * M0**3),
            'B0_limit_Tad': -M0 / (4.0 * np.pi),
            'finite_N_LL': {}
        }
        for N_LL in [50, 100, 200, 500, 1000, 2000]:
            p_cdw_N = pi_cdw_finite_N(M0, wB, N_LL)
            tad_N = tadpole_finite_N(M0, wB, N_LL)
            entry = {
                'Pi_CDW': float(p_cdw_N),
                'Pi_CDW_rel_err': float(abs(p_cdw_N - row['Pi_CDW_exact']) / row['Pi_CDW_exact']),
                'Tad': float(tad_N),
                'Tad_abs_err': float(abs(tad_N - row['Tad_exact'])),
            }
            if N_LL <= 1000:
                p_4e_N = pi_4e_finite_N(M0, wB, N_LL)
                entry['Pi_4e'] = float(p_4e_N)
                entry['Pi_4e_rel_err'] = float(abs(p_4e_N - row['Pi_4e_exact']) / row['Pi_4e_exact'])
            row['finite_N_LL'][str(N_LL)] = entry
        conv_table.append(row)
    out['convergence_and_limits'] = conv_table

    # 2. Universal ratio curve Pi_4e / Pi_CDW and Pi_MDW / Pi_CDW across M0/wB
    ratio_scan = []
    for x in [0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0]:
        pc = pi_cdw_exact(x, 1.0)
        p4 = pi_4e_exact(x, 1.0)
        pm15 = pi_mdw_exact(x, 1.0, 1.5)
        pm20 = pi_mdw_exact(x, 1.0, 2.0)
        pm30 = pi_mdw_exact(x, 1.0, 3.0)
        cc = c_cdw_exact(x, 1.0)
        ratio_scan.append({
            'M0_over_wB': x,
            'Pi_4e_over_Pi_CDW': float(p4 / pc),
            'Pi_MDW_a1.5_over_CDW': float(pm15 / pc),
            'Pi_MDW_a2.0_over_CDW': float(pm20 / pc),
            'Pi_MDW_a3.0_over_CDW': float(pm30 / pc),
            'c_CDW_over_Pi_CDW_ell2': float(cc / pc),
        })
    out['universal_channel_ratios'] = ratio_scan

    # 3. Anisotropic 4e LLL eigenvalue verification
    out['anisotropic_4e_LLL'] = verify_anisotropic_4e_eigenvalues()

    # 4. Particle-hole asymmetry (kappa) and Landau damping (gamma) LLL scan
    kg_scan = []
    for kap in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0]:
        for gam in [0.0, 0.5, 1.0]:
            Jn, J4, rat = lll_bubbles_kappa_gamma(1.0, kappa=kap, gamma=gam)
            exact_g0 = 0.5 * (1.0 + 0.25 * kap**2) if gam == 0.0 else None
            kg_scan.append({
                'kappa_over_M0': kap, 'gamma_over_M0': gam,
                'J_neut': float(Jn), 'J_4e': float(J4), 'ratio_4e_over_CDW': float(rat),
                'exact_formula_gamma0': exact_g0,
            })
    out['kappa_gamma_LLL_scan'] = kg_scan
    # Exact LLL crossing roots |kappa_c|/M_0 (g_4e = g_cdw) vs gamma/M_0 and finite-gamma log-divergence check
    kg_crossings = []
    for gam in [0.0, 0.25, 0.5, 1.0]:
        kc_root = brentq(lambda k: lll_bubbles_kappa_gamma(1.0, kappa=k, gamma=gam)[2] - 1.0, 0.01, 10.0, xtol=1e-10)
        kg_crossings.append({'gamma_over_M0': gam, 'kappa_c_over_M0_g1': float(kc_root)})
    # Verify finite-gamma LLL tadpole logarithmic divergence slope = 2*gamma/(pi*(gamma^2 + kappa^2))
    kap_t, gam_t = 0.5, 0.1
    I_m3, _ = quad(lambda w: np.real(1.0 / (w**2 - 1j * kap_t * w + gam_t * w + 1e-6)) / np.pi, 0.0, 100.0, limit=200)
    I_m4, _ = quad(lambda w: np.real(1.0 / (w**2 - 1j * kap_t * w + gam_t * w + 1e-8)) / np.pi, 0.0, 100.0, limit=200)
    slope_num = (I_m4 - I_m3) / np.log(10.0)
    slope_exact = 2.0 * gam_t / (np.pi * (gam_t**2 + kap_t**2))
    out['kappa_gamma_LLL_crossings'] = {
        'crossings_g4e_eq_gcdw': kg_crossings,
        'finite_gamma_log_tadpole_check': {
            'kappa': kap_t, 'gamma': gam_t,
            'slope_num': float(slope_num), 'slope_exact': float(slope_exact),
            'rel_err': float(abs(slope_num - slope_exact) / slope_exact),
        },
    }

    # 5. Self-consistent large-N field sweep (pure-CDW baseline + linearized 4e bounds)
    out['largeN_field_evolution'] = solve_largeN_field_sweep()

    # Exact closed-form all-LL finite-gamma kappa_c check at Model B B = 20 T (g_4e = g_cdw)
    # Uses exact energy-matched triangular cutoff n1 + n2 < M_cut (preserving sum_{n1+n2=m} W = 1)
    # alongside n < M_cut/2 for Pi_CDW, eliminating square-cutoff corner bias to < 5e-5.
    row20_sym = [r for r in out['largeN_field_evolution']['sweep_B_quantum_vortex_tail'] if abs(r['B_T'] - 20.0) < 1e-6][0]
    E0_c = out['largeN_field_evolution']['calibration']['E0_meV']
    M0_20g = row20_sym['M0_sym_meV'] / E0_c
    wB_20g = row20_sym['wB_meV'] / E0_c
    M_cut_g = 320
    i1_g, i2_g = [], []
    for m_g in range(M_cut_g):
        for n1_v in range(m_g + 1):
            i1_g.append(n1_v)
            i2_g.append(m_g - n1_v)
    i1_g = np.array(i1_g, dtype=np.int32)
    i2_g = np.array(i2_g, dtype=np.int32)
    ma_g = i1_g + i2_g
    W_g = np.exp(gammaln(ma_g + 1.0) - gammaln(i1_g + 1.0) - gammaln(i2_g + 1.0) - ma_g * np.log(2.0))
    En_g = np.sqrt(M0_20g**2 + 2.0 * np.arange(M_cut_g, dtype=np.float64) * wB_20g**2)

    def _allLL_ratio_kg_20(kap, gam):
        b = gam - 1j * kap
        disc = np.sqrt(b * b - 4.0 * En_g**2 + 0j)
        ra, rb = 0.5 * (b + disc), 0.5 * (b - disc)
        ra_c, rb_c = ra[:M_cut_g // 2], rb[:M_cut_g // 2]
        cdw_t = np.real((1.0 / ((rb_c - ra_c)**2)) * (1.0 / ra_c + 1.0 / rb_c - 2.0 * np.log(rb_c / ra_c) / (rb_c - ra_c))) / np.pi
        pi_cdw_v = (wB_20g**2 / (2.0 * np.pi)) * float(np.sum(cdw_t))
        r1a, r1b = ra[i1_g], rb[i1_g]
        r2a, r2b = np.conj(ra[i2_g]), np.conj(rb[i2_g])
        val = (-np.log(r1a) / ((r1b - r1a) * (r2a - r1a) * (r2b - r1a))
               - np.log(r1b) / ((r1a - r1b) * (r2a - r1b) * (r2b - r1b))
               - np.log(r2a) / ((r1a - r2a) * (r1b - r2a) * (r2b - r2a))
               - np.log(r2b) / ((r1a - r2b) * (r1b - r2b) * (r2a - r2b))) / np.pi
        pi_4e_v = (wB_20g**2 / (4.0 * np.pi)) * float(np.sum(W_g * np.real(val)))
        tail_v = 1.0 / (8.0 * np.pi * np.sqrt(M0_20g**2 + M_cut_g * wB_20g**2))
        return (pi_4e_v + tail_v) / (pi_cdw_v + tail_v)

    # Verify closed-form finite-gamma kernel against quad
    E1_v, E2_v, kap_v, gam_v = 0.5, 1.3, 0.7, 0.2
    q_cdw_g, _ = quad(lambda w: np.real((1.0 / (w**2 - 1j * kap_v * w + gam_v * w + E1_v**2))**2) / np.pi, 0.0, np.inf, limit=200)
    q_4e_g, _ = quad(lambda w: np.real((1.0 / (w**2 - 1j * kap_v * w + gam_v * w + E1_v**2)) * (1.0 / (w**2 + 1j * kap_v * w + gam_v * w + E2_v**2))) / np.pi, 0.0, np.inf, limit=200)
    bv = gam_v - 1j * kap_v
    d1 = np.sqrt(bv * bv - 4.0 * E1_v**2 + 0j)
    d2 = np.sqrt(bv * bv - 4.0 * E2_v**2 + 0j)
    ra1, rb1 = 0.5 * (bv + d1), 0.5 * (bv - d1)
    ra2c, rb2c = np.conj(0.5 * (bv + d2)), np.conj(0.5 * (bv - d2))
    ana_cdw_g = float(np.real((1.0 / ((rb1 - ra1)**2)) * (1.0 / ra1 + 1.0 / rb1 - 2.0 * np.log(rb1 / ra1) / (rb1 - ra1))) / np.pi)
    ana_4e_g = float(np.real((-np.log(ra1) / ((rb1 - ra1) * (ra2c - ra1) * (rb2c - ra1))
                              - np.log(rb1) / ((ra1 - rb1) * (ra2c - rb1) * (rb2c - rb1))
                              - np.log(ra2c) / ((ra1 - ra2c) * (rb1 - ra2c) * (rb2c - ra2c))
                              - np.log(rb2c) / ((ra1 - rb2c) * (rb1 - rb2c) * (ra2c - rb2c))) / np.pi))
    allLL_gam_20T = []
    for g_rat in [0.25, 0.5, 1.0]:
        kc_g = brentq(lambda k: _allLL_ratio_kg_20(k, g_rat * M0_20g) - 1.0, 0.05, 5.0 * M0_20g, xtol=1e-9)
        allLL_gam_20T.append({
            'gamma_over_M0': g_rat,
            'kappa_c_over_M0_g1': float(kc_g / M0_20g),
            'kappa_c_meV': float(kc_g * E0_c),
        })
    out['kappa_gamma_LLL_crossings']['allLL_finite_gamma_B20T'] = {
        'B_T': 20.0, 'M0_over_wB': float(M0_20g / wB_20g),
        'closed_form_vs_quad_cdw_err': float(abs(q_cdw_g - ana_cdw_g)),
        'closed_form_vs_quad_4e_err': float(abs(q_4e_g - ana_4e_g)),
        'crossings': allLL_gam_20T,
    }

    # 6. Exact all-LL kappa and field-dependent coupling bounds (Point 2)
    out['allLL_kappa_and_bounds'] = analyze_allLL_kappa_and_bounds(out['largeN_field_evolution'])

    # 7. Self-consistent coupled (2P-CDW + charge-4e) large-N phase diagram (Point 1)
    out['coupled_cdw_4e_phase_diagram'] = solve_coupled_cdw_4e_phase_diagram(out['largeN_field_evolution'])

    outdir = os.environ.get('PC003579_OUTDIR', 'work/PC-003579')
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, 'part1_results.json'), 'w') as f:
        json.dump(out, f, indent=2)

    # Print crisp summary
    print('=== PART I SUMMARY ===')
    print('\n1. Convergence check at M0/wB = 0.1 and B->0 check at M0=0.5, wB=0.05:')
    for r in [conv_table[0], conv_table[4]]:
        print(f"  M0={r['M0']}, wB={r['wB']}: Pi_CDW={r['Pi_CDW_exact']:.6f} (B0={r['B0_limit_Pi']:.6f}), "
              f"Pi_4e={r['Pi_4e_exact']:.6f}, 4e/CDW={r['ratio_4e_CDW']:.6f}, "
              f"c_CDW={r['c_CDW_exact']:.6f} (B0={r['B0_limit_c_CDW']:.6f})")
        for N in ['50', '200', '1000']:
            d = r['finite_N_LL'][N]
            print(f"    N_LL={N:4s}: rel_err(CDW)={d['Pi_CDW_rel_err']:.2e}, rel_err(4e)={d['Pi_4e_rel_err']:.2e}, abs_err(Tad)={d['Tad_abs_err']:.2e}")

    print('\n2. Anisotropic LLL charge-4e eigenvalue theorem (verified on M=256 grid, N_g=64):')
    for a in out['anisotropic_4e_LLL']:
        c64 = a['convergence']['64']
        print(f"  alpha_v={a['alpha_v']}: exact_4e_sym={a['exact_ratio_4e_sym']:.6f}, num={c64['lam_max']:.6f} (err={c64['err']:.2e}), MDW_LLL={a['exact_ratio_mdw_LLL']:.6f}")

    print('\n3. Exact particle-hole asymmetry boundary (gamma=0):')
    for k in [x for x in kg_scan if x['gamma_over_M0'] == 0.0]:
        print(f"  kappa/M0={k['kappa_over_M0']:.1f}: num_ratio={k['ratio_4e_over_CDW']:.6f}, exact={k['exact_formula_gamma0']:.6f}")

    print('\n4. Self-consistent YBCO field evolution (Model A: sharp Hc2^d=24 T):')
    print(f"  {'B(T)':>5s} {'M_-(meV)':>9s} {'wB(meV)':>8s} {'ell_2e/a0':>9s} {'xi_PDW/a0':>9s} {'xi_CDW/a0':>10s} {'g*Pi_CDW':>9s} {'4e/CDW':>7s} {'rho_2P':>8s}")
    for row in out['largeN_field_evolution']['sweep_A_sharp_Hc2']:
        xic = f"{row['xi_CDW_a0']:10.1f}" if row['xi_CDW_a0'] is not None else "    LRO   "
        ell = f"{row['ell_2e_a0']:9.2f}" if np.isfinite(row['ell_2e_a0']) else "      inf"
        print(f"  {row['B_T']:5.1f} {row['M_minus_meV']:9.2f} {row['wB_meV']:8.2f} {ell} {row['xi_PDW_a0']:9.2f} {xic} {row['gPi_CDW_sym']:9.3f} {row['ratio_4e_over_CDW']:7.4f} {row['rho_2P_dimless']:8.4f}")

    print('\n5. Pure PDW (Model C: r0=-2.20, no uniform d-wave) field evolution:')
    for row in out['largeN_field_evolution']['sweep_C_pure_PDW'][::2]:
        xic = f"{row['xi_CDW_a0']:10.1f}" if row['xi_CDW_a0'] is not None else "    LRO   "
        print(f"  B={row['B_T']:4.1f} T: M_-={row['M_minus_meV']:6.2f} meV, xi_PDW={row['xi_PDW_a0']:5.2f} a0, xi_CDW={xic.strip():>6s}, 4e/CDW={row['ratio_4e_over_CDW']:.4f}, rho_2P={row['rho_2P_dimless']:.4f}")

    print('\n6. Exact Model B coupled (2P-CDW, charge-4e) phase boundaries (g_4e / g_cdw):')
    print(f"  {'B(T)':>5s} {'r_dom_sym':>10s} {'r_lin4e_sym':>11s} {'r_1st_tri':>10s} {'r_1st_flat':>10s} {'r_crit_CDW':>10s} {'r_2e_tri':>10s} {'r_2e_sq':>10s}")
    for row in out['coupled_cdw_4e_phase_diagram']['modelB_phase_boundaries']:
        fmt = lambda v: f"{v:10.4f}" if v is not None else "       ---"
        print(f"  {row['B_T']:5.1f} {row['r_dom_sym']:10.4f} {row['r_lin4e_sym']:11.4f} {fmt(row['r_1st_tri'])} {fmt(row['r_1st_flat'])} {fmt(row['r_crit_CDW'])} {fmt(row['r_2e_tri'])} {fmt(row['r_2e_sq'])}")

    ce12 = out['allLL_kappa_and_bounds']['counterexample_B12T_g1.5']
    print(f"\n7. B=12 T, g4e=1.5*g_cdw check: g_cdw*Pi_CDW={ce12['g_cdw_Pi_CDW_sym']:.4f}, g_4e*Pi_4e={ce12['g_4e_Pi_4e_sym']:.4f}")
    print("   All-LL |kappa_c|/M_0 (g4e=g_cdw) in Model B symmetric state & kappa_2e on CDW saddle:")
    for row in out['allLL_kappa_and_bounds']['modelB_field_bounds']:
        if row['B_T'] in (5.0, 12.0, 14.0, 20.0, 30.0, 50.0, 60.0):
            if row['kappa_2e_CDW_meV'] is not None:
                kcdw = f"{row['kappa_2e_CDW_meV']:5.2f} meV"
            elif row['kappa_melt_CDW_meV'] is not None:
                kcdw = f"melts({row['kappa_melt_CDW_meV']:.2f} meV, M_min={row['M_minus_min_CDW_meV']:.2f})"
            else:
                kcdw = "   (sym)"
            print(f"   B={row['B_T']:4.1f}T: kc/M0(fix)={row['kc_over_M0_fixedM0_g1']:.3f}, kc/M0(sc)={row['kc_sc_over_M0_k0_g1']:.3f}, kappa_2e_sym={row['kappa_2e_sym_meV']:.2f} meV, kappa_2e_CDW={kcdw}")

if __name__ == '__main__':
    main()

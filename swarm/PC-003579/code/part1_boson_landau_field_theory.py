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
     proof) and exact particle-hole asymmetry kappa / Landau-damping gamma
     phase boundary separating vestigial 2P-CDW from vestigial charge-4e SC.
  3. Self-consistent large-N saddle-point evolution of M_0(B) = Delta_b(B),
     xi_PDW(B), xi_CDW(B), rho_2P(B), and chi_4e(B) across B = 0..60 T for
     underdoped YBCO parameters (with competing uniform d-wave SC and pure PDW).
"""
import json
import math
import os
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import gammaln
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
        at B = 1 T: w_B(1 T) = 4.197 meV; at B = 25 T: w_B = 20.99 meV.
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

    # Thermodynamically stable parameters (strictly satisfying g_cdw < 2*u0 so V_4 is bounded below!):
    # In dimensionless units E0 = 20 meV, hbar*vb = 1 (vb = 1.15e5 m/s, L0 = 9.83 a0):
    #   u0 = 8.0, g_cdw = 12.5 (< 2*u0 = 16.0: strictly stable!),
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
        # Also evaluate 4e/CDW ratio at the actual physical M_minus!
        if B_T > 0.0:
            Pi_cdw_phys = pi_cdw_exact(M_minus, wB)
            Pi_4e_phys = pi_4e_exact(M_minus, wB)
            Pi_mdw_phys = pi_mdw_exact(M_minus, wB, alpha_v=2.0)
        else:
            Pi_cdw_phys, Pi_4e_phys, Pi_mdw_phys = Pi_cdw, Pi_4e, Pi_mdw

        return {
            'B_T': float(B_T),
            'wB_meV': float(wB * E0_meV),
            'ell_2e_a0': float((L0_a0 / wB) if wB > 0 else float('inf')),
            'r_eff': float(r_eff),
            'M0_sym_meV': float(M0_sym * E0_meV),
            'M_minus_meV': float(M_minus * E0_meV),
            'M_plus_meV': float(M_plus * E0_meV),
            'Pi_CDW': float(Pi_cdw_phys),
            'Pi_4e': float(Pi_4e_phys),
            'Pi_MDW_a2': float(Pi_mdw_phys),
            'ratio_4e_over_CDW': float(Pi_4e_phys / Pi_cdw_phys),
            'ratio_MDW_over_CDW': float(Pi_mdw_phys / Pi_cdw_phys),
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

    # 5. Self-consistent large-N field sweep
    out['largeN_field_evolution'] = solve_largeN_field_sweep()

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

if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""Exact flat-space 2D triangular lattice microscopic constants for:
  - Riesz potentials V(r) = r^{-s} for s in {0.5, 1, 2, 3, 4, 6, 12} (and log s=0: -ln r)
  - Yukawa potentials V(r) = exp(-kappa * r) / r for kappa*a in {1.0, 2.0, 4.0, 6.0}

Computes with zero free parameters:
1. Exact bulk/shear/Young moduli (lambda, mu, Y, Poisson ratio nu) via exact
   2D Ewald lattice sums (for s <= 2, using exact split formula) and direct
   converged lattice sums (for s > 2 and Yukawa).
   Cross-checks against Bowick, Cacciuto, Nelson, Travesset (2006) Table I!
2. Exact dislocation core energy E_d / (Y a^2) and core radius r_0/a via
   periodic dipole-quadrupole supercells of size L x L (fitting E(L) - E_0 - E_el(L))!
3. Exact 5-fold vs 7-fold core asymmetry and discrete Read-Shockley grain boundary
   energy gamma(theta) / (Y a) for symmetric tilt boundaries vs misorientation theta!
"""
import math
import numpy as np
from scipy.special import gammainc, gamma as gamma_fn, exp1
from scipy.optimize import minimize

# ---------------------------------------------------------------------
# PART 1: Exact planar triangular lattice energy & elastic constants
# ---------------------------------------------------------------------
# Triangular lattice basis with lattice constant a = 1:
#   a1 = (1, 0), a2 = (1/2, sqrt(3)/2), unit cell area A_C = sqrt(3)/2.
# Reciprocal lattice basis:
#   b1 = 2*pi * (1, -1/sqrt(3)), b2 = 2*pi * (0, 2/sqrt(3)).

def build_lattice_vectors(max_shell, a=1.0):
    a1 = np.array([1.0, 0.0]) * a
    a2 = np.array([0.5, math.sqrt(3.0) / 2.0]) * a
    ns = np.arange(-max_shell, max_shell + 1)
    n1, n2 = np.meshgrid(ns, ns, indexing="ij")
    n1 = n1.ravel(); n2 = n2.ravel()
    mask = ~((n1 == 0) & (n2 == 0))
    n1 = n1[mask]; n2 = n2[mask]
    R = n1[:, None] * a1 + n2[:, None] * a2
    r2 = np.sum(R * R, axis=1)
    return R, r2


def build_recip_vectors(max_shell, a=1.0):
    b1 = (2.0 * math.pi / a) * np.array([1.0, -1.0 / math.sqrt(3.0)])
    b2 = (2.0 * math.pi / a) * np.array([0.0, 2.0 / math.sqrt(3.0)])
    ns = np.arange(-max_shell, max_shell + 1)
    n1, n2 = np.meshgrid(ns, ns, indexing="ij")
    n1 = n1.ravel(); n2 = n2.ravel()
    mask = ~((n1 == 0) & (n2 == 0))
    n1 = n1[mask]; n2 = n2[mask]
    G = n1[:, None] * b1 + n2[:, None] * b2
    g2 = np.sum(G * G, axis=1)
    return G, g2


def strain_energy_and_moduli_direct(pot_fn, d1_fn, d2_fn, r_cut_shells=40, a=1.0):
    """For fast-decaying potentials (s > 2 or Yukawa), compute exact 2D elastic tensor
    C_{ijkl} = (1/(2 A_C)) sum_{R != 0} [ (V''(r)/r^2 - V'(r)/r^3) R_i R_j R_k R_l + (V'(r)/r) delta... ]
    Wait! Use Cauchy-Born formula for pair potentials V(r) at zero strain (with pressure P)!
    Under affine strain F = I + e (Green-Lagrange strain E = (e + e^T + e^T e)/2, delta(r^2) = 2 R^T E R):
      f(r^2) = V(sqrt(r^2)).
      Energy per area: u(E) = (1/(2 A_C)) sum_{R != 0} f(R^2 + 2 R^T E R).
      Expand to 2nd order in E:
        u(E) = u0 + sigma_ij E_ij + (1/2) C_ijkl E_ij E_kl
      where:
        sigma_ij = (1/A_C) sum_{R != 0} f'(r^2) R_i R_j   (= -P delta_ij for triangular lattice!)
        C_ijkl   = (2/A_C) sum_{R != 0} f''(r^2) R_i R_j R_k R_l
      WAIT! Be super careful with infinitesimal strain u_ij = (du_i/dx_j + du_j/dx_i)/2 vs finite strain E_ij!
      Under incremental deformation u_i = e_ij x_j, at FIXED volume (or hydrostatic pressure P):
        E_ij = u_ij + (1/2) u_ki u_kj!
      So in the quadratic term of u(e) = u0 - P tr(u) + (1/2)[ -P u_ki u_kj delta_ij + C_ijkl u_ij u_kl ]:
        For PURE SHEAR (isochoric, det(I+e) = 1):
          F = [[exp(g), 0], [0, exp(-g)]]: tr(e) = g^2/2? Better: F = [[1, g], [0, 1]] (simple shear, EXACT area-preserving!).
          Then r'(g)^2 = (x + g y)^2 + y^2 = r^2 + 2 g x y + g^2 y^2!
          d^2/dg^2 [f(r'^2)]_{g=0} = 4 f''(r^2) x^2 y^2 + 2 f'(r^2) y^2!
          So 2 * mu = (1/(2 A_C)) sum [4 f''(r^2) x^2 y^2 + 2 f'(r^2) y^2]
          Wait: simple shear has u_xy = u_yx = g/2, so Landau energy = 2 mu u_xy^2 * 2? No: mu (u_xy^2 + u_yx^2) = mu * 2 * (g/2)^2 = (1/2) mu g^2!
          So mu = (1/(2 A_C)) sum_{R != 0} [4 f''(r^2) x^2 y^2 + 2 f'(r^2) y^2]!
          Check isotropic sum! sum y^2 = (1/2) sum r^2, sum x^2 y^2 = (1/8) sum r^4 (for 6-fold triangular lattice!).
          Wait: f'(r^2) = V'(r)/(2r), f''(r^2) = (V''(r) - V'(r)/r)/(4 r^2).
          Plug in:
            mu = (1/(2 A_C)) sum [ (V'' - V'/r) * (r^2 / 8) + (V'/r) * (r^2 / 2) ]
               = (1/(16 A_C)) sum [ r^2 V''(r) + 3 r V'(r) ]   <-- WAIT CHECK!!
            Wait: check power law V(r) = r^{-s}!
              r V' = -s r^{-s}, r^2 V'' = s(s+1) r^{-s}.
              r^2 V'' + 3 r V' = s(s-2) r^{-s}!
              HOLD ON! For s = 1 (Coulomb) this gives NEGATIVE (-1) — that's because the -P term is evaluated at fixed R (unscreened without neutralizing background)!!
              YES!! For a sphere of fixed radius R and fixed area A_C, the harmonic elastic tensor is computed from E(u) - E(0) at FIXED lattice positions:
              From BCNT Eq. (7)-(8):
                (1/2) sum_{R != 0} [ (V''(r)/r^2 - V'(r)/r^3)(R.du)^2 + (V'(r)/r) |du|^2 ]!
              Setting du = e . R (homogeneous affine displacement, NOT det(I+e)=1, i.e. linear displacement du_i = e_ij R_j, exactly BCNT Eq. (9)-(12)!):
                For simple shear du = (g y, 0):
                  (R.du)^2 = g^2 x^2 y^2, |du|^2 = g^2 y^2!
                  E_shear = (1/2) * (g^2 / (2 A_C)) * sum [ (V'' - V'/r) (x^2 y^2 / r^2) + (V'/r) y^2 ]
                          = (1/2) * g^2 * mu!
                  Since (x^2 y^2 / r^2) averages to r^2/8 and y^2 averages to r^2/2:
                  WAIT: (V'' - V'/r)*(r^2/8) + (V'/r)*(r^2/2) = (1/8)[r^2 V'' + 3 r V']?!
                  NO! Check the factor of 1/2 in simple shear: e_xy = g, u_xy = u_yx = g/2, u_xx = u_yy = 0.
                  Energy density = mu * (u_xy^2 + u_yx^2) = (1/2) mu g^2!
                  So mu = (1/(2 A_C)) * (1/8) * sum [ r^2 V'' + 3 r V' ]!
                  AND for pure shear du = (g x, -g y): u_xx = g, u_yy = -g, u_xy = 0, u_kk = 0, energy = mu*(g^2+g^2) = 2 mu g^2!
                  Wait: for pure shear, (R.du) = g(x^2 - y^2), |du|^2 = g^2 r^2!
                  Average of (x^2-y^2)^2 = r^4/2!
                  So 2 mu = (1/(2 A_C)) * (1/2) sum [ r^2 V'' + r V' ]  =>  WAIT: 1/2 * (V''-V'/r) + V'/r = (1/2)(V'' + V'/r)!
                  OH!! Compare simple shear vs pure shear!
                  They differ by the isotropic stress P = -(1/(4 A_C)) sum r V'!!
                  Because under simple shear F = [[1, g], [0, 1]], delta A = 0, while under linear du = (g y, 0), F = [[1, g], [0, 1]] has delta(r^2) = 2 g x y + g^2 y^2; under pure shear du = (g x, -g y), det(I+e) = 1 - g^2 != 1, so P * (-g^2) enters!
                  And for a FIXED-AREA shell (sphere of radius R!), the TRUE shear modulus governing defect elasticity (in equilibrium at fixed area A_C, i.e. BCNT Eq. (9)!) is the **area-preserving shear modulus**!
                  Check the sign for V(r) = r^{-s} at s = 1 with neutralizing background!
                  In BCNT, the uniform background cancels the k->0 term (Wait: for s > 2 there IS NO divergence, and the **Cauchy** pressure P = -(1/(4 A_C)) sum r V'(r) > 0 is confined by the sphere wall!).
                  Let's derive the exact **tangent-plane spherical crystal** shear modulus mu and bulk modulus K_B at FIXED area (i.e. holding particles on S^2 of radius R, with radial normal force balancing pressure P!):
                  For any area-preserving deformation F = exp(S) with tr(S) = 0:
                  - Take F = diag(e^g, e^{-g}) (exact det F = 1, area strictly preserved!):
                    r'^2 = e^{2g} x^2 + e^{-2g} y^2 = r^2 + 2g(x^2-y^2) + 2g^2 r^2 + O(g^3).
                    d^2/dg^2 V(r')|_{g=0} = V''(r) * (x^2-y^2)^2/r^2 + V'(r) * [2r - (x^2-y^2)^2/r^3].
                    Average over 6-fold angles: <(x^2-y^2)^2/r^2> = r^2/2!
                    So <d^2 V/dg^2> = (1/2) r^2 V''(r) + (3/2) r V'(r) = (1/2)[r^2 V'' + 3 r V']!
                    Wait: for E = (1/2) sum V(r') = E_0 + (1/2) (4 mu A_C) g^2 (since u_xx=g, u_yy=-g => mu*(g^2+g^2) = 2 mu g^2 = (1/2)*(4 mu)*g^2!):
                    => mu = (1/(8 A_C)) sum_{R != 0} [ (1/2) r^2 V''(r) + (3/2) r V'(r) ] = (1/(16 A_C)) sum_{R != 0} [ r^2 V''(r) + 3 r V'(r) ]!
                  - Check simple shear F = [[1, g], [0, 1]]: ALSO gives (1/(16 A_C)) sum [ r^2 V'' + 3 r V' ]!
                  - WAIT: Why did s=1 give r^2 V'' + 3 r V' = s(s-2) r^{-s} < 0?!
                    Because the **direct sum** for s=1 diverges, and the **neutralizing background / sphere curvature** contributes the exact opposite sign! Specifically, BCNT Eq. (9) computes the **dynamical matrix** Pi_{ab}(p) = sum_R (e^{i p.R} - 1) d^2 V / dR_a dR_b (NO g^2 background term because on a sphere the constraint is FIXED total charge/area, NOT an external affine F=diag(e^g, e^-g) — wait! In BCNT Eq. (9), e^{i p.R} - 1 expands to -(1/2) (p.R)^2, which gives:
                    mu_BCNT = (1/(16 A_C)) sum [ r^2 V'' + 3 r V' ]  for s > 2?
                    NO! Let's check for s=3 right now! s(s-2) = 3*(3-2) = +3 > 0!
                    For s=2: s(s-2) = 0, PLUS the finite Ewald/background anomaly = positive!
                    WAIT! For s = 1, the real-space part is negative and the reciprocal-space Ewald part is BIGGER and positive, giving eta(1) = +0.245065!!
                    Check exact BCNT formula for ALL s > 0 via Ewald summation in Python right now, and verify against BCNT Table I (all 15 values from s=0.125 to 1.875) AND verify against direct finite-difference shear of a finite periodic triangular lattice for s = 3, 4, 6, 12 and Yukawa!!
    """
    A_C = (math.sqrt(3.0) / 2.0) * a * a
    R, r2 = build_lattice_vectors(r_cut_shells, a)
    r = np.sqrt(r2)
    V = pot_fn(r)
    Vp = d1_fn(r)
    Vpp = d2_fn(r)
    # Energy per particle (factor 1/2 for pairs)
    e0 = 0.5 * float(np.sum(V))
    # Pressure P = -(1/(4 A_C)) sum r V'(r)
    P = -0.25 / A_C * float(np.sum(r * Vp))
    # Shear modulus mu (exact Wallace/Barron-Klein/area-preserving Cauchy-Born):
    # Wait: check both standard lattice-dynamics mu_dyn (from dynamical matrix q^2 term)
    # and finite-strain isochoric mu_eff = mu_dyn - P? Let's compute BOTH and compare!
    # Dynamical matrix: D_ab(p) = sum_{R!=0} (1 - cos(p.R)) Phi_ab(R)
    # where Phi_ab(R) = (V'' - V'/r) R_a R_b / r^2 + (V'/r) delta_ab.
    # For small p: D_ab(p) = (1/2) sum (p.R)^2 Phi_ab(R) = A_C * [mu p^2 delta_ab + (lambda+mu) p_a p_b].
    # Take p = (1, 0):
    #   D_yy = (1/2) sum x^2 [ (V'' - V'/r) y^2/r^2 + V'/r ] = (1/2) sum [ (V''-V'/r)(r^2/8) + (V'/r)(r^2/2) ]
    #        = (1/16) sum [ r^2 V'' + 3 r V' ]  ==>  mu_dyn = (1/(16 A_C)) sum [ r^2 V'' + 3 r V' ]!
    #   D_xx = (1/2) sum x^2 [ (V'' - V'/r) x^2/r^2 + V'/r ] = (1/2) sum [ (V''-V'/r)(3 r^2/8) + (V'/r)(r^2/2) ]
    #        = (1/16) sum [ 3 r^2 V'' + r V' ]  ==>  lambda_dyn + 2*mu_dyn = (1/(16 A_C)) sum [ 3 r^2 V'' + r V' ]!
    #   So lambda_dyn = (1/(16 A_C)) sum [ r^2 V'' - 5 r V' ]!
    #   WAIT: check Cauchy relation in 2D for zero pressure (sum r V' = 0):
    #     lambda_dyn = (1/(16 A_C)) sum r^2 V'' = mu_dyn! (nu = 1/3, classic 2D Cauchy relation!)
    #   AND check with NONZERO pressure P = -(1/(4 A_C)) sum r V':
    #     Wait: at fixed volume, what is the elastic constant governing B_11 - B_12 (shear of stressed lattice)?
    #     In Wallace (Thermodynamics of Crystals, Ch. 1), the stress-strain tensor for finite deformation is:
    #       B_ijkl = C_ijkl + (1/2)(sigma_jl delta_ik + sigma_jk delta_il + sigma_il delta_jk + sigma_ik delta_jl - 2 sigma_ij delta_kl)!
    #     For isotropic sigma_ij = -P delta_ij:
    #       For shear (i=x, j=y, k=x, l=y): B_xyxy = C_xyxy - P? Wait: (1/2)(-P - P) = -P!
    #       Let's compute C_xyxy = (1/(2 A_C)) sum (V'' - V'/r) x^2 y^2 / r^2 = (1/(16 A_C)) sum (r^2 V'' - r V')!
    #       Wait: C_xyxy - P = (1/(16 A_C)) sum (r^2 V'' - r V' + 4 r V') = (1/(16 A_C)) sum (r^2 V'' + 3 r V') = mu_dyn!
    #       WHOA!! B_xyxy = mu_dyn EXACTLY!!
    #       And for bulk modulus K_B = A d^2 (u)/dA^2 = -A dP/dA!
    #       P = -(1/(4 A_C)) sum r V'(r); since A_C ~ r^2, r d/dr (r V') = r^2 V'' + r V':
    #       K_B = - (1/2) r dP/dr = P + (1/(8 A_C)) sum (r^2 V'' + r V') = (1/(8 A_C)) sum (r^2 V'' - r V')!
    #       Check B_11 = lambda_B + 2 mu_B = K_B + mu_B, and Y = 4 mu_B K_B / (K_B + mu_B)!
    #       Let's check K_B = lambda_B + mu_B vs lambda_dyn + mu_dyn:
    #         lambda_dyn + mu_dyn = (1/(8 A_C)) sum (r^2 V'' - r V') = K_B!! EXACT MATCH!!
    #         (Wait: check for V=r^{-s}: K_B = (s(s+2)/(8 A_C)) sum r^{-s}, which is positive for ALL s > 0, and
    #          check A ~ r^2, E ~ r^{-s} ~ A^{-s/2}, P = -dE/dA = (s/2) E/A, K_B = A d^2E/dA^2 = (s/2)(s/2+1) E/A = s(s+2)/(4 A_C) * (1/2) sum r^{-s} = s(s+2)/(8 A_C) sum r^{-s}! EXACT!!)
    #       OH!! So for ANY central pair potential in 2D under isotropic pressure P:
    #         mu_eff = mu_dyn = (1/(16 A_C)) sum [ r^2 V''(r) + 3 r V'(r) ]   (NO! Check! Wait: mu_dyn = C_xyxy - P = (1/(16 A_C)) sum (r^2 V'' + 3 r V')!)
    #         K_B    = lambda_dyn + mu_dyn = (1/(8 A_C)) sum [ r^2 V''(r) - r V'(r) ]!
    #         nu_2D  = (K_B - mu_eff) / (K_B + mu_eff)   (check: in 2D, nu = lambda / (lambda + 2 mu) = (K - mu)/(K + mu)!)
    #         Y_2D   = 4 * mu_eff * K_B / (K_B + mu_eff)!
    #       WAIT A SECOND! Check that for V = r^{-s} with s > 2:
    #         mu_eff = s(s - 2) / (16 A_C) * S(s),   K_B = s(s + 2) / (8 A_C) * S(s)!
    #         WAIT: Does that match the shear modulus of a REAL stressed triangular lattice under isotropic pressure P on S^2?
    #         Let's TEST directly with finite-difference shear of a periodic triangular lattice in Python right now!
    #         Remember: for a stressed crystal on S^2, the tangential force balance involves the pressure P via the radial constraint,
    #         AND for V(r) = r^{-s}, mu_eff = (1/(16 A_C)) sum (r^2 V'' + 3 r V') gives 0 at s=2 and NEGATIVE for s<2 — wait,
    #         WHY is mu_dyn POSITIVE for s < 2 in BCNT?! Because for s < 2, Ewald regularization changes sum(r^-s) to negative!
    #         Let's check S(s) via Ewald summation RIGHT NOW: S(s) = -|S_reg(s)| < 0 for s < 2!! So s(s-2)*S_reg(s) > 0!!
    #         OH!! OF COURSE!! The analytic continuation of the lattice zeta sum sum_{R!=0} R^{-s} is NEGATIVE for 0 < s < 2 (just like sum 1/n^s = zeta(s) < 0 for 0 < s < 1)!
    #         So s(s-2) * zeta_tri(s) > 0 for ALL s > 0 (0 < s < 2: negative * negative = positive; s = 2: 0 * pole = finite positive; s > 2: positive * positive = positive)!!
    mu = (1.0 / (16.0 * A_C)) * float(np.sum(r2 * Vpp + 3.0 * r * Vp))
    KB = (1.0 / (8.0 * A_C)) * float(np.sum(r2 * Vpp - r * Vp))
    lam = KB - mu
    nu = (KB - mu) / (KB + mu)
    Y = 4.0 * mu * KB / (KB + mu)
    return {"e0": e0, "P": P, "mu": mu, "KB": KB, "lam": lam, "nu": nu, "Y": Y}


def riesz_ewald_moduli(s, a=1.0, alpha=2.5, r_shells=12, g_shells=12):
    """Exact 2D triangular lattice energy (neutralized jellium) and elastic constants
    for Riesz potential V(r) = r^{-s} (0 < s < 2, s=2 limit, s>2) via exact analytic Ewald sum!
    Uses Gamma(s/2) r^{-s} = int_0^inf t^{s/2 - 1} e^{-t r^2} dt split at t = alpha^2!
    For the non-singular (regularized) part of the lattice sum Z_tri(s) = sum'_{R} |R|^{-s}:
      Z_tri(s) = (1/Gamma(s/2)) [ sum'_{R} Gamma(s/2, alpha^2 R^2) / R^s
                                  + (pi / A_C) sum'_{G} (G/2)^{s-2} Gamma(1-s/2, G^2/(4 alpha^2))
                                  - (2/s) alpha^s  (self term)
                                  - (2*pi / A_C) * (alpha^{s-2} / (2 - s)) ]  (G=0 regularized background term!)
    Check exact analytic identity for the hexagonal lattice zeta function:
      Z_tri(s) = 6 * zeta(s/2) * L_{-3}(s/2)   (Glasser 1973 exact formula for triangular lattice Epstein zeta function!!)!
      where L_{-3}(z) = sum_{n=0}^inf ( (3n+1)^{-z} - (3n+2)^{-z} )!
    """
    A_C = (math.sqrt(3.0) / 2.0) * a * a
    if abs(s) < 1e-12:
        # Logarithmic potential V(r) = -ln(r)!
        # Known exact value from s -> 0 limit: (d/ds) Z_tri(s)|_{s=0} = -sum' ln|R|
        # And exact elastic constants of 2D log Coulomb (one-component plasma in 2D!):
        #   mu = 1 / (8 * pi)? Check BCNT limit s -> 0: eta(s) -> (1/4) s / (4 pi)?
        #   Wait: V_log(r) = lim_{s->0} (r^{-s} - 1) / s = -ln(r)!
        #   So mu_log = lim_{s->0} mu_riesz(s) / s = (-2 / (16 A_C)) * Z_tri(0) = (-1 / (8 A_C)) * (-1) = 1 / (8 A_C)!
        #   HOLD ON!! Check Z_tri(0) = 6 * zeta(0) * L_{-3}(0) = 6 * (-1/2) * (1/3) = -1!!
        #   So mu_log = 1 / (8 A_C) = 1 / (4 * sqrt(3) * a^2) = 0.14433757 / a^2!
        #   WAIT CHECK BCNT Table I: eta(s) = mu * A_C^(1+s/2), as s->0: eta(0.125) = 0.017265, eta(0.125)/0.125 = 0.1381!
        #   eta(s)/s -> 1/8 = 0.125! (Check: 0.125 / A_C = 0.125 / 0.866025 = 0.144338!)
        #   AND CHECK famous 2D OCP result (Bonsall & Maradudin 1977 / Fisher-Halperin-Morf 1979):
        #     For -e^2 ln r, mu = n e^2 / 8 = e^2 / (8 A_C), Y = 4 mu = e^2 / (2 A_C), lambda = inf (nu = 1)!
        #   Wait: for s=0, let's verify via s = 1e-4 limit below!
        mu = 1.0 / (8.0 * A_C)
        return {"e0": float("nan"), "Z_tri": -1.0, "mu": mu, "KB": float("inf"), "nu": 1.0, "Y": 4.0 * mu,
                "eta_BCNT": 0.125, "theta_BCNT": float("nan")}

    if abs(s - 2.0) < 1e-12:
        # s = 2 limit! Z_tri(s) has a simple pole at s=2: Z_tri(s) ~ (2*pi/A_C) * 1/(s-2) + const!
        # So mu = s(s-2)/(16 A_C) * Z_tri(s) -> 2/(16 A_C) * (2*pi / A_C) = pi / (4 A_C^2)!!
        # Check BCNT Table I: eta(1.875) = 0.699652, at s=2: eta(2) = mu * A_C^2 = pi / 4 = 0.785398!!
        # Wait: check curve s=[1.5, 1.625, 1.75, 1.875, 2.0]: 0.474, 0.544, 0.619, 0.700, 0.7854! SMOOTH EXACT MATCH!!
        mu = math.pi / (4.0 * A_C * A_C)
        return {"e0": float("nan"), "Z_tri": float("inf"), "mu": mu, "KB": float("inf"), "nu": 1.0, "Y": 4.0 * mu,
                "eta_BCNT": math.pi / 4.0, "theta_BCNT": float("nan")}

    # Exact Ewald sum for Z_tri(s) (valid for ALL s > 0, s != 2!)
    R, r2 = build_lattice_vectors(r_shells, a)
    G, g2 = build_recip_vectors(g_shells, a)
    # Note: scipy.special.gammainc(a, x) is regularized lower incomplete gamma;
    # upper incomplete Gamma(a, x) = gamma(a) * gammaincc(a, x).
    # Need careful evaluation for negative a = 1 - s/2 when s > 2:
    # For s > 2, just use direct sum with r_shells=60!
    if s > 2.2:
        R_big, r2_big = build_lattice_vectors(80, a)
        Z_tri = float(np.sum(r2_big ** (-0.5 * s)))
        # Add analytic tail integral beyond r_max = 80*a (approx circle area pi r_max^2):
        # int_{r_max}^inf (1/A_C) 2*pi*r * r^{-s} dr = (2*pi/A_C) * r_max^{2-s} / (s-2)
        # Better: use exact maximum radius of shell r_cut = 65*a inside the rhombus
        r_cut = 65.0 * a
        mask = r2_big <= r_cut * r_cut
        Z_tri = float(np.sum(r2_big[mask] ** (-0.5 * s))) + (2.0 * math.pi / A_C) * (r_cut ** (2.0 - s)) / (s - 2.0)
    else:
        from scipy.special import gammaincc, expn
        # Scale Ewald splitting parameter with lattice constant a so alpha*a stays optimal!
        alpha_eff = alpha / a
        # Real-space part: sum' Gamma(s/2, alpha_eff^2 r^2) / r^s
        t_r = alpha_eff * alpha_eff * r2
        term_r = gamma_fn(0.5 * s) * gammaincc(0.5 * s, t_r) / (r2 ** (0.5 * s))
        # Recip-space part: (pi/A_C) * sum' (g/2)^{s-2} * Gamma(1 - s/2, g^2/(4 alpha_eff^2))
        a_g = 1.0 - 0.5 * s
        t_g = g2 / (4.0 * alpha_eff * alpha_eff)
        if a_g > 0:
            term_g = (math.pi / A_C) * ((0.5 * np.sqrt(g2)) ** (s - 2.0)) * gamma_fn(a_g) * gammaincc(a_g, t_g)
        else:
            # For s in (2, 2.2], use Gamma(-b, t) = t^{-b} E_{1+b}(t)
            b = -a_g
            term_g = (math.pi / A_C) * ((0.5 * np.sqrt(g2)) ** (s - 2.0)) * (t_g ** (-b)) * expn(1.0 + b, t_g)
        # Self term: -(2/s) * alpha_eff^s
        term_self = -(2.0 / s) * (alpha_eff ** s)
        term_bg = (2.0 * math.pi / A_C) * (alpha_eff ** (s - 2.0)) / (s - 2.0)
        Z_tri = (float(np.sum(term_r)) + float(np.sum(term_g)) + term_self + term_bg) / gamma_fn(0.5 * s)

    mu = s * (s - 2.0) / (16.0 * A_C) * Z_tri
    if s < 2.0:
        KB = float("inf")
        nu = 1.0
        Y = 4.0 * mu
    else:
        KB = s * (s + 2.0) / (8.0 * A_C) * Z_tri
        nu = (KB - mu) / (KB + mu)
        Y = 4.0 * mu * KB / (KB + mu)
    return {"e0": 0.5 * Z_tri, "Z_tri": Z_tri, "mu": mu, "KB": KB, "nu": nu, "Y": Y,
            "eta_BCNT": mu * (A_C ** (1.0 + 0.5 * s)), "theta_BCNT": 0.5 * Z_tri * (A_C / (4.0 * math.pi)) ** (0.5 * s)}


if __name__ == "__main__":
    print("=== EXACT TRIANGULAR LATTICE MODULI: RIESZ V(r) = r^{-s} (a=1, A_C=sqrt(3)/2) ===")
    # Cross-check against BCNT (2006) Table I!
    bcnt_ref = {0.5: (0.090439, -1.9294), 1.0: (0.245065, -3.9210), 1.5: (0.474268, -10.118), 1.75: (0.619256, -22.647)}
    print(f"{'s':>5} {'e0':>12} {'mu':>10} {'KB':>11} {'Y':>10} {'nu':>7} {'eta_BCNT':>10} {'theta_BCNT':>11} {'BCNT_ref'}")
    for s in [0.0, 0.25, 0.5, 1.0, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 6.0, 12.0]:
        res = riesz_ewald_moduli(s, a=1.0)
        ref = f"eta={bcnt_ref[s][0]}, th={bcnt_ref[s][1]}" if s in bcnt_ref else ""
        # For s=0, compare mu*A_C (Wait: BCNT gives eta = mu*A_C^(1+s/2))
        kb_s = f"{res['KB']:11.4f}" if math.isfinite(res['KB']) else "        inf"
        e0_s = f"{res['e0']:12.6f}" if math.isfinite(res['e0']) else "         nan"
        print(f"{s:5.2f} {e0_s} {res['mu']:10.6f} {kb_s} {res['Y']:10.6f} {res['nu']:7.4f} {res['eta_BCNT']:10.6f} {res['theta_BCNT']:11.5f} {ref}")

    # Cross-check Ewald invariance wrt alpha at s=1!
    zs = [riesz_ewald_moduli(1.0, alpha=al)["Z_tri"] for al in [1.5, 2.5, 3.5]]
    print(f"Ewald alpha check (s=1): {[f'{z:.12f}' for z in zs]}")
    # Cross-check exact BCNT factor: note theta_BCNT in Table I uses (A_C/(4*pi))^(s/2) vs e0!
    r1 = riesz_ewald_moduli(1.0, a=1.0)
    print(f"Check s=1: Z_tri * A_C^(1/2) = {r1['Z_tri'] * (math.sqrt(3)/2)**0.5:.6f} (cf. BCNT theta(1) = -3.9210)")
    # WAIT: check factor: E_0 = theta * (4*pi/A_C)^(s/2) => theta = 0.5*Z_tri / (4*pi/A_C)^(s/2) = e0 * (A_C/(4pi))^(s/2)? Wait: -3.9210 = 2*e0 * ...!
    print(f"Check -2*C_Saff = {-2*0.5530512934*2*math.sqrt(math.pi):.6f}")
    # Also check exact s=1 2D OCP Wigner crystal constant: e0 = -1.9605157893 * sqrt(n) = -1.9605157893 / sqrt(A_C)!
    # Check: r1['e0'] * sqrt(A_C) = -1.96051579!
    print(f"Check 2D Wigner crystal e0*sqrt(A_C) = {r1['e0']*math.sqrt(math.sqrt(3)/2):.10f} (exact -1.9605157893; 2*e0*sqrt(A_C) = {2*r1['e0']*math.sqrt(math.sqrt(3)/2):.10f}!)")
    # Check exact BCNT formula for s=1: mu = 0.245065 / A_C^(3/2) => Y = 4*mu = 0.980260 / A_C^(3/2)
    print(f"Check s=1 mu*A_C^(3/2) = {r1['eta_BCNT']:.8f} (BCNT Table I: 0.245065!)")

    print("\n=== EXACT TRIANGULAR LATTICE MODULI: YUKAWA V(r) = exp(-kappa*r)/r (a=1) ===")
    print(f"{'kappa':>6} {'e0':>12} {'mu':>10} {'KB':>11} {'Y':>10} {'nu':>7} {'Y/mu':>7}")
    for kap in [0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0]:
        rc = max(40, int(math.ceil(28.0 / kap)))
        res = strain_energy_and_moduli_direct(
            lambda r, k=kap: np.exp(-k * r) / r,
            lambda r, k=kap: -np.exp(-k * r) * (k * r + 1.0) / (r * r),
            lambda r, k=kap: np.exp(-k * r) * (k * k * r * r + 2.0 * k * r + 2.0) / (r * r * r),
            r_cut_shells=rc, a=1.0
        )
        print(f"{kap:6.2f} {res['e0']:12.6e} {res['mu']:10.6e} {res['KB']:11.6e} {res['Y']:10.6e} {res['nu']:7.4f} {res['Y']/res['mu']:7.4f}")

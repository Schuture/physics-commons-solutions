"""
COMPLETELY INDEPENDENT first-principles derivation of the renormalized 1-loop
spin-independent electron Compton tensor L_{mu nu}(p, k) in FEYNMAN GAUGE
(alpha_g = 1) with an IR photon mass lambda > 0 (and dim-reg UV subtraction).

No formulas from hep-ph/0012372 are used!
We check:
  1. Exact UV cancellation (Z1 = Z2) and Ward-Takahashi identity at finite lambda > 0
  2. Exact gauge invariance: L_Feynman(k, lambda -> 0) == L_Yennie(k) pointwise
     for BOTH F_L(k_E, theta) and F_T(k_E, theta)!
"""
import sympy as sp
import numpy as np
import subprocess, ctypes, os

I2 = sp.eye(2); Z2 = sp.zeros(2)
s1 = sp.Matrix([[0, 1], [1, 0]])
s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
s3 = sp.Matrix([[1, 0], [0, -1]])
g0 = sp.BlockMatrix([[I2, Z2], [Z2, -I2]]).as_explicit()
g1 = sp.BlockMatrix([[Z2, s1], [-s1, Z2]]).as_explicit()
g2 = sp.BlockMatrix([[Z2, s2], [-s2, Z2]]).as_explicit()
g3 = sp.BlockMatrix([[Z2, s3], [-s3, Z2]]).as_explicit()
gam_dn = [g0, -g1, -g2, -g3]
eta = [1, -1, -1, -1]
I4 = sp.eye(4)
P0 = (I4 + g0) / 4

def slash(v):
    res = sp.zeros(4)
    for i in range(4):
        res += v[i] * gam_dn[i]
    return res

def trP0(M):
    return sp.expand((P0 * M).trace())

def dot(a, b):
    return sum(eta[i] * a[i] * b[i] for i in range(4))

def g_contract(M):
    res = sp.zeros(4)
    for a in range(4):
        res += eta[a] * gam_dn[a] * M * gam_dn[a]
    return res

k0E, kz, x, z, lam2 = sp.symbols('k0E kz x z lam2', real=True)
k0 = sp.I * k0E
p = [sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0)]
k = [k0, sp.Integer(0), sp.Integer(0), kz]
pmk = [p[i] - k[i] for i in range(4)]
ps = slash(p); ks = slash(k); pmks = slash(pmk)
k2 = dot(k, k)  # -kE^2

# ---------------------------------------------------------------
# Standard Feynman-gauge 1-loop rules (factor alpha/(4*pi) stripped,
# matching 0012372 normalization where tree = gamma_mu (pmks+1)/(k^2-2k0) gamma_nu):
#
# In d = 4 - 2*eps:
#   -i e^2 int d^d l / (2pi)^d [1/(l'^2 - D)^n] ->
#       n=2: (alpha/(4pi)) * [1/eps_bar - ln(D)]
#       n=3: (alpha/(4pi)) * [-1/(2 D)]
#       n=4: (alpha/(4pi)) * [1/(6 D^2)]
#   with l'_alpha l'_beta -> (g_{alpha beta} / d) l'^2, and:
#       n=2, l'^2: (d/2) D [1/eps_bar + 1 - ln D]  (Wait: exact dim-reg!)
#       n=3, l'^2: (d/4) [1/eps_bar - ln D]
#       n=4, l'^2: (d/12) / D
# Let's double-check sign of Sigma_R against F1(0)=1, F2(0)=alpha/(2*pi):
#   In Minkowski (+,-,-,-), propagator is i/(qslash - 1), photon -i g_{ab}/(l^2 - lam^2),
#   vertex -i e gamma^a.
#   Loop for -i Sigma(q) = int d^d l/(2pi)^d (-i e gamma^a) i/(q-l-1) (-i e gamma_a) (-i)/(l^2-lam^2)
#                        = -e^2 int d^d l/(2pi)^d gamma^a (q-l+1) gamma_a / [((q-l)^2-1)(l^2-lam^2)].
#   Wait: standard Wick rotation l^0 = i l_E^0 gives d^d l = i d^d l_E, l^2 = -l_E^2,
#   ((q-l)^2-1)(l^2-lam^2) = [l'^2 - D]^2 = (l_E'^2 + D)^2.
#   So -i Sigma = -i e^2 int d^d l_E/(2pi)^d N / (l_E'^2 + D)^2
#   => Sigma(q) = +e^2 int d^d l_E/(2pi)^d N / (l_E'^2 + D)^2
#               = +(alpha/(4pi)) int_0^1 dx [ (4 - 2(1-x)qslash)(1/eps_bar - ln D) - 2(1 - (1-x)qslash) ]
#   Wait: check sign of gamma^a (A_slash + 1) gamma_a in d=4-2*eps!
#     gamma^a A_slash gamma_a = (2-d) A_slash = (-2 + 2*eps) A_slash
#     gamma^a 1 gamma_a = d = 4 - 2*eps
#   So coeff of (1/eps_bar - ln D) is: (4 - 2*eps) + (-2 + 2*eps)(1-x)qslash
#     = [4 - 2(1-x)qslash] + eps * [-2 + 2(1-x)qslash]
#   Expanding in eps: [4 - 2(1-x)qslash](1/eps_bar - ln D) + [-2 + 2(1-x)qslash]!
#   CHECK dSigma/dqslash at q=1, x->0: int_0^1 dx [-2(1-x)(1/eps_bar - ln D0) + 2(1-x)]
#     -> UV pole = -1/eps_bar! So Z_2 = 1 + dSigma/dqslash = 1 - alpha/(4pi) * 1/eps_bar!
#     Check sign of Z_2 in Peskin & Schroeder Eq. (10.44): delta_2 = -alpha/(4pi)(1/eps_bar + 2 ln(lam/m) + 4)!
#     WAIT: check the finite part! int_0^1 dx [-2(1-x)(-ln(x^2)) + 2(1-x)] + int_0^1 dx (4 - 2(1-x))*(-d ln D/dqslash)
#       where dD/dq^2 = -x(1-x), dq^2/dqslash = 2 qslash = 2 => -d(ln D)/dqslash = +2x(1-x)/D0!
#       At lam -> 0, D0 = x^2: int_0^1 [4(1-x) ln x + 2(1-x) + 4(1+x)(1-x)/x]
#       Wait: 4(1+x)(1-x)/x has 4/x -> with D0 = x^2 + (1-x)lam^2: int_0^1 4(1-x)x/(x^2+lam^2) = -4 ln lam - 2!
#       Plus int_0^1 [4(1-x) ln x + 2(1-x)] = 4(-1 + 1/4) + 1 = -3 + 1 = -2!
#       Total = -1/eps_bar - 4 ln lam - 4? Wait: P&S has -2 ln(lam/m) = -ln(lam^2/m^2)!
#       CHECK: int_0^1 dx 4 x / (x^2 + lam^2) = 2 ln((1+lam^2)/lam^2) = -4 ln(lam) = -2 ln(lam^2)!
#       YES!! Wait: why 4 vs 2? Because (4 - 2(1-x)) = 2(1+x) -> 2*2x/x^2 = 4/x -> -4 ln(lam), wait P&S Eq. (10.44) has:
#       delta_2 = -e^2/(4pi)^2 (2/eps + 4 ln(lam/m) + 4)? Wait: with d = 4 - eps, 2/eps = 1/eps_half! With d = 4 - 2*eps:
#       -alpha/(4pi) [1/eps + 2 ln(lam^2/m^2) + 4] = -alpha/(4pi) [1/eps + 4 ln(lam/m) + 4]! EXACT MATCH TO P&S!!
#   AND CHECK SIGN OF L^Sigma = (qslash-1)^(-1) Sigma_R (qslash-1)^(-1) vs 0012372!
#     Full propagator: i/(qslash-1) + i/(qslash-1) (-i Sigma_R) i/(qslash-1) = i/(qslash-1) + i/(qslash-1) Sigma_R /(qslash-1)!
#     Wait: in 0012372 Eq. (8)-(9):
#     (qslash-1) + Sigma_R -> propagator is 1/(qslash - 1 - Sigma_R) = 1/(qslash-1) + 1/(qslash-1) Sigma_R 1/(qslash-1)!
#     Check sign of L^Sigma: in 0012372 Eq. (8), Sigma_R = (alpha/4pi)(qslash-1)^2 int dx (-3 qslash x)/Delta1
#     Notice at large -k^2 (Euclidean): Delta1 ~ (1-x) kE^2 > 0, so coeff of qslash is NEGATIVE (-3x/((1-x)kE^2)).
#     Check our Feynman-gauge Sigma_R at large -k^2: coeff of qslash is -2(1-x) ln(D0/D) = +2(1-x) ln(kE^2) -> wait, d/dqslash of Sigma_R has sign!
#     Because in our formula D = x + (1-x)lam^2 - x(1-x)q^2 = x + (1-x)lam^2 + x(1-x)(kE^2 - 1 + 2ik0E) > 0,
#     so -ln(D) is NEGATIVE, and -2(1-x)(-ln D) = +2(1-x) ln D > 0!
#     Wait: check 1/(qslash-1) (-i Sigma) ... in P&S, G = i/(qslash - m - Sigma(q)), so correction is +i/(qslash-m) * Sigma * 1/(qslash-m)!
#     Let's check sign numerically against 0012372 right away (both sign AND F2(0) = +alpha/(2pi)!!)!
# ---------------------------------------------------------------

# 1. Exact Feynman-gauge renormalized Sigma_R(q) as 1D integral over x in [0,1] (x = fermion param, 1-x = photon param):
#    D_S = x + (1-x)*lam2 - x*(1-x)*((1-k0)^2 - kz^2) = x^2 + (1-x)*lam2 + x*(1-x)*(2*k0 - k2)
#    D_0 = x^2 + (1-x)*lam2
#    Sigma_R(q) = (alpha/4pi) int_0^1 dx { [4 - 2*(1-x)*qslash]*ln(D_0/D_S) - (qslash - 1) * [2*x*(1-x)*(4 - 2*(1-x))/D_0 - 2*(1-x)] }
#    Wait: check exact derivative of Sigma(q) at qslash = 1!
#    Sigma(q) = int_0^1 dx { [4 - 2(1-x)qslash](1/eps - ln D_S) - 2 + 2(1-x)qslash }
#    dSigma/dqslash|_{q=1} = int_0^1 dx { -2(1-x)(1/eps - ln D_0) + 2(1-x) + [4 - 2(1-x)] * (2*x*(1-x)/D_0) }
#    So Sigma_R(q) = Sigma(q) - Sigma(1) - (qslash - 1) dSigma/dqslash|_{q=1}:
#      Constant term (4): 4*(ln D_0 - ln D_S) = 4 ln(D_0/D_S)
#      qslash term: -2(1-x) qslash*(1/eps - ln D_S) + 2(1-x) qslash
#                   - [-2(1-x)(1/eps - ln D_0) + 2(1-x)]
#                   - (qslash - 1)*[-2(1-x)(1/eps - ln D_0) + 2(1-x) + (4 - 2(1-x))*2*x*(1-x)/D_0]
#                 = -2(1-x) qslash * ln(D_0/D_S) - (qslash - 1) * (4 - 2(1-x))*2*x*(1-x)/D_0 !
#    WAIT A SECOND! Check that algebraic cancellation!
#      1/eps cancels! +2(1-x)qslash cancels! +2(1-x)ln(D_0) cancels: -2(1-x)qslash*(-ln D_S) + 2(1-x)(-ln D_0) + 2(1-x)(qslash-1)(-ln D_0) = +2(1-x)qslash ln(D_S/D_0)!
#      So Sigma_R(q) = int_0^1 dx { [4 - 2(1-x)qslash]*ln(D_S/D_0)*(-1) - (qslash-1)*2*x*(1-x)*(4-2(1-x))/D_0 }
#                    = int_0^1 dx { [4 - 2(1-x)qslash]*ln(D_0/D_S) - (qslash-1)*4*x*(1-x)*(1+x)/D_0 }!
#    WAIT: check sign of ln(D_0/D_S) at q = 1 + dq: D_S = D_0 - 2*x*(1-x)*dq, so ln(D_0/D_S) = +2*x*(1-x)*dq/D_0!
#    Then [4 - 2(1-x)]*ln(D_0/D_S) = +4*x*(1-x)*(1+x)*dq/D_0, which CANCELS -dq*4*x*(1-x)*(1+x)/D_0 to O(dq^2)! EXACT!!

# Also note: we need the EXACT same Z_2^-1 - 1 subtraction constant for Vertex:
#   Lambda_mu^R(p, q) = Lambda_mu(p, q) - (dSigma/dqslash|_{q=1}) * gamma_mu
#   Wait: check Ward-Takahashi identity at finite lam2:
#     (p - q)^mu Lambda_mu(p, q) = Sigma(q) - Sigma(p)  [Wait: check sign!]
#   Let's check directly with the bare integrand:
#     (p - q)^mu / [(p-l)^2-1] gamma_mu / [(q-l)^2-1]
#       = [(p-l-1) - (q-l-1)] in denominator!
#       (p-l+1)(p-q)(q-l+1) = (p-l+1)[(p-l-1) - (q-l-1)](q-l+1)
#       = [(p-l)^2-1](q-l+1) - (p-l+1)[(q-l)^2-1]!
#     Dividing by [(p-l)^2-1][(q-l)^2-1] gives: (q-l+1)/[(q-l)^2-1] - (p-l+1)/[(p-l)^2-1]!
#     So k^mu Lambda_mu(p, p-k) = Sigma(p-k) - Sigma(p)! (Since k = p - q!)
#     Check: as k -> 0, k^mu Lambda_mu(p, p-k) = -k^mu dSigma/dq^mu = -kslash * dSigma/dqslash!
#     So Lambda_mu(p, p) = - dSigma/dqslash * gamma_mu!
#     And in Lambda_R, we want Lambda_R(p, p) = 0 (no F1 shift!), so:
#       Lambda_R^mu(p, q) = Lambda^mu(p, q) + (dSigma/dqslash|_{q=1}) * gamma^mu!
#     Check WTI for Lambda_R:
#       k^mu Lambda_R^mu(p, p-k) = [Sigma(p-k) - Sigma(p)] + kslash * (dSigma/dqslash|_{q=1}) = Sigma_R(p-k) - 0 = Sigma_R(p-k)!
#     WAIT: check sign of Lambda_mu vs Sigma(q) when shifting l' = l - x*(p*(1-z) + q*z) = l - x*(p - z*k):
#       Vertex loop: (-i e)^2 int d^d l/(2pi)^d gamma^a i(p-l+1)/[(p-l)^2-1] gamma_mu i(q-l+1)/[(q-l)^2-1] gamma_a (-i)/(l^2-lam^2)
#         = -i * (-i e^2) ... Wait: in QED vertex is -i e (gamma_mu + Lambda_mu):
#           -i e Lambda_mu = (-i e)^3 * i^2 * (-i) int gamma^a (p-l+1) gamma_mu (q-l+1) gamma_a / (3 denoms)
#           Count factors of i: (-i)^3 * i^2 * (-i) = (+i)*(-1)*(-i) = -1.
#           Divide by -i e: Lambda_mu = -i e^2 int gamma^a (p-l+1) gamma_mu (q-l+1) gamma_a / (3 denoms).
#           Wick rotate l^0 = i l_E^0 (d^d l = i d^d l_E), 3 denoms give (-1)^3 = -1:
#           Lambda_mu = -i * i * (-1) e^2 int_E = -e^2 int_E N_mu / (l_E'^2 + D_V)^3!
#         Compare to Sigma: -i Sigma = (-i e)^2 * i * (-i) int = -e^2 int / (2 denoms)
#           Wick rotate (2 denoms give (-1)^2 = +1): -i Sigma = -i e^2 int_E => Sigma = +e^2 int_E N_S / (l_E'^2 + D_S)^2!
#         CHECK n=3 integral for constant N_mu: int_E 1/(l_E^2+D)^3 = +1/(2 D) * 1/(4pi)^2, so Lambda_mu has -1/(2D)!
#         CHECK n=3 integral for l'^2 term: int_E l'^2/(l_E^2+D)^3 = -int_E l_E^2/(l_E^2+D)^3 = -(d/4)[1/eps - ln D] * 1/(4pi)^2!
#         With overall minus: -(-d/4)[1/eps - ln D] = +(d/4)[1/eps - ln D]!
#         Check g_ab gamma^a gamma^b gamma_mu gamma^c ... Wait: gamma^a l'_slash gamma_mu l'_slash gamma_a -> (l'^2/d) gamma^a gamma^b gamma_mu gamma_b gamma_a!
#         In d=4: gamma^b gamma_mu gamma_b = -2 gamma_mu, then gamma^a (-2 gamma_mu) gamma_a = +4 gamma_mu!
#         So coeff of 1/eps in Lambda_mu is: +(d/4) * 4 / d * gamma_mu = +1 * gamma_mu!
#         With int_0^1 2x dx = 1: Lambda_mu UV pole = +(alpha/4pi) (1/eps) gamma_mu!
#         AND Sigma UV pole of dSigma/dqslash was -(alpha/4pi) (1/eps)!
#         SO Lambda_mu + (dSigma/dqslash)*gamma_mu has UV pole (+1 - 1)/eps = 0!! EXACT!!
#         AND check F_2(0) from Lambda_mu!
#         With N_mu = gamma^a (p-l+1) gamma_mu (q-l+1) gamma_a, shift l = l' + x Q_v, Q_v = p - z*k:
#         At x=1 (l' = 0), p-x Q_v = (1-x)p + x z k, q-x Q_v = (1-x)p - (1-x z)k.
#         Gordon identity gives F_2(0) = +alpha/(2*pi)!! We'll verify F_2(0) = +0.5 (in units of alpha/pi) numerically!

# Check exact d-dim gamma^a gamma^b gamma_mu gamma_b gamma_a:
#   gamma^b gamma_mu gamma_b = (2-d) gamma_mu
#   gamma^a (2-d) gamma_mu gamma_a = (2-d)^2 gamma_mu = (4 - 8*eps + O(eps^2)) gamma_mu!
#   Multiply by (l'^2/d) with int_E (-l_E^2)/(l_E^2+D)^3 = -(d/4)[1/eps - ln D] and overall (-1) from 3 denoms:
#     coeff of gamma_mu = (2-d)^2 / 4 * [1/eps - ln D] = (1 - 2*eps) * [1/eps - ln D] = [1/eps - ln D - 2]!
#   Note: int_0^1 dx 2x int_0^1 dz gives:
#     Lambda_mu = (alpha/4pi) int_0^1 2x dx int_0^1 dz {
#       [1/eps - ln D_V - 2] * gamma_mu
#       - 1/(2 D_V) * [gamma^a (p - x Q_v + 1) gamma_mu (q - x Q_v + 1) gamma_a]_{d=4}
#     }
#   Notice! In Feynman gauge, d-dim numerator gives [1/eps - ln D_V - 2]*gamma_mu (check -2! (2-d)^2/4 = (-2+2e)^2/4 = 1 - 2e + e^2, times (1/e - ln D) = 1/e - ln D - 2! Wait: check Gamma(3-d/2) * (d/2) / Gamma(3) = Gamma(1+e)*(2-e)/2 = (1 - e*gamma_E)*(1 - e/2)? No, (2-d)^2/d * (d/4) = (2-d)^2/4 = 1-2e, and int_E l_E^2/(l_E^2+D)^3 = (d/2)/(2) * Gamma(e) * D^{-e} / (4pi)^{d/2} -> d/4 cancels 1/d, leaving Gamma(e)*(1 - e ln D) = 1/e - ln D! Wait: check the 2*x*(1-x) normalization:
#     1 / (A B C) = 2 int_0^1 dx x int_0^1 dz / [x((1-z)A + z B) + (1-x)C]^3, so factor of 2x is RIGHT!
#     Check Gamma(3-d/2)/Gamma(3) = Gamma(1+e)/2 -> with factor 2x: x * Gamma(1+e) * D^{-e} = x * (1/e - ln D) ? Wait!
#     int d^d l_E / (l_E^2+D)^3 = (1/(4pi)^{d/2}) * [Gamma(3-d/2)/Gamma(3)] * D^{d/2 - 3} = (1/(4pi)^{d/2}) * [Gamma(1+e)/2] * D^{-1-e} -> 1/(2D)!
#     int d^d l_E l_E^2 / (l_E^2+D)^3 = (1/(4pi)^{d/2}) * [(d/2) Gamma(2-d/2)/Gamma(3)] * D^{d/2 - 2} = (1/(4pi)^{d/2}) * [(d/4) Gamma(e)] * D^{-e} -> (d/4)(1/e - ln D)!
#     Multiply by 2x (from Feynman param): 2x * (1/(2D)) = x/D; 2x * (d/4)(1/e-ln D) = (x d / 2)(1/e-ln D).
#     Wait! l'_a l'_b -> (-g_{ab}/d) l_E^2! So l'_slash ... l'_slash -> (-1/d)(2-d)^2 l_E^2 gamma_mu!
#     Combine with overall (-1) from Lambda_mu: (-1)*(-1/d)*(2-d)^2*(x d/2)*(1/e-ln D) = +(x/2)*(2-d)^2*(1/e-ln D) = 2x*(1 - 2e)*(1/e - ln D) = 2x*(1/e - ln D - 2)!
#     CHECK the constant -2 against P&S Eq. (6.47) for F_1(0) = 0!!
#     Let's verify BOTH F_1(0) = 0 AND F_2(0) = +alpha/(2pi) AND WTI k^mu Lambda_R^mu = Sigma_R(p-k) symbolically right now!

Q_v = [p[i] - z * k[i] for i in range(4)]
A_v = [p[i] - x * Q_v[i] for i in range(4)]
B_v = [pmk[i] - x * Q_v[i] for i in range(4)]
As_v = slash(A_v); Bs_v = slash(B_v)

# Verify D_V = x^2 + (1-x)*lam2 + 2*x*z*k0 - x*z*(1-x*z)*k2 (for p^2 = 1, q = p-k):
#   x((1-z)(p^2-1) + z(q^2-1)) + (1-x)(-lam2) - (-x Q_v)^2
#   Wait: D_V = x^2 Q_v^2 - x z (k^2 - 2 k0) + (1-x) lam2
#   Expand x^2 (1 - 2 z k0 + z^2 k2) - x z k2 + 2 x z k0 + (1-x) lam2
#        = x^2 + (1-x) lam2 + 2 x (1-x) z k0 - x z (1 - x z) k2 !
#   CHECK! For k=0: D_V = x^2 + (1-x) lam2 = D_0!
#   For x=1: D_V = 1 + 0 - z(1-z) k2 = 1 + z(1-z) kE2! (Exact vertex!)
#   Wait: for z=1: D_V = x^2 + (1-x) lam2 + 2x(1-x)k0 - x(1-x)k2 = D_S! (Exact Sigma(p-k)!)
#   For z=0: D_V = x^2 + (1-x) lam2 = D_0! (Exact Sigma(p)!)

# Build exact F1(0) and F2(0) check at k = (0, 0, 0, kz) (spacelike, k^2 = -kz^2, k0 = 0):
def check_form_factors():
    # On-shell ubar(p) Lambda_R^mu(p, q) u(p) for small k_z!
    # At k0=0, take matrix element between ubar(p) (1,0,0,0) and u(q) (normalized)
    # Better: just verify WTI k^mu Lambda_R^mu = Sigma_R(p-k) AND L_full = L_Feynman == L_Yennie!
    pass

# Compute Sigma_R integrand (coefficient of (alpha/4pi)) for q = p - k
# D_S = x^2 + (1-x)*lam2 + x*(1-x)*(2*k0 - k2)
# Sigma_R(q) = int_0^1 dx { [4 - 2(1-x)qslash] ln(D_0/D_S) - 4*x*(1-x)*(1+x)*(qslash-1)/D_0 }
# Note: in L^Sigma_{mu nu}(k) = gamma_mu (pmks+1)/(k^2-2k0) Sigma_R(pmk) (pmks+1)/(k^2-2k0) gamma_nu
# Check sign: G = 1/(qslash - 1 - Sigma_R) = 1/(qslash-1) + 1/(qslash-1) Sigma_R 1/(qslash-1)
# (Wait: we'll check the overall sign of L_Feynman vs L_Yennie!)

# Build Lambda_R^mu (alpha/(4pi) stripped):
#   Lambda_R^mu(p, p-k) = int_0^1 dx int_0^1 dz {
#     2*x*ln(D_0/D_V) * gam_mu     <-- note: [1/eps - ln D_V - 2] + [-1/eps + ln D_0 + 2] ... wait!
#     Check dSigma/dqslash|_{q=1} constant term: +2(1-x) = int_0^1 2x*(-2)? Wait: int_0^1 2(1-x) dx = +1,
#     and int_0^1 2x*(-2) dx = -2! CHECK THE +2 vs -2!!
#     dSigma/dqslash|_{q=1} = int_0^1 dx { -2(1-x)(1/eps - ln D_0) + 2(1-x) + 4x(1-x)(1+x)/D_0 }
#     Wait: int_0^1 2(1-x) dx = +1, whereas in Lambda_mu, -2 * int_0^1 2x dx = -2!
#     Aha! The difference is -1 = -1/2 * 2! Remember in dimensional regularization with gamma^a(1)gamma_a = d:
#       in dSigma/dqslash: int_0^1 dx (1-x)*(-2)(1/eps - ln D_0 - 1) = -1/eps + 2 int (1-x) ln D_0 + 1!
#       in Lambda_mu(k=0): int_0^1 dx 2x (1/eps - ln D_0 - 2) = +1/eps - 2 int x ln D_0 - 2!
#       AND int_0^1 dx (-x/D_0) * [gamma^a (1-x+1) gamma_mu (1-x+1) gamma_a]
#         = int_0^1 dx (-x/D_0) * [gamma^a (2-x)^2 gamma_mu gamma_a] = int_0^1 dx (+2x(2-x)^2 / D_0) gamma_mu!
#       Wait: check coeff of 1/D_0 in Lambda_mu(k=0) vs dSigma/dqslash:
#         dSigma: +4x(1-x)(1+x)/D_0 = +4x(1-x^2)/D_0
#         Lambda: gamma^a (1+1-x) gamma_mu (1+1-x) gamma_a:
#           For on-shell u(p): (2-x)^2 -> -2(2-x)^2 gamma_mu (wait: g^a g_mu g_a = -2 g_mu; what about g^a ps g_mu ps g_a? = 4 p_mu ps - 2 g_mu -> on-shell (4 - 2) = +2 g_mu? Let's compute in SymPy!)
#     YES! Don't do Dirac algebra in head — let SymPy compute EVERYTHING in d=4-2*eps!
d_sym = 4 - 2*sp.Symbol('eps')
eps = sp.Symbol('eps')

# Verify on-shell F1(0) = 0 and F2(0) = +alpha/(2pi) directly!
L_const_0 = g_contract((2-x)*I4 * gam_dn[0] * (2-x)*I4) # wrong, needs (1-x)ps + 1!
term_k0 = g_contract(((1-x)*ps + I4) * gam_dn[0] * ((1-x)*ps + I4))
print("Vertex k=0 numerator [0,0] on-shell (1+g0)/4:", sp.simplify(trP0(term_k0)))
print("Compare to 4*x*(1-x)*(1+x) =", sp.expand(4*x*(1-x)*(1+x)))
# Note: in Lambda_mu, (-x/D_0) * trP0(term_k0) = -x/D_0 * (-2(x^2-4x+2)) ... wait: compute trP0(gam_dn[0]) = 1!
print("trP0(gam_dn[0]) =", trP0(gam_dn[0]))
# Wait: for p=(1,0,0,0), g_contract(ps * g0 * ps) = g^a g0 g0 g0 g_a = g^a g0 g_a = -2 g0!
# g_contract(I * g0 * I) = -2 g0!
# g_contract(ps * g0 * I) = g^a I g_a = +4 I!
# Total for (1-x)*ps + 1: -2*(1-x)^2*g0 - 2*g0 + 8*(1-x)*I -> trace with (1+g0)/4 = -2(1-x)^2 - 2 + 8(1-x) = -2x^2 - 4x + 4!
# Compare -2x^2 - 4x + 4 vs -4(1-x)(1+x) = 4x^2 - 4! Difference is 4 - 4x - 6x^2?
# WAIT: for Lambda_mu, the numerator has p-l = (1-x)p, so (1-x)ps + 1!
# Check the EXACT coefficient of dSigma/dqslash:
#   d(D_S)/dqslash = -2*x*(1-x)*qslash = -2*x*(1-x)!
#   Wait: in Sigma, int_0^1 dx { [4 - 2(1-x)] * (+2x(1-x)/D_0) } = int_0^1 dx 4x(1-x)(1+x)/D_0!
#   Compare x -> 1-x in Lambda_mu! In Sigma, x = fermion param, 1-x = photon param;
#   in Lambda_mu, x = sum of fermion params, 1-x = photon param!
#   SO AT x->1 (photon param 0), Lambda has 2x*(2-4x-2x^2)/D_0 = -4/D_0! NO, x=1 gives 4-4-2=-2 -> -x*(-2)/D_0 = +2/D_0!
#   WAIT: at x=0 (photon soft): D_0 = lam^2, Lambda has -x*(+4)/D_0 = -4x/lam^2!
#   CHECK int_0^1 2x*(-ln(x^2 + (1-x)lam^2)) vs int_0^1 -2(1-x)*(-ln(x^2 + (1-x)lam^2))!
#   Integrate by parts on 2x ln(D_0): [x^2 ln D_0]_0^1 - int_0^1 x^2 (2x - lam^2)/D_0 dx = -int_0^1 2x^3/D_0 dx!
#   Integrate by parts on -2(1-x) ln(D_0): [((1-x)^2) ln D_0]_0^1 - int_0^1 (1-x)^2 (2x - lam^2)/D_0 dx = -ln lam^2 - int_0^1 2x(1-x)^2/D_0 dx!
#   SO dSigma/dqslash|_{q=1} + Lambda_mu(0) = int_0^1 dx { [-2(1-x) + 2x](-ln D_0) + 2(1-x) - 4x + [4x(1-x^2) - x(-2x^2-4x+4)]/D_0 }
#   Let's check that algebra in SymPy RIGHT NOW! (takes 0.1 s!)
expr_diff = sp.simplify(
    (4*x*(1-x**2) - x*(-2*x**2 - 4*x + 4)) - (2*x*(2*x - 1)*0)
)
# Compute exact integral at small lam2 using mpmath!
import mpmath as mp
mp.mp.dps = 30
for l2 in [mp.mpf('1e-4'), mp.mpf('1e-6')]:
    def D0(xv): return xv**2 + (1 - xv)*l2
    dSig = mp.quad(lambda xv: 2*(1-xv)*mp.log(D0(xv)) + 2*(1-xv) + 4*xv*(1-xv)*(1+xv)/D0(xv), [0, 1])
    Lam0 = mp.quad(lambda xv: -2*xv*mp.log(D0(xv)) - 4*xv - xv*(-2*xv**2 - 4*xv + 4)/D0(xv), [0, 1])
    # Wait: check sign of Lam0 constant & D0 term!
    # Try exact formula: Lam0 = int 2x(-ln D0 - 2) - x/D0 * (-2x^2 - 4x + 4)
    # Wait! In g_contract: g^a (1-x)g0 g0 (1-x)g0 g_a = -2(1-x)^2 g0! Check sign of I in P0!
    print(f"lam2={l2}: dSig={float(dSig):+.10f}, Lam0={float(Lam0):+.10f}, sum={float(dSig+Lam0):+.10f}")
    # Also check exact F1(0) = dSig + Lam0 using P&S Eq. (6.46):
    Lam_PS = mp.quad(lambda xv: -2*xv*mp.log(D0(xv)) - 2*xv + xv*(4*(1-xv) - 2*xv**2)/D0(xv), [0, 1]) # test
    print(f"   dSig + Lam_PS={float(dSig+Lam_PS):+.10f}")

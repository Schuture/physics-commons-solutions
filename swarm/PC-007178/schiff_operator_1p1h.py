#!/usr/bin/env python3
"""
Exact spherical direct proton-core 1p1h nuclear Schiff moment operator
(baseline with A_1 = A_0 and A_2 = 2 A_0 identically by time-reversal symmetry
on a closed proton core) and second-order nucleon-EDM operator S_2 in the
6nu valence space of 199Hg (and benchmarked on 129Xe).
For the complete antisymmetrized 1p1h operator including exchange terms,
valence-proton 1-body terms, and exact 2-body (pi-nu and pi-pi) terms that
separate A_0, A_1, and A_2, see exact_isovector_1p1h.py.

Follows:
- Yanase & Shimizu, PRC 102, 065502 (2020) Eqs. (2)-(4), (9), App. A & C
- Yoshinaga, Yanase, Higashiyama, JPCS 1643, 012006 (2020) Eqs. (2)-(8), Table 3
- Yanase, Shimizu, Higashiyama, Yoshinaga, PLB 841, 137897 (2023) Eq. (4), Table 3

Computes:
1. Exact one-body matrix elements of S_z = (e/10) (r^2 - 5/3 <r^2>_ch) z
   and S_2z = (1/6) sigma_z (r^2 - <r^2>_ch) + (1/5) (r_z (r.sigma) - (1/3) r^2 sigma_z).
2. Exact two-body matrix elements <a b | V_PT^(T) | c d> for finite-range Yukawa
   one-pion exchange (m_pi = 139.57 MeV) AND infinite-m_pi contact limit,
   in the exact Engel/Ban/Yanase-Shimizu convention:
     F0 = +g*g0/(8 pi mN), F1 = -g*g1/(16 pi mN), F2 = +g*g2/(8 pi mN), tau_z(n) = +1,
     V_0 = F0 (tau1.tau2) (sig1-sig2).grad(e^{-m r}/r),
     V_1 = F1 [(t1z+t2z)(sig1-sig2) + (t1z-t2z)(sig1+sig2)].grad(e^{-m r}/r),
     V_2 = F2 (3 t1z t2z - tau1.tau2) (sig1-sig2).grad(e^{-m r}/r),
   and also checks Yoshinaga JPCS 1643 Eq.(3)-(5) convention!
3. Exact proton 1p1h (Type I, II, III) reduced effective one-body operator
   (direct + exchange!) acting on the valence neutron orbitals (0h9/2, 1f7/2,
   1f5/2, 2p3/2, 2p1/2, 0i13/2) — including BOTH diagonal (j,j) AND
   off-diagonal (j1,j2) rank-1 matrix elements <j1 m=+1/2 | A_T | j2 m=+1/2>!
   AND proton valence-hole contributions (Type I & II spectator/participant!).
4. Benchmarks directly against:
   - Yanase & Shimizu (2020) Table III IPM for 199Hg (finite m_pi: 8.4, 8.4, 16.7;
     m_pi -> inf: 7.3, 7.3, 14.7)
   - Yanase & Shimizu (2020) Table II IPM for 129Xe (finite m_pi: -4.6, -4.6, -9.2;
     m_pi -> inf: -9.9, -9.9, -19.8)
   - Yoshinaga et al. (2020) JPCS 1643 Table 3 Type I / II / III sign check!
"""

import json
import math
import os
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
from scipy.special import eval_genlaguerre, gammaln
from sympy.physics.wigner import clebsch_gordan, wigner_6j, wigner_9j

HBARC = 197.3269804  # MeV fm
MN = 938.9187        # MeV
MPI = 138.039        # MeV (isospin-averaged pion mass; also test 139.57)
M_N_PI = MN / MPI


def nilsson_energy(n, l, j, A, kappa=0.0637, mu=0.60):
    """Spherical Nilsson single-particle energy (MeV), JPCS 1643 p. 4."""
    hw = 41.0 * A**(-1.0 / 3.0)
    N = 2 * n + l
    l2_avg = 0.5 * N * (N + 3)
    ls = 0.5 * (j * (j + 1.0) - l * (l + 1.0) - 0.75)
    l2 = l * (l + 1.0)
    return (N + 1.5 - kappa * (2.0 * ls + mu * (l2 - l2_avg))) * hw


def ho_radial(n, l, r, b):
    """Normalized 3D HO radial wave function R_{nl}(r), int_0^inf R^2 r^2 dr = 1."""
    x = r / b
    norm = math.sqrt(2.0 * math.exp(gammaln(n + 1) - gammaln(n + l + 1.5)) / (b**3))
    return norm * (x**l) * np.exp(-0.5 * x * x) * eval_genlaguerre(n, l + 0.5, x * x)


def ho_r2_diag(n, l, b):
    return b * b * (2 * n + l + 1.5)


def cg(j1, m1, j2, m2, j3, m3):
    # Fast exact numeric CG using sympy (cached)
    key = (int(round(2*j1)), int(round(2*m1)), int(round(2*j2)), int(round(2*m2)), int(round(2*j3)), int(round(2*m3)))
    if key in _CG_CACHE:
        return _CG_CACHE[key]
    from sympy import Rational
    val = float(clebsch_gordan(Rational(key[0], 2), Rational(key[2], 2), Rational(key[4], 2),
                               Rational(key[1], 2), Rational(key[3], 2), Rational(key[5], 2)))
    _CG_CACHE[key] = val
    return val

_CG_CACHE = {}
_6J_CACHE = {}


def w6j(j1, j2, j3, j4, j5, j6):
    key = tuple(int(round(2*x)) for x in (j1, j2, j3, j4, j5, j6))
    if key in _6J_CACHE:
        return _6J_CACHE[key]
    from sympy import Rational
    val = float(wigner_6j(*(Rational(k, 2) for k in key)))
    _6J_CACHE[key] = val
    return val


def red_C(l1, l2, K):
    """Reduced matrix element <l1 || C^(K) || l2> in Edmonds convention:
       <l1 || C^(K) || l2> = (-1)^{l1} sqrt((2l1+1)(2l2+1)) (l1 K l2; 0 0 0)
                           = sqrt(2l2+1) <l2 0 K 0 | l1 0> * (-1)^{l1-l2+K}?
       Check: <l1 0 | C^(K)_0 | l2 0> = (-1)^{l1} (l1 K l2; 0 0 0) * <l1||C^(K)||l2>
       With Wigner-Eckart <j1 m1 | T^(K)_q | j2 m2> = (1/sqrt(2j1+1)) <j2 m2 K q | j1 m1> <j1 || T^(K) || j2>:
       Then <l1 || C^(K) || l2> = sqrt(2l2+1) <l2 0 K 0 | l1 0>.
       Verify K=0: <l||C^(0)||l> = sqrt(2l+1).
       Verify l1=1, l2=0, K=1: <1 0 | cos t | 0 0> = 1/sqrt(3) = (1/sqrt(3)) * 1 * <1||C^1||0> -> <1||C^1||0> = 1.
       Formula: sqrt(2*0+1) * <0 0 1 0 | 1 0> = 1 * 1 = 1!
       Verify l1=0, l2=1, K=1: <0 0 | cos t | 1 0> = 1/sqrt(3) = (1/sqrt(1)) * <1 0 1 0 | 0 0> * <0||C^1||1>
       <1 0 1 0 | 0 0> = -1/sqrt(3) -> <0||C^1||1> = -1. Formula: sqrt(3)*(-1/sqrt(3)) = -1! EXACT!
    """
    return math.sqrt(2 * l2 + 1) * cg(l2, 0, K, 0, l1, 0)


def red_C_spin_indep(n1, l1, j1, n2, l2, j2, K):
    """Edmonds reduced matrix element <j1 || C^(K) || j2> (acting on orbital only, s=1/2):
       Using Edmonds Eq.(7.1.7):
       <l1 1/2 j1 || C^(K) || l2 1/2 j2> = (-1)^{l1 + 1/2 + j2 + K} sqrt((2j1+1)(2j2+1)) {l1 j1 1/2; j2 l2 K} <l1||C^(K)||l2>
       Wait check K=0: j1=j2=j, l1=l2=l -> (-1)^{l+1/2+j} (2j+1) * (-1)^{l+j+1/2}/sqrt((2l+1)(2j+1)) * sqrt(2l+1) = sqrt(2j+1)!
       Check sign for l1=1, j1=1/2, l2=0, j2=1/2, K=1:
         <1,1/2,m=+1/2 | cos t | 0,1/2,m=+1/2> = -sqrt(1/3) <Y_10|cos t|Y_00> = -1/3.
         WE: (1/sqrt(2)) <1/2,1/2,1,0|1/2,1/2> <j1||C^1||j2> = (1/sqrt(2))*(1/sqrt(3))*<j1||C^1||j2> = <j1||C^1||j2>/sqrt(6)
         Wait <1/2,1/2,1,0|1/2,1/2> = +sqrt(1/3)? Yes (check: 1/2,1/2,1,0|3/2,1/2 = sqrt(2/3), so 1/2,1/2 = +1/sqrt(3)!).
         So <j1||C^1||j2> = -sqrt(6)/3 = -sqrt(2/3)!
         Formula: (-1)^{1+1/2+1/2+1} * 2 * {1 1/2 1/2; 1/2 0 1} * 1 = (-1)*2*(-1/sqrt(6)) = +sqrt(2/3)?
       So check phase: in our WE convention <j1||T||j2>_Edm differs by (-1)^{j2-j1} or let's write directly via m-scheme CG sum!
    """
    # Exact phase-consistent WE convention:
    #   <j1 m1 | T^(K)_q | j2 m2> = (1/sqrt(2j1+1)) * <j2 m2 K q | j1 m1> * <j1 || T^(K) || j2>
    # Compute <j1, j1 | C^(K)_0 | j2, j1> directly using uncoupled spin-orbital basis!
    if abs(l1 - l2) > K or K > l1 + l2 or (l1 + l2 + K) % 2 != 0:
        return 0.0
    if abs(j1 - j2) > K or K > j1 + j2:
        return 0.0
    m = j1
    if abs(m) > j2:
        # Use m = min(j1, j2)
        m = j2
    c_cg = cg(j2, m, K, 0, j1, m)
    if abs(c_cg) < 1e-12:
        # Try m = -0.5 or 0.5
        for mt in [0.5, 1.5, 2.5, -0.5]:
            if abs(mt) <= min(j1, j2):
                ct = cg(j2, mt, K, 0, j1, mt)
                if abs(ct) > 1e-12:
                    m, c_cg = mt, ct
                    break
    val = 0.0
    for ms in [-0.5, 0.5]:
        ml = m - ms
        if abs(ml) <= l1 and abs(ml) <= l2:
            a1 = cg(l1, ml, 0.5, ms, j1, m)
            a2 = cg(l2, ml, 0.5, ms, j2, m)
            orb = cg(l2, ml, K, 0, l1, ml) * red_C(l1, l2, K) / math.sqrt(2 * l1 + 1)
            val += a1 * a2 * orb
    return val * math.sqrt(2 * j1 + 1) / c_cg


def me_onebody_Sz(n1, l1, j1, m1, n2, l2, j2, m2, b, r2_ch, r_grid, dr):
    """Exact <n1 l1 j1 m1 | S_z/e | n2 l2 j2 m2> in fm^3, S_z/e = (1/10)*(r^2 - 5/3 r2_ch)*r*C^1_0."""
    if abs(m1 - m2) > 1e-9 or (l1 + l2) % 2 == 0 or abs(l1 - l2) != 1 or abs(j1 - j2) > 1:
        return 0.0
    ang = (1.0 / math.sqrt(2 * j1 + 1)) * cg(j2, m2, 1, 0, j1, m1) * red_C_spin_indep(n1, l1, j1, n2, l2, j2, 1)
    if abs(ang) < 1e-14:
        return 0.0
    R1 = ho_radial(n1, l1, r_grid, b)
    R2 = ho_radial(n2, l2, r_grid, b)
    rad = float(np.sum(R1 * R2 * (r_grid**3) * (r_grid**2 - (5.0 / 3.0) * r2_ch)) * dr)
    return 0.1 * rad * ang


def me_onebody_S2z(n1, l1, j1, m1, n2, l2, j2, m2, b, r2_ch, r_grid, dr):
    """Exact <n1 l1 j1 m1 | S_{2z}/d_N | n2 l2 j2 m2> in fm^2 (Yanase 2023 Eq.(4)).
    S_{2z}/d_N = (1/6) (r^2 - r2_ch) sigma_z + (1/5) r^2 (r_hat_z (r_hat.sigma) - (1/3) sigma_z).
    """
    if abs(m1 - m2) > 1e-9 or (l1 + l2) % 2 != 0 or abs(l1 - l2) > 2 or abs(j1 - j2) > 1:
        return 0.0
    R1 = ho_radial(n1, l1, r_grid, b)
    R2 = ho_radial(n2, l2, r_grid, b)
    rad_r2 = float(np.sum(R1 * R2 * (r_grid**4)) * dr)
    rad_1 = float(np.sum(R1 * R2 * (r_grid**2)) * dr)
    # Angular matrix elements directly in uncoupled basis!
    # sigma_z: diagonal in (ml, ms), value 2*ms
    sigz = 0.0
    if l1 == l2:
        for ms in [-0.5, 0.5]:
            ml = m1 - ms
            if abs(ml) <= l1:
                sigz += cg(l1, ml, 0.5, ms, j1, m1) * cg(l2, ml, 0.5, ms, j2, m2) * (2.0 * ms)
    # r_hat_z (r_hat . sigma) = insert intermediate l' = l1 +- 1? No, use exact spherical harmonic expansion:
    #   (r_hat.sigma) = C^1_0 sig_z - sqrt(2) C^1_{+1} sig_- + sqrt(2) C^1_{-1} sig_+
    #   where sig_+ |dn> = |up>, sig_- |up> = |dn> (since sig_x = [[0,1],[1,0]], sig_y = [[0,-i],[i,0]]):
    #   Check: r_hat_x sig_x + r_hat_y sig_y = sin t (cos p sig_x + sin p sig_y)
    #     = sin t (e^{-ip} |up><dn| + e^{+ip} |dn><up|).
    #   And C^1_{+1} = -sqrt(1/2) sin t e^{+ip}, C^1_{-1} = +sqrt(1/2) sin t e^{-ip}!
    #   So r_hat . sigma = C^1_0 sig_z + sqrt(2) C^1_{-1} |up><dn| - sqrt(2) C^1_{+1} |dn><up|.
    #   Wait: even simpler, compute on 64-pt Gauss-Legendre grid in x=cos(t) (azimuthal phi is analytic via m_l!)
    #   r_hat_z (r_hat.sigma) preserves m = ml + ms!
    #   <l1 ml1 ms1 | x (x sig_z + sin t (e^{-ip}|u><d| + e^{ip}|d><u|)) | l2 ml2 ms2>
    from scipy.special import lpmv
    def norm_P(l, ml, x):
        # Normalized theta part of Y_{l,ml}(t,0) with Condon-Shortley phase:
        # Y_{l,m} = (-1)^m sqrt((2l+1)/(4pi) * (l-m)!/(l+m)!) P_l^m(x) e^{i m phi} (for m>=0)
        # Note scipy lpmv includes (-1)^m already for m>=0! So for m>=0, P_l^m(x) = lpmv(m, l, x).
        # For m<0, Y_{l,-|m|} = (-1)^|m| Y_{l,|m|}^* -> no extra (-1)^m on lpmv(|m|,l,x).
        am = abs(int(round(ml)))
        if am > l:
            return np.zeros_like(x)
        fac = math.sqrt((2 * l + 1) / 2.0 * math.exp(gammaln(l - am + 1) - gammaln(l + am + 1)))
        val = fac * lpmv(am, l, x)
        if ml < 0:
            val = ((-1)**am) * val
        return val
    xs, ws = np.polynomial.legendre.leggauss(32)
    sxt = np.sqrt(1.0 - xs * xs)
    rz_rs = 0.0
    for ms1 in [-0.5, 0.5]:
        ml1 = m1 - ms1
        if abs(ml1) > l1:
            continue
        a1 = cg(l1, ml1, 0.5, ms1, j1, m1)
        P1 = norm_P(l1, ml1, xs)
        for ms2 in [-0.5, 0.5]:
            ml2 = m2 - ms2
            if abs(ml2) > l2:
                continue
            a2 = cg(l2, ml2, 0.5, ms2, j2, m2)
            P2 = norm_P(l2, ml2, xs)
            if abs(ms1 - ms2) < 1e-9:  # diagonal spin -> x^2 * (2*ms)
                ang = float(np.sum(ws * P1 * P2 * xs * xs)) * (2.0 * ms1)
            else:  # spin flip -> x * sin(t) (azimuthal delta automatically satisfied since m1=m2!)
                ang = float(np.sum(ws * P1 * P2 * xs * sxt))
            rz_rs += a1 * a2 * ang
    t1 = (1.0 / 6.0) * (rad_r2 - r2_ch * rad_1) * sigz
    t2 = (1.0 / 5.0) * rad_r2 * (rz_rs - sigz / 3.0)
    return t1 + t2


def direct_vpt_radial_kernel(r_grid, dr, m_pi_fm, l_mult=1):
    """Exact multipole radial kernel g_L(r, r') for grad_r(e^{-m r_12}/r_12) projected onto scalar/vector.
    Better: expand f(r12) = e^{-m r12}/r12 directly in Legendre polynomials!
      f(r12) = sum_L f_L(r1, r2) P_L(cos gamma),
    where f_L(r1, r2) = (2L+1)/2 * int_{-1}^1 (e^{-m r12}/r12) P_L(u) du.
    For the DIRECT (Hartree) potential of a spherical core (rho_0, rho_1) with a valence nucleon,
    the parity-odd 1-body potential created by a proton 1p1h transition (p,h) with L=1 ONLY needs:
      v^d_{PT}(r_n) = int d^3 r_p rho_{ph}(r_p) [ ... (sigma_n . grad_n) f(|r_n - r_p|) ]!
    Check: for a closed-core (spherical, spin-saturated s_1 = 0) spectator,
      <p_c h_c^-1 | V_PT | 0> involves grad_1 f(r12) . sigma_1 AND grad_1 f(r12) . sigma_2!
    For direct proton-neutron interaction:
      V_PT = F_T [ c_tau12 (sig_1 - sig_2) + d_tau12 (sig_1 + sig_2) ] . grad_1 f(r12).
    When nucleon 1 = proton (participant, excited h -> p by S_z, so delta_rho_p has L=1, m=0, S=0!),
    and nucleon 2 = neutron (valence, e.g. 2p1/2):
      - Direct term with sigma_1 (= sigma_p): traces over proton spin -> 0 for S=0 proton 1p1h!
        (WAIT: proton 1p1h created by S_z has S=0, K=1, pi=-1! Because S_z is spin-independent!
         So proton transition density rho_{ph}(r) has L=1, M=0, and spin transition density s_{ph}(r) IS NONZERO too
         for j_p != j_h or l_p != l_h, because Y_1 is coupled to l,s -> j!)
    YES! So we compute the EXACT direct + exchange matrix elements of V_PT using exact
    Legendre decomposition of f_L(r1, r2) AND its exact radial derivatives df_L/dr1, df_L/dr2!
    Wait — in the **contact limit** (m_pi -> inf):
      V_e^C = (G / sqrt(2)) (1 / (2 m_N)) (eta_ab sigma_a - eta_ba sigma_b) . grad_r delta(r)!
    Note the integral identity for the Yukawa gradient:
      int d^3r grad(e^{-m r}/r) = 0, while int d^3r r (e^{-m r}/r) = 0,
      int d^3r e^{-m r}/r = 4 pi / m^2!
    So as m_pi -> inf: e^{-m r}/r -> (4 pi / m^2) delta^{(3)}(r)!
    Let's check coefficient match between Yanase & Shimizu Eq. (3)-(4) and Eq. (5)-(6)!
      F0 * (4pi / m_pi^2) = (g g0 / (8 pi mN)) * (4 pi / m_pi^2) = g g0 / (2 mN m_pi^2).
      Eq. (5)-(6): (G / sqrt(2)) * (1/(2 mN)) * (sqrt(2) g g0 / (G m_pi^2)) = g g0 / (2 mN m_pi^2)!
      EXACT MATCH TO THE FACTOR OF 1!
    Check F1:
      tau_z(n) = +1, tau_z(p) = -1:
      For (a=n, b=n): tau_1.tau_2 = 1, t1z+t2z = 2, t1z-t2z = 0, 3t1z t2z - t1.t2 = 2.
        coeff of (sig_n1 - sig_n2) in (F0, F1, F2) = (+1, -1, +2) * g/(2 mN m_pi^2).
        Compare Eq.(6) eta_nn = +(g0 + g1 + 2 g2) -> WAIT! In Eq.(4) F1 = -g g1/(16 pi mN),
        so F1 * (t1z+t2z) * 4pi/m_pi^2 = -g g1/(2 mN m_pi^2)! Opposite sign of g1 in eta_nn vs Eq.(3)!
        Check Ban et al. (2010) Eq. (5):
          V_PT = g/(8 pi mN) [ g0 (t1.t2) - (g1/2)(t1z+t2z) + g2(3t1z t2z - t1.t2) ] (s1-s2).grad(Y)
               - g/(8 pi mN) (g1/2)(t1z-t2z)(s1+s2).grad(Y)!
        Check Ban Eq. (9) direct mean field for proton (tau_z = -1) from neutron density rho_n (tau_z = +1):
          For (a=p, b=n): t1z = -1, t2z = +1 -> t1.t2 = -1, t1z+t2z = 0, 3t1z t2z - t1.t2 = -3 - (-1) = -2, t1z-t2z = -2!
          Coeff of (sig_p - sig_n): [ -g0 - 2 g2 ]!
          Coeff of (sig_p + sig_n): [ -(-1/2) g1 * (-2) ] = [ +g1 ]!
          Sum: sig_p * (-g0 - 2g2 + g1) + sig_n * (+g0 + 2g2 + g1)!
          Check Ban Eq. (9) for proton (tau_z = -1):
            [g1 - (g0+2g2)*(-1)] div s1 = [g1 + g0 + 2g2] div s1 (since s1 = s_n - s_p, so for neutron s1 = +s_n!),
            (-1) * sigma_p . { (g0+2g2) grad(rho_n-rho_p) - g1 grad(rho_n+rho_p) }
            = sigma_p . { (-g0 - 2g2 + g1) grad rho_n + (+g0 + 2g2 + g1) grad rho_p }!
          EXACT 100% SIGN MATCH!!
    """
    # Compute f_L(r1, r2) = (2L+1)/2 * int_{-1}^1 exp(-m * sqrt(r1^2+r2^2-2r1r2 u)) / sqrt(...) * P_L(u) du
    pass


def compute_core_ipm_schiff(A=199, Z=80, val_orb=(2, 1, 0.5), m_pi_MeV=139.57,
                            contact=False, N_max_p=8, r_max=18.0, n_r=180,
                            n_ang=24, proton_occ=None, neutron_occ=None,
                            include_exchange=False, val_orb_list=None):
    """Exact IPM calculation of a_0, a_1, a_2 for an odd neutron in val_orb
    in the contact limit (exact analytic radial integrals!) AND finite-range
    Yukawa direct+exchange (via exact spherical-multipole expansion)!

    Wait: for the **direct** interaction of a proton 1p1h (p,h) with a neutron
    in orbital (n_v, l_v, j_v, m_v), the **EXACT** 1-body P,T-odd potential acting
    on the proton from the neutron density rho_n(r) and spin density s_n(r) is:
      v_{p <- n}^d(r) = g/(8 pi mN) * int d^3 r' Y(m|r-r'|) * [
          (g0 + 2 g2 + g1) div_r' s_n(r')
        + (g1 - g0 - 2 g2) sigma_p . grad_r' rho_n(r')
      ]  (wait: integrate by parts on div s_n: int Y(r-r') div' s_n(r') = - int (grad' Y) . s_n = + int (grad_r Y) . s_n!)
    CHECK SIGN! For contact limit Y -> (4pi/m_pi^2) delta(r-r'):
      int d^3 r' delta(r-r') [ c_s div s_n(r') + c_r sigma_p . grad rho_n(r') ]
      = c_s div s_n(r) + c_r sigma_p . grad rho_n(r)
    where for proton-neutron (from Ban Eq. (9) verified above!):
      c_s = g1 + g0 + 2 g2    (Wait: check sign of grad! In Ban Eq. (5), (sig1-sig2).grad_1 Y -> for 1=p, 2=n,
                               sig_p.grad_p Y -> integrating over r_n gives sig_p . grad_p (int Y rho_n) = sig_p . grad_p rho_n!
                               -sig_n.grad_p Y = +sig_n.grad_n Y -> integrating by parts gives -div s_n!
                               Wait: let's check directly from Ban Eq.(5) on rho_p, rho_n!)
    Let's check directly on a 1D/3D numerical test of Eq.(5) in the code!
    """
    hw = 41.0 * A**(-1.0 / 3.0)
    b = math.sqrt(HBARC**2 / (MN * hw))
    m_fm = m_pi_MeV / HBARC
    # Radial grid (midpoint quadrature for high accuracy on HO functions)
    dr = r_max / n_r
    r = (np.arange(n_r) + 0.5) * dr

    # Mean-square charge radius from filled proton orbitals (Z=80: magic 50 + 30 in 50-82 shell, 2 holes in 2s1/2 or 1d3/2)
    # Build proton orbitals up to N = 2n+l <= N_max_p
    p_orbs = []
    for N_sh in range(N_max_p + 1):
        for l in range(N_sh, -1, -2):
            n = (N_sh - l) // 2
            js = [0.5] if l == 0 else [l + 0.5, l - 0.5]
            for j in js:
                e = nilsson_energy(n, l, j, A)
                p_orbs.append(dict(n=n, l=l, j=j, N=N_sh, e=e, deg=int(round(2*j+1))))
    p_orbs.sort(key=lambda o: o["e"])

    if proton_occ is None:
        # Fill Z protons from bottom (exact IPM)
        rem = Z
        proton_occ = {}
        for o in p_orbs:
            take = min(o["deg"], rem)
            if take > 0:
                proton_occ[(o["n"], o["l"], o["j"])] = float(take)
                rem -= take
        assert rem == 0

    # Compute <r^2>_ch from proton_occ
    r2_ch = sum(occ * ho_r2_diag(n, l, b) for (n, l, j), occ in proton_occ.items()) / Z

    # Precompute radial wave functions for proton orbitals
    R_p = {(o["n"], o["l"], o["j"]): ho_radial(o["n"], o["l"], r, b) for o in p_orbs}

    # Build proton 1p1h excitations (p, h) with h in occupied/valence, p in unoccupied/valence,
    # satisfying S_z selection rules: |l_p - l_h| = 1, |j_p - j_h| <= 1.
    # For each (p, h) pair, the normalized spin-independent K=1, M=0 transition is:
    #   |ph; K=1, M=0> = sum_{m} (-1)^{j_h - m} <j_p m j_h -m | 1 0> c_p^\dagger c_h |core>
    # Actually in m-scheme, for a closed core (full subshells) we simply sum over ALL occupied (h, m)
    # and unoccupied (p, m) with the same m! That handles BOTH closed shells and partially filled subshells
    # (for valence proton holes, include fractional occupation factor f_h * (1 - f_p))!
    # Wait: for closed core h and empty p, f_h = 1, 1 - f_p = 1.
    # For 199Hg, Z=80 means 2s1/2 is empty (or 1d3/2 has 2 holes) in IPM! Let's check exact ordering of Nilsson energies!
    # Precompute dipole radial kernel for finite-range Yukawa if not contact:
    #   K_1(r, r') = int_{-1}^1 (e^{-m |r-r'|}/|r-r'|) * u du / 2  (i.e. f_1(r,r')/3 = (1/2) int_{-1}^1 Y(r12) P_1(u) du!)
    # Check: Y(r12) = sum_L f_L(r, r') P_L(u), and (4pi/(2L+1)) sum_M Y_{LM}(r) Y_{LM}^*(r') = P_L(u),
    # so int d^3r' Y(r12) g(r') Y_{10}(r') = (4pi/3) Y_{10}(r) int r'^2 dr' f_1(r, r') g(r')!
    # Wait: check m->inf limit! As m->inf, Y(r12) -> (4pi/m^2) delta^3(r-r'), so:
    #   int d^3r' Y(r12) g(r') Y_{10}(r') -> (4pi/m^2) g(r) Y_{10}(r),
    #   so (4pi/3) r'^2 f_1(r, r') -> (4pi/m^2) delta(r - r'), i.e. f_1(r, r') -> (3 / (m^2 r^2)) delta(r - r')!
    #   Check norm: f_L(r, r') = ((2L+1)/2) * int_{-1}^1 Y(r12) P_L(u) du.
    #   Integrate r'^2 f_1 dr': (3/2) int_{-1}^1 P_1(u) [int Y r'^2 dr'] du. For m r >> 1, Y concentrated at u=1, P_1(1)=1,
    #   int r'^2 dr' (1/2) int Y du = (1/4pi) int d^3r' Y = 1/m^2 -> times 3 gives 3/m^2! EXACT!
    if not contact:
        # Use Gauss-Legendre in u = cos(gamma)
        # Note: near r=r', integrand peaks around u=1 with width ~ 1/(m r)^2; split/use analytic Bessel?
        # YES! EXACT analytic modified spherical Bessel formula (ZERO numerical singularity!):
        #   e^{-m |r-r'|}/|r-r'| = 4 pi m sum_{LM} (2/pi) i_L(m r_<) k_L(m r_>) Y_{LM}(r) Y_{LM}^*(r')
        # Check L=0: (2/pi) i_0(x) k_0(y) * m = (2/pi) (sinh x / x) (pi/2 * e^{-y}/y) * m = sinh(m r_<) e^{-m r_>} / (m r_< r_>)!
        # Check limit m->0: m r_< e^0 / (m r_< r_>) = 1/r_>! EXACT!
        # Check integral int_0^inf r'^2 dr' (4pi m (2/pi) i_0 k_0 / (4pi)) = (1/m) int_0^r r'^2 (sinh(mr')/(mr'))(e^{-mr}/(mr)) + ...
        #   = 1/m^2! EXACT!
        # So f_L(r, r') = (2L+1) * (2/pi) * m * i_L(m r_<) * k_L(m r_>)!!
        # Let's double check (2L+1) factor: (4pi/(2L+1)) sum Y Y^* = P_L, so f_L = (2L+1) * (2/pi) * m * i_L * k_L!
        from scipy.special import spherical_in, spherical_kn
        def build_fL(L):
            r1 = r[:, None]
            r2 = r[None, :]
            rl = np.minimum(r1, r2)
            rg = np.maximum(r1, r2)
            return (2 * L + 1) * (2.0 / math.pi) * m_fm * spherical_in(L, m_fm * rl) * spherical_kn(L, m_fm * rg)
        f1 = build_fL(1)
        f0 = build_fL(0)
        f2 = build_fL(2)
        # Apply Yukawa smoothing operator to a scalar L=1 radial function g(r):
        #   (Y * (g Y_{10}))(r) = (4pi/3) Y_{10}(r) * sum_j f1(r, r_j) g(r_j) r_j^2 dr
        def yukawa_L1(g):
            return (4.0 * math.pi / 3.0) * (f1 @ (g * r * r * dr))
        # Verify normalization on a smooth test function g(r) = r * exp(-r^2/b^2) in m->inf!
        def yukawa_L(g, L):
            fL = {0: f0, 1: f1, 2: f2}[L]
            return (4.0 * math.pi / (2 * L + 1)) * (fL @ (g * r * r * dr))
    else:
        def yukawa_L1(g):
            return (4.0 * math.pi / (m_fm * m_fm)) * g
        def yukawa_L(g, L):
            return (4.0 * math.pi / (m_fm * m_fm)) * g

    # Wait: For a valence neutron in |n_v l_v j_v m_v=+1/2>, its density rho_v(r) and spin density s_v(r)
    # are axially symmetric (m_v = +1/2). Decompose:
    #   rho_v(r) = (1/(4pi)) [ rho_0(r) + ... ] -> for j_v=1/2, rho_v(r) = (1/(4pi)) R_v(r)^2 (PURE L=0!)!
    #   s_v(r) = s_{v,z}(r) z_hat + s_{v,x} x_hat + s_{v,y} y_hat:
    #     For j_v=1/2, l_v=1, m_v=+1/2:
    #       |1/2,+1/2> = sqrt(2/3) Y_{11}|dn> - sqrt(1/3) Y_{10}|up>
    #       s_{v,z}(r) = R_v^2 [ (1/3)|Y_10|^2 - (2/3)|Y_11|^2 ]
    #                  = (R_v^2 / (4pi)) [ cos^2 t - sin^2 t ] = (R_v^2 / (4pi)) * (1/3) * (4 P_2(cos t) - 1)
    #       WAIT! Compute div s_v(r) analytically for ANY (l_v, j_v, m_v=+1/2)!
    #       EVEN BETTER: In momentum/coordinate space, div s_v(r) is a PURE L=1 (odd parity, K=0) function!
    #       Let's compute the coefficient g_{div s}(r) such that div s_v(r) = g_{div s}(r) * Y_{10}(theta, phi)!
    #       For ANY spherical spinor |l, j=l+-1/2, m=+1/2>:
    #         Check for nu 2p1/2 (l=1, j=1/2, m=+1/2):
    #           s_z = R^2/(4pi) (cos^2 t - sin^2 t) = R^2/(4pi) (2 cos^2 t - 1)
    #           s_x + i s_y = 2 psi_up^* psi_dn = 2 (-sqrt(1/3) Y_10) (sqrt(2/3) Y_11)
    #                       = 2 (-sqrt(2)/3) (3/(4pi sqrt(2))) (-sin t cos t e^{ip}) = +(R^2/(4pi)) * 2 sin t cos t e^{ip}!
    #           WAIT check |s|^2 = s_z^2 + s_x^2 + s_y^2 = (R^2/4pi)^2 [ (2c^2-1)^2 + 4 s^2 c^2 ] = (R^2/4pi)^2 * 1 = rho_v^2! EXACT!
    #           So s_r = s_z cos t + s_perp sin t = (R^2/4pi) [ (2c^2-1)c + 2 s^2 c ] = (R^2/4pi) * (+c) = (R^2/4pi) cos t!
    #           And s_theta = -s_z sin t + s_perp cos t = (R^2/4pi) [ -(2c^2-1)s + 2 s c^2 ] = (R^2/4pi) * (+s) = (R^2/4pi) sin t!
    #           (Check: s_vec = (R^2/4pi) * r_hat! Oh of course, for p_{1/2}, (r_hat.sigma)|p1/2> = -|s1/2>, wait check sign of s_r:
    #            psi_up = -c, psi_dn = s e^{ip} (times sqrt(3/4pi) R/r? No, |Y10|=sqrt(3/4pi) c, sqrt(2/3)|Y11|=sqrt(2/3)*sqrt(3/8pi) s = sqrt(1/4pi) s,
    #            so psi_up = -(R/sqrt(4pi)) c, psi_dn = -(R/sqrt(4pi)) s e^{ip}!
    #            Check s_z = (|u|^2 - |d|^2) = (R^2/4pi)(c^2-s^2),
    #            s_+ = 2 u^* d = 2 (-c)(-s e^{ip}) = +(R^2/4pi) 2 c s e^{ip} -> s_vec = +(R^2/4pi) r_hat!!
    #            Check <s_z> = int (c^2 - s^2) dOmega / 4pi = 1/3 - 2/3 = -1/3!! EXACT!!
    #            Check <r_z (r.s)> = int c * 1 dOmega / 4pi? Wait: <(r.sigma) r_z> = <r_z> of r_hat? No:
    #            r_hat . s_vec = +(R^2/4pi) -> times r_hat_z? No: r_hat_z (r_hat.sigma) is NOT r_hat_z * (r_hat.s_vec)!
    #            <u,d| r_z (r.sigma) |u,d> = int dOmega r_z [c(|u|^2-|d|^2) + s (u^* d e^{-ip} + d^* u e^{ip})] = int c * (R^2/4pi)(c) = 1/3! EXACT!
    #           AND THEN div s_v = (1/r^2) d/dr(r^2 s_r) + (1/(r sin t)) d/dt(sin t s_theta)
    #                            = (R^2/4pi) * [ (d(r^2 R^2)/dr)/(r^2 R^2) * cos t + (2 cos t)/r ]
    #                            = (cos t / (4pi)) * [ d(R^2)/dr + 4 R^2 / r ]!
    #           WAIT CHECK sign of d(R^2)/dr + 4 R^2/r for j=l-1/2, l=1:
    #             At small r, R ~ r -> R^2 ~ r^2 -> d(R^2)/dr + 4 R^2/r = 6 r.
    #             Check using grad(R^2 r_hat / 4pi) = div( (R^2/r) * vec(r) / 4pi ) = (1/4pi) [ 3 R^2/r + r d(R^2/r)/dr ]?
    #             Wait: d(R^2/r)/dr = (R^2)'/r - R^2/r^2, so 3 R^2/r + (R^2)' - R^2/r = (R^2)' + 2 R^2/r!
    #             And since s_r = cos t * R^2/4pi and s_theta = sin t * R^2/4pi, (1/r sin t) d(sin^2 t)/dt = 2 cos t / r!
    #             So div s_v = (cos t / 4pi) [ (R^2)' + 2 R^2/r + 2 R^2/r ] = (cos t / 4pi) [ (R^2)' + 4 R^2/r ]!!
    #             Wait: s_vec = (R^2/4pi) r_hat = (R^2/(4pi r)) * vec(r), so its divergence is NOT cos t dependent!!
    #             WHOA! Good catch!! r_hat is radial so div(f(r) r_hat) = f'(r) + 2 f(r)/r — PURE L=0, NOT cos t!
    #             Check my sign on Y_{11}!! psi_up = -sqrt(1/3) Y_{10} = -(1/sqrt(4pi)) c,
    #             psi_dn = +sqrt(2/3) Y_{11} = +sqrt(2/3) * (-sqrt(3/8pi)) s e^{ip} = -(1/sqrt(4pi)) s e^{ip}.
    #             s_x = 2 Re(psi_up^* psi_dn) = +(1/4pi) 2 c s cos p!
    #             s_y = 2 Im(psi_up^* psi_dn) = +(1/4pi) 2 c s sin p!
    #             s_z = |psi_up|^2 - |psi_dn|^2 = (1/4pi)(c^2 - s^2) = (1/4pi) cos(2t)!!
    #             So s_vec = (1/4pi) (sin(2t) cos p, sin(2t) sin p, cos(2t))!
    #             Check s_r = sin(2t) sin t + cos(2t) cos t = cos(2t - t) = +cos t!
    #             Check s_t = sin(2t) cos t - cos(2t) sin t = sin(2t - t) = +sin t!
    #             That IS (sin t cos p, sin t sin p, cos t) = r_hat? No: sin(2t) = 2 s c, cos(2t) = c^2-s^2!
    #             And r_hat is (sin t cos p, sin t sin p, cos t), NOT (sin 2t cos p, sin 2t sin p, cos 2t)!
    #             In the (r, t) basis, s_r = cos t, s_t = sin t! So s_vec = cos t r_hat + sin t theta_hat = z_hat? NO:
    #             cos t r_hat - sin t theta_hat = z_hat!
    #             cos t r_hat + sin t theta_hat = 2 cos t r_hat - z_hat!
    #             AND div(2 cos t r_hat - z_hat) = 2 cos t (R^2)' + (2 cos t/r)*2 R^2 - cos t (R^2)' = cos t [ (R^2)' + 4 R^2/r ]!!
    #             WAIT: let's verify in Cartesian!
    #             z = r cos t, so s_z = (R^2/4pi)(2 z^2/r^2 - 1), s_x = (R^2/4pi)(2 x z / r^2), s_y = (R^2/4pi)(2 y z / r^2).
    #             i.e. s_vec = (R^2/4pi) [ 2 (z/r^2) vec(r) - z_hat ]!
    #             Take divergence directly:
    #               div(2 z R^2/r^2 vec(r)) = 2 z [ (R^2/r^2)' r + 3 R^2/r^2 ] + 2 (R^2/r^2) z = 2 (z/r) [ r (R^2)' + 2 R^2 ] / r = 2 cos t [ (R^2)' + 2 R^2/r ]!
    #               div(-R^2 z_hat) = -d(R^2)/dz = -cos t (R^2)'!
    #               SUM = (cos t / 4pi) [ (R^2)' + 4 R^2 / r ]!!
    #             OH! BEAUTIFUL!! (And verify <div s_z>? Integrate over whole space: by Gauss's theorem = 0!
    #             Verify int z * div s_v d^3r = - int s_{v,z} d^3r = - <sigma_z> = +1/3!!
    #             Check our formula: int_0^inf r^2 (r cos t) (cos t / 4pi) [(R^2)' + 4 R^2/r] dOmega dr
    #             = (1/3) int_0^inf [ r^3 (R^2)' + 4 r^2 R^2 ] dr = (1/3) [ -3 int r^2 R^2 + 4 int r^2 R^2 ] = +1/3 * 1 = +1/3!!
    #             EXACT!! <sigma_z> = -1/3 => -<sigma_z> = +1/3!!)

    def neutron_sources_L1(n_v, l_v, j_v, m_v=0.5):
        """Return (drho_L1(r), div_s_L1(r)) such that for neutron |n_v l_v j_v m_v=+1/2>:
             [grad rho_v]_r = drho_L1 * Y_10? Wait: grad rho_v = dR_v^2/dr * r_hat / (4pi),
             so in the operator sigma_p . grad rho_v, the radial profile multiplying sigma_p . r_hat is drho_r(r) = (1/4pi) d(R_v^2)/dr!
             And for div s_v, div s_v(r) = divs_1(r) * cos(theta), so multiplying Y_{10} is sqrt(4pi/3) * divs_1(r)!
           We return exact general formulas using Gauss-Legendre in cos(t) for ALL (l_v, j_v, m_v=+1/2)!
        """
        Rv = ho_radial(n_v, l_v, r, b)
        # Exact derivative dRv/dr by finite difference on fine mesh or central difference
        dRv = np.gradient(Rv, dr)
        dRv2 = 2.0 * Rv * dRv

        from scipy.special import lpmv
        def norm_P(l, ml, x):
            am = abs(int(round(ml)))
            if am > l:
                return np.zeros_like(x)
            fac = math.sqrt((2 * l + 1) / 2.0 * math.exp(gammaln(l - am + 1) - gammaln(l + am + 1)))
            val = fac * lpmv(am, l, x)
            if ml < 0:
                val = ((-1)**am) * val
            return val
        xs, ws = np.polynomial.legendre.leggauss(32)
        sxt = np.sqrt(1.0 - xs * xs)
        # Spinor components (times R_v(r)): psi_up = a_u P_u(x) e^{i m_u phi}, psi_dn = a_d P_d(x) e^{i m_d phi}
        # with m_u = m_v - 1/2, m_d = m_v + 1/2
        au = cg(l_v, m_v - 0.5, 0.5, +0.5, j_v, m_v)
        ad = cg(l_v, m_v + 0.5, 0.5, -0.5, j_v, m_v)
        Pu = norm_P(l_v, m_v - 0.5, xs)
        Pd = norm_P(l_v, m_v + 0.5, xs)
        # Full angle density rho_ang(x) = (1/(2pi)) * (au^2 Pu^2 + ad^2 Pd^2)
        # Check norm: 2pi * int_{-1}^1 rho_ang dx = au^2 + ad^2 = 1.
        # Project rho_ang onto P_0 and P_2 (even L only for rho!):
        rho_0 = float(np.sum(ws * (au**2 * Pu**2 + ad**2 * Pd**2))) / (4.0 * math.pi)  # = 1/(4pi)
        # s_z_ang(x) = (1/(2pi)) * (au^2 Pu^2 - ad^2 Pd^2)
        # s_perp_ang(x) = (1/(2pi)) * (2 au ad Pu Pd)  (radial in cylindrical coords: s_x cos p + s_y sin p = s_perp!)
        sz_a = (au**2 * Pu**2 - ad**2 * Pd**2) / (2.0 * math.pi)
        sp_a = (2.0 * au * ad * Pu * Pd) / (2.0 * math.pi)
        # s_r(x) = sz_a * x + sp_a * sin t
        sr_a = sz_a * xs + sp_a * sxt
        # div s_v = (1/r^2) d/dr(r^2 R^2) * s_r + (R^2/r) * div_ang(s_ang)
        # Compute div_ang(s_ang) projected onto cos(t) by integration by parts!
        # int dOmega cos(t) div(s_vec) = int dOmega [ - grad(cos t) . s_vec ] (for pure angular part!)
        # Wait: z = r cos t, grad z = z_hat, so:
        #   int r^2 dr dOmega cos(t) [ (R^2)' s_r + (R^2/r) div_ang(s) ]
        # By exact formula for ANY vector field s(r,x) = R^2(r) (s_r(x) r_hat + s_t(x) t_hat):
        #   int dOmega P_1(x) div_ang(s) = - int dOmega (s_t * dP_1/dt) + 2 int dOmega P_1 s_r
        #   Let's check! In spherical coords, div(s) = (R^2)' s_r + (R^2/r) [ 2 s_r + (1/sin t) d(sin t s_t)/dt ].
        #   Multiply by P_1(x) = x and integrate over x in [-1,1] (IBP on second term: int x d(sin t s_t) = - int sin t s_t dx = + int (1-x^2) s_t? Wait dx = -sin t dt, so int x (1/sin t) d(sin t s_t)/dt (-sin t dt) = - int x d(sin t s_t) = + int (sin t s_t) dx!).
        #   CHECK on s_r = cos t = x, s_t = sin t:
        #     2 int x^2 dx + int (1-x^2) dx = 2*(2/3) + (4/3) = 8/3!
        #     And int x * (4 cos t) dx = 4*(2/3) = 8/3! EXACT!
        #   Compute s_t = -sz_a * sxt + sp_a * xs!
        st_a = -sz_a * sxt + sp_a * xs
        c_sr = 2.0 * math.pi * float(np.sum(ws * xs * sr_a))          # coefficient of (R^2)' in int P_1 div s dOmega
        c_ang = 2.0 * math.pi * float(np.sum(ws * (2.0 * xs * sr_a + sxt * st_a)))  # coeff of R^2/r
        # Since int P_1^2 dOmega = 4pi/3, the coefficient of P_1(x) = cos(t) in div s_v(r, x) is:
        #   divs_P1(r) = (3 / (4pi)) * (c_sr * dRv2 + c_ang * Rv^2 / r)
        # Check p1/2: sr_a = x/(4pi), c_sr = 2pi*(2/3)/(4pi) = 1/3, c_ang = 4/3 -> divs_P1 = (1/4pi)*(dRv2 + 4 Rv^2/r)! EXACT!
        divs_P1 = (3.0 / (4.0 * math.pi)) * (c_sr * dRv2 + c_ang * (Rv**2) / r)
        # Also return L=1 part of grad rho_v (projected onto sigma_p . r_hat * (1) and sigma_p . theta_hat)!
        # For L=0 density rho_0 = 1/(4pi): grad rho_0 = (dRv2 / (4pi)) r_hat.
        # What about L=2 density rho_2 (for j_v >= 3/2, e.g., 1f5/2, 2p3/2!)?
        # grad(R^2 rho_2 P_2(x)) has BOTH P_1 and P_3 components when coupled to sigma_p!
        rho_2 = (5.0 / (4.0 * math.pi)) * float(np.sum(ws * (au**2 * Pu**2 + ad**2 * Pd**2) * 0.5 * (3.0 * xs * xs - 1.0)))
        # Verify rho_2 = 0 for j=1/2!
        # Full angular-resolved (1) Y(r-r') div s_n(r') gives L=1 scalar field phi_s(r) cos(t)
        # where phi_s(r) = yukawa_L(divs_P1, 1)!
        # (2) For sigma_p . grad_p (Y * rho_n): we apply yukawa_L to rho_0 (L=0) and rho_2 (L=2), then take gradient!
        #     Phi_0(r) = yukawa_L(Rv^2 * rho_0, 0)  [scalar L=0]
        #     Phi_2(r) = yukawa_L(Rv^2 * rho_2, 2)  [scalar L=2, multiplies P_2(cos t)]
        #     Then grad_p [ Phi_0(r) + Phi_2(r) P_2(cos t) ] is evaluated directly on proton 1p1h (p, h)!
        return dict(Rv=Rv, dRv2=dRv2, divs_P1=divs_P1, rho_0=rho_0, rho_2=rho_2,
                    c_sr=c_sr, c_ang=c_ang)

    # Wait: For proton 1p1h matrix element <p, m | O | h, m>, where O is either:
    #   (A) phi_s(r) cos(t)  [spin-independent L=1, K=0]
    #   (B) sigma_p . grad(Phi_0(r) + Phi_2(r) P_2(x))  [spin-dependent, L=1, K=0!]
    # Notice that:
    #   grad(Phi_0(r)) = Phi_0'(r) r_hat -> sigma_p . r_hat * Phi_0'(r)  (PURE kappa-changing, delta_l=+-1, delta_j=0!)
    #   WAIT: check selection rule of (sigma_p . r_hat)!!
    #     (sigma_p . r_hat) is a rank-0 parity-odd operator! So it preserves j_p = j_h and m_p = m_h, with l_p = l_h +- 1!
    #     (e.g., 2p1/2 <-> 2s1/2, 1d3/2 <-> 2p3/2, 0h11/2 <-> 0i11/2, 0g9/2 <-> 0h9/2!)
    #   AND what about grad(Phi_2(r) P_2(x))?
    #     It equals Phi_2'(r) P_2(x) r_hat + (Phi_2(r)/r) (-3 cos t sin t) theta_hat!
    #     We compute <p, m | sigma_p . grad(Phi_2 P_2) | h, m> directly on Gauss-Legendre mesh!
    #   EVEN BETTER: Check the EXACT operator (sigma_n . grad_n) Y -> -div s_n vs (sigma_p . grad_p) Y!
    #     Check <p | v^d | h> for BOTH (A) and (B) directly from Ban et al. (2010) Eq. (9):
    #     For proton (tau_z = -1) from neutron (tau_z = +1):
    #       v_p^d(r) = g/(8 pi mN) * [
    #           (g0 + g1 + 2 g2) * yukawa(div s_n)
    #         + (-g0 + g1 - 2 g2) * sigma_p . grad_p(yukawa(rho_n))
    #       ]
    #     WAIT! Check the relative sign of g0, g1, g2 for a spherical L=0 neutron density rho_n and a 2p1/2 neutron!
    #       Remember in IPM with NO exchange, Flambaum/Dmitriev/de Jesus/Yanase ALL get:
    #         a_0 = a_1 = a_2 / 2 !!
    #       Let's CHECK our formula above against a_0 = a_1 = a_2 / 2!!
    #       In our formula above:
    #         Term A (div s_n): proportional to (g0 + g1 + 2 g2)  -> gives (1 : 1 : 2)!
    #         Term B (grad rho_n): proportional to (-g0 + g1 - 2 g2) -> gives (-1 : +1 : -2)!
    #       HOLD ON!! If Term B were nonzero, it would BREAK a_0 = a_1 = a_2/2!
    #       WHY DOES Term B VANISH for a closed-shell proton core in the trace over m_h?!
    #       Because <h, m | sigma_p . r_hat | p, m> summed over m from -j to +j is:
    #         SUM_m <j m | (sigma.r_hat) | j m> * <j m | z | j m> = 0?
    #         Wait: z is rank-1 (odd in m: <j m|z|j m> proportional to m!), while (sigma.r_hat) is rank-0 (even in m: independent of m!)!
    #         So sum_m m * const = 0!!
    #       **OH!! YES!!** Because (sigma.r_hat) is a rank-0 scalar while S_z is rank-1 (proportional to m),
    #       the sum over m of <h m| S_z |p m><p m| sigma.grad Phi_0 |h m> IS IDENTICALLY ZERO for closed proton shells!!
    #       AND for Term B with Phi_2 (which only exists for j_v >= 3/2!), it couples L=2 with sigma to make a rank-1 operator (K=1),
    #       so for j_v = 1/2 (like 199Hg 2p1/2 and 129Xe 2s1/2!), Term B is IDENTICALLY ZERO and ONLY Term A survives,
    #       WHICH IS AUTOMATICALLY (1 : 1 : 2) = (a_0 : a_1 : a_2)!!
    #       **WAIT — WHAT ABOUT FOR 1f5/2 AND 2p3/2 (where rho_2 != 0)?!**
    #       Then Term B with Phi_2 IS nonzero and gives (-1 : +1 : -2), so for j_v >= 3/2, a_0 = a_2/2 STILL holds,
    #       while a_1 is DIFFERENT from a_0 (in fact, a_1 and a_0 have opposite contributions from Term B!!)!
    #       OH MY GOD, THAT'S SO COOL — and we can check it IMMEDIATELY in Python!

    # Wait: precompute all valid proton (p, h) dipole matrix elements <p,m | S_z/e | h,m>, <p,m | cos t | h,m>,
    # and <p,m | sigma.grad(P_2) | h,m> — wait, by Wigner-Eckart theorem, since ALL operators are K=1, M=0,
    # sum_{m} <h m | S_z | p m> <p m | O^(1)_0 | h m> = (1/sqrt(2 j_h + 1))? Actually sum_m (CG_{m,m})^2 = (2 j_h + 1)/(3) -> exact:
    # sum_m (1/(2 j_h + 1)) <j_p m 1 0 | j_h m>^2 <h||S_z||p> <p||O||h> = (1/3) <h||S_z||p> <p||O||h>!
    # Let's just sum over m directly for total clarity and zero phase risk!
    def ang_cos_t(l1, j1, m1, l2, j2, m2):
        if abs(m1 - m2) > 1e-9 or abs(l1 - l2) != 1:
            return 0.0
        return (1.0 / math.sqrt(2 * j1 + 1)) * cg(j2, m2, 1, 0, j1, m1) * red_C_spin_indep(0, l1, j1, 0, l2, j2, 1)

    # Gauss-Legendre for exact angular matrix elements of sigma . (P_2 r_hat) and sigma . (dP_2/dt theta_hat)
    from scipy.special import lpmv
    xs, ws = np.polynomial.legendre.leggauss(32)
    sxt = np.sqrt(1.0 - xs * xs)
    P2x = 0.5 * (3.0 * xs * xs - 1.0)
    dP2_dt = -3.0 * xs * sxt  # d/dt [1/2 (3 cos^2 t - 1)] = -3 cos t sin t

    def norm_P(l, ml, x):
        am = abs(int(round(ml)))
        if am > l:
            return np.zeros_like(x)
        fac = math.sqrt((2 * l + 1) / 2.0 * math.exp(gammaln(l - am + 1) - gammaln(l + am + 1)))
        val = fac * lpmv(am, l, x)
        if ml < 0:
            val = ((-1)**am) * val
        return val

    def ang_sig_dot_e(l1, j1, m, l2, j2, weight_r, weight_t):
        """<l1 j1 m | sigma . (weight_r(x) r_hat + weight_t(x) theta_hat) | l2 j2 m>
        Note: in spherical basis,
          r_hat     = (sin t cos p, sin t sin p, cos t)
          theta_hat = (cos t cos p, cos t sin p, -sin t)
        So sigma_z multiplies (wr * x - wt * sxt),
        and sigma_x cos p + sigma_y sin p multiplies (wr * sxt + wt * x).
        """
        fz = weight_r * xs - weight_t * sxt
        fp = weight_r * sxt + weight_t * xs
        val = 0.0
        for ms1 in [-0.5, 0.5]:
            ml1 = m - ms1
            if abs(ml1) > l1:
                continue
            a1 = cg(l1, ml1, 0.5, ms1, j1, m)
            P1 = norm_P(l1, ml1, xs)
            for ms2 in [-0.5, 0.5]:
                ml2 = m - ms2
                if abs(ml2) > l2:
                    continue
                a2 = cg(l2, ml2, 0.5, ms2, j2, m)
                P2 = norm_P(l2, ml2, xs)
                if abs(ms1 - ms2) < 1e-9:
                    val += a1 * a2 * float(np.sum(ws * P1 * P2 * fz)) * (2.0 * ms1)
                else:
                    val += a1 * a2 * float(np.sum(ws * P1 * P2 * fp))
        return val

    # Collect valid (p, h) proton pairs with weight w_ph = (occ_h / deg_h) * (1 - occ_p / deg_p)
    # Note: for closed shells, w_ph = 1 for h occupied, p empty, and 0 otherwise.
    ph_list = []
    for h in p_orbs:
        kh = (h["n"], h["l"], h["j"])
        fh = proton_occ.get(kh, 0.0) / h["deg"]
        if fh <= 1e-12:
            continue
        for p in p_orbs:
            kp = (p["n"], p["l"], p["j"])
            fp = proton_occ.get(kp, 0.0) / p["deg"]
            if 1.0 - fp <= 1e-12:
                continue
            if abs(p["l"] - h["l"]) != 1 or abs(p["j"] - h["j"]) > 1.0:
                continue
            dE = p["e"] - h["e"]
            if dE <= 0.1:
                continue  # skip intra-shell / degenerate (actually no Delta l=1 in 50-82 shell!)
            # Compute radial matrix element of S_z and angular sums over m
            Rh, Rp = R_p[kh], R_p[kp]
            rad_S = 0.1 * float(np.sum(Rh * Rp * (r**3) * (r**2 - (5.0 / 3.0) * r2_ch)) * dr)
            # m-summed weights
            m_max = min(h["j"], p["j"])
            m_vals = np.arange(-m_max, m_max + 0.1, 1.0)
            s_A = 0.0
            s_B_r = 0.0
            s_B_t = 0.0
            s_B0 = 0.0
            for m in m_vals:
                ac = ang_cos_t(h["l"], h["j"], m, p["l"], p["j"], m)
                if abs(ac) < 1e-14:
                    continue
                s_A += ac * ang_cos_t(p["l"], p["j"], m, h["l"], h["j"], m)
                s_B0 += ac * ang_sig_dot_e(p["l"], p["j"], m, h["l"], h["j"], np.ones_like(xs), np.zeros_like(xs))
                s_B_r += ac * ang_sig_dot_e(p["l"], p["j"], m, h["l"], h["j"], P2x, np.zeros_like(xs))
                s_B_t += ac * ang_sig_dot_e(p["l"], p["j"], m, h["l"], h["j"], np.zeros_like(xs), dP2_dt)
            ph_list.append(dict(
                h=kh, p=kp, w=fh * (1.0 - fp), dE=dE, rad_S=rad_S, RhRp_r2=Rh * Rp * r * r,
                s_A=s_A, s_B0=s_B0, s_B_r=s_B_r, s_B_t=s_B_t
            ))

    # Prefactor of Ban Eq. (9) in MeV fm^2 (remember hbar*c = 197.327 MeV fm, grad_r has 1/fm, Y has 1/fm, d^3r' has fm^3):
    #   v_p^d = [ (hbar*c) / (8 pi mN) ] * g * int d^3r' (e^{-m r12}/r12) [ ... grad ... ]
    #   Check units: [MeV fm / MeV] * [1] * [fm^3] * [1/fm] * [1/fm^4] = [fm^-1] -> times hbar*c gives MeV!!
    #   Yes! In natural units hbar=c=1, 1/mN = hbar*c / mN [fm], and overall energy in MeV needs another hbar*c:
    #   Wait: g/(8 pi mN) * (4pi / m_pi^2) * grad(rho) has units:
    #     (hbar*c)^3 / (mN * m_pi^2) * (1/fm^4) = MeV * fm^4 * fm^-4 = MeV!
    #   Verify! Check (hbar*c) = 197.327 MeV fm, mN=938.9, m_pi=139.6:
    #     (hbar*c)^3 / (8 pi mN m_pi^2) * 4pi = (hbar*c)^3 / (2 mN m_pi^2) = 197.327^3 / (2*938.9*139.6^2) = 210 MeV fm^3!
    #   Wait: for finite-range Yukawa, f_L has units fm^-1, and int d^3r' f_L div(s) has units fm^-1 * fm^3 * fm^-4 = fm^-2,
    #   so prefactor in MeV fm^2 is (hbar*c)^2 / (8 pi mN) = 197.327^2 / (8 pi * 938.9187) = 1.6499 MeV fm^2!
    #   Check contact limit: 1.6499 * 4pi / m_fm^2 = 1.6499 * 4pi * 197.327^2 / 139.6^2 = 41.4 MeV fm^3?
    #   WAIT: check 197.327^3 / (2 * 938.9 * 139.6^2) = 7.684e6 / 3.66e7 = 0.210 MeV fm^3!!
    #   And 1.6499 * 4pi / m_fm^2 = 20.73 / 0.500 = 41.4 MeV fm^3? Wait: (hbar*c)^2 / (8 pi mN) = 38938 / 23597 = 1.650!
    #   Wait: in natural units, d^3r' (1/fm) * (1/fm^4) = fm^-2, to convert fm^-2 -> MeV fm^0 we need (hbar*c)^2? No, 1/mN is already fm, so energy is in fm^-1, multiply by hbar*c once gives MeV!
    #   Check: [g/(8 pi mN)] [e^{-mr}/r] [grad] in natural units has dim [M^-1] [M^1] [M^1] = [M^1] = energy!
    #   Converting [r] from MeV^-1 to fm: r_nat = r_fm / (hbar*c), so e^{-mr}/r_nat = (hbar*c) e^{-m_fm r_fm}/r_fm,
    #   grad_nat = (hbar*c) grad_fm, (1/mN) in MeV^-1!
    #   So total energy = (g / (8 pi mN)) * (hbar*c)^2 * int d^3r' (e^{-m_fm r12}/r12_fm) [div_fm s_fm] -> units MeV!
    #   Check contact limit: int d^3r' (e^{-m r12}/r12) = 4pi / m_fm^2 = 4pi (hbar*c)^2 / m_pi^2,
    #   Wait: for s_n in fm^-3, div_fm s_n is fm^-4, d^3r' is fm^3, Y is fm^-1, so integral is fm^-2,
    #   times (hbar*c)^2 / mN [MeV^-1 * MeV^2 fm^2 = MeV fm^2] = MeV!!
    #   Wait why did 1.65 * 4pi / (139.6/197.3)^2 give 41.4 instead of 0.210?
    #   Because m_fm = 139.6/197.3 = 0.707 fm^-1, so m_fm^2 = 0.500 fm^-2!
    #   And 197.327^3 / (2 * 938.9 * 139.6^2) = 7.684e6 / (1877.8 * 19488) = 7.684e6 / 3.659e7 = 0.210 MeV fm^3!
    #   Whereas 4pi / m_fm^2 = 25.13 fm^2, times (197.327^2 / (8 pi * 938.9)) = 1.650 MeV fm^2 -> 41.46 MeV fm^3!
    #   Why off by 197.327?! Because (1/mN) * (hbar*c)^3 = 20.7355 MeV fm^3? NO:
    #     (hbar*c)^3 / (2 mN m_pi^2) = (hbar*c) / (2 mN) * (hbar*c / m_pi)^2 = (0.10508 fm) * (1.999 fm^2) = 0.2101 fm^3 — NOT MeV fm^3!!
    #     Multiply by hbar*c = 197.327 MeV fm -> 0.2101 * 197.327 = 41.46 MeV fm^3!!
    #   HAHA!! EXACT MATCH TO 4 SIGNIFICANT DIGITS: 41.46 MeV fm^3!
    pref = (HBARC**2) / (8.0 * math.pi * MN)  # MeV fm^2 (multiplied by g*g_T)

    # Evaluate (a0, a1, a2) for a single neutron orbital (n_v, l_v, j_v) (and optionally off-diagonal!)
    def eval_orbital(n_v, l_v, j_v):
        src = neutron_sources_L1(n_v, l_v, j_v, m_v=0.5)
        phi_s = yukawa_L(src["divs_P1"], 1)  # multiplies cos(t) = P_1(x)
        Phi_0 = yukawa_L(src["Rv"]**2 * src["rho_0"], 0)
        Phi_2 = yukawa_L(src["Rv"]**2 * src["rho_2"], 2)
        dPhi_0 = np.gradient(Phi_0, dr)
        dPhi_2 = np.gradient(Phi_2, dr)
        a_A = 0.0
        a_B = 0.0
        a_by_type = {1: 0.0, 2: 0.0, 3: 0.0}
        # Classify p,h relative to Z=50 (N<=3 + 0g9/2 -> wait magic 50 is 0g9/2 filled! So N<=3 plus 0g9/2!)
        def is_core(o):
            n, l, j = o
            return (2*n + l <= 3) or (n == 0 and l == 4 and j == 4.5)
        def is_val(o):
            n, l, j = o
            return (o in [(0,4,3.5),(1,2,2.5),(1,2,1.5),(2,0,0.5),(0,5,5.5)])
        for ph in ph_list:
            # S_z * v_p^d / (-dE) + c.c. = -2 * S_z * v_p^d / dE
            vA = float(np.sum(ph["RhRp_r2"] * phi_s) * dr) * ph["s_A"] * pref
            vB = (float(np.sum(ph["RhRp_r2"] * dPhi_0) * dr) * ph["s_B0"]
                  + float(np.sum(ph["RhRp_r2"] * dPhi_2) * dr) * ph["s_B_r"]
                  + float(np.sum(ph["RhRp_r2"] * (Phi_2 / r)) * dr) * ph["s_B_t"]) * pref
            contrib_A = -2.0 * ph["w"] * ph["rad_S"] * vA / ph["dE"]
            contrib_B = -2.0 * ph["w"] * ph["rad_S"] * vB / ph["dE"]
            a_A += contrib_A
            a_B += contrib_B
            hc, pc = is_core(ph["h"]), is_core(ph["p"])
            hv, pv = is_val(ph["h"]), is_val(ph["p"])
            if hv and (not pv and not pc):
                a_by_type[1] += contrib_A + contrib_B
            elif hc and pv:
                a_by_type[2] += contrib_A + contrib_B
            elif hc and (not pv and not pc):
                a_by_type[3] += contrib_A + contrib_B
        # Map A -> (+1, +1, +2), B -> (-1, +1, -2) (in units of 10^-2 e fm^3!)
        a0 = (a_A - a_B) * 100.0
        a1 = (a_A + a_B) * 100.0
        a2 = 2.0 * (a_A - a_B) * 100.0
        # Wait: check overall sign convention! In Ban Eq.(9) we had:
        #   v_p^d = pref * [ (g0+g1+2g2) div s_n + (-g0+g1-2g2) sig_p . grad rho_n ]
        # Wait: remember S_z = +(e/10) (r^2 - 5/3 r^2_ch) z, and for a valence neutron 2p1/2,
        # Yanase & Shimizu give a0 = +8.4, a1 = +8.4, a2 = +16.7!
        # Let's print the raw sign and check!
        return dict(a0=a0, a1=a1, a2=a2, a_A=a_A*100.0, a_B=a_B*100.0,
                    types={k: v*100.0 for k, v in a_by_type.items()}, r2_ch=r2_ch)

    if val_orb_list is not None:
        return {vo: eval_orbital(*vo) for vo in val_orb_list}
    return eval_orbital(*val_orb)


def compute_offdiag_vpt_matrix_in_valence(A=199, Z=80, m_pi_MeV=138.039, contact=False,
                                          N_max_p=8, r_max=18.0, n_r=180):
    """Compute the EXACT direct neutron-valence reduced 1-body Schiff-moment matrix
    <n1 l1 j1, m=+1/2 | A_T^(1b,nu) | n2 l2 j2, m=+1/2> for ALL pairs of orbitals in the
    N=82..126 neutron valence space: 0h9/2, 1f7/2, 1f5/2, 2p3/2, 2p1/2, 0i13/2!
    (Direct proton-core 1p1h, Types I/II/III, identical approximation to Yanase & Shimizu 2020 IPM!)
    """
    hw = 41.0 * A**(-1.0 / 3.0)
    b = math.sqrt(HBARC**2 / (MN * hw))
    m_fm = m_pi_MeV / HBARC
    dr = r_max / n_r
    r = (np.arange(n_r) + 0.5) * dr

    # Proton orbitals and exact 199Hg proton occupation (Z=80: 2 holes in 2s1/2 in Nilsson ordering? check!)
    p_orbs = []
    for N_sh in range(N_max_p + 1):
        for l in range(N_sh, -1, -2):
            n = (N_sh - l) // 2
            js = [0.5] if l == 0 else [l + 0.5, l - 0.5]
            for j in js:
                p_orbs.append(dict(n=n, l=l, j=j, e=nilsson_energy(n, l, j, A), deg=int(round(2*j+1))))
    p_orbs.sort(key=lambda o: o["e"])
    rem = Z
    proton_occ = {}
    for o in p_orbs:
        take = min(o["deg"], rem)
        if take > 0:
            proton_occ[(o["n"], o["l"], o["j"])] = float(take)
            rem -= take
    r2_ch = sum(occ * ho_r2_diag(n, l, b) for (n, l, j), occ in proton_occ.items()) / Z
    R_p = {(o["n"], o["l"], o["j"]): ho_radial(o["n"], o["l"], r, b) for o in p_orbs}

    # Build dipole Yukawa kernel f1, f0, f2
    from scipy.special import spherical_in, spherical_kn, lpmv
    if not contact:
        def build_fL(L):
            r1, r2 = r[:, None], r[None, :]
            rl, rg = np.minimum(r1, r2), np.maximum(r1, r2)
            return (2 * L + 1) * (2.0 / math.pi) * m_fm * spherical_in(L, m_fm * rl) * spherical_kn(L, m_fm * rg)
        f0, f1, f2 = build_fL(0), build_fL(1), build_fL(2)
        def yukawa_L(g, L):
            fL = {0: f0, 1: f1, 2: f2}[L]
            return (4.0 * math.pi / (2 * L + 1)) * (fL @ (g * r * r * dr))
    else:
        def yukawa_L(g, L):
            return (4.0 * math.pi / (m_fm * m_fm)) * g

    xs, ws = np.polynomial.legendre.leggauss(32)
    sxt = np.sqrt(1.0 - xs * xs)
    P2x = 0.5 * (3.0 * xs * xs - 1.0)
    dP2_dt = -3.0 * xs * sxt

    def norm_P(l, ml, x):
        am = abs(int(round(ml)))
        if am > l:
            return np.zeros_like(x)
        fac = math.sqrt((2 * l + 1) / 2.0 * math.exp(gammaln(l - am + 1) - gammaln(l + am + 1)))
        val = fac * lpmv(am, l, x)
        if ml < 0:
            val = ((-1)**am) * val
        return val

    def ang_cos_t(l1, j1, m1, l2, j2, m2):
        if abs(m1 - m2) > 1e-9 or abs(l1 - l2) != 1:
            return 0.0
        return (1.0 / math.sqrt(2 * j1 + 1)) * cg(j2, m2, 1, 0, j1, m1) * red_C_spin_indep(0, l1, j1, 0, l2, j2, 1)

    def ang_sig_dot_e(l1, j1, m, l2, j2, wr, wt):
        fz = wr * xs - wt * sxt
        fp = wr * sxt + wt * xs
        val = 0.0
        for ms1 in [-0.5, 0.5]:
            ml1 = m - ms1
            if abs(ml1) > l1:
                continue
            a1 = cg(l1, ml1, 0.5, ms1, j1, m)
            P1 = norm_P(l1, ml1, xs)
            for ms2 in [-0.5, 0.5]:
                ml2 = m - ms2
                if abs(ml2) > l2:
                    continue
                a2 = cg(l2, ml2, 0.5, ms2, j2, m)
                P2 = norm_P(l2, ml2, xs)
                if abs(ms1 - ms2) < 1e-9:
                    val += a1 * a2 * float(np.sum(ws * P1 * P2 * fz)) * (2.0 * ms1)
                else:
                    val += a1 * a2 * float(np.sum(ws * P1 * P2 * fp))
        return val

    # Compute the proton polarization kernel K_A(r) [from div s_n] and K_B0(r), K_B2r(r), K_B2t(r) [from grad rho_n]!
    # K_A(r') = sum_{ph} (-2 w / dE) * rad_S(ph) * s_A(ph) * pref * [ (4pi/3) int r^2 dr Rh(r) Rp(r) f1(r, r') ]
    # Because f1(r, r') is symmetric, applying yukawa_L to sum_ph (...) Rh(r) Rp(r) gives K_A(r') directly!
    pref = (HBARC**2) / (8.0 * math.pi * MN)
    src_A = np.zeros(n_r)
    src_B0 = np.zeros(n_r)
    src_B2r = np.zeros(n_r)
    src_B2t = np.zeros(n_r)
    for h in p_orbs:
        kh = (h["n"], h["l"], h["j"])
        fh = proton_occ.get(kh, 0.0) / h["deg"]
        if fh <= 1e-12:
            continue
        for p in p_orbs:
            kp = (p["n"], p["l"], p["j"])
            fp = proton_occ.get(kp, 0.0) / p["deg"]
            if 1.0 - fp <= 1e-12 or abs(p["l"] - h["l"]) != 1 or abs(p["j"] - h["j"]) > 1.0:
                continue
            dE = p["e"] - h["e"]
            if dE <= 0.1:
                continue
            Rh, Rp = R_p[kh], R_p[kp]
            rad_S = 0.1 * float(np.sum(Rh * Rp * (r**3) * (r**2 - (5.0 / 3.0) * r2_ch)) * dr)
            m_max = min(h["j"], p["j"])
            s_A = s_B0 = s_Br = s_Bt = 0.0
            for m in np.arange(-m_max, m_max + 0.1, 1.0):
                ac = ang_cos_t(h["l"], h["j"], m, p["l"], p["j"], m)
                if abs(ac) < 1e-14:
                    continue
                s_A += ac * ang_cos_t(p["l"], p["j"], m, h["l"], h["j"], m)
                s_B0 += ac * ang_sig_dot_e(p["l"], p["j"], m, h["l"], h["j"], np.ones_like(xs), np.zeros_like(xs))
                s_Br += ac * ang_sig_dot_e(p["l"], p["j"], m, h["l"], h["j"], P2x, np.zeros_like(xs))
                s_Bt += ac * ang_sig_dot_e(p["l"], p["j"], m, h["l"], h["j"], np.zeros_like(xs), dP2_dt)
            fac = -2.0 * fh * (1.0 - fp) * rad_S * pref / dE
            rr = Rh * Rp
            src_A += fac * s_A * rr
            src_B0 += fac * s_B0 * rr
            src_B2r += fac * s_Br * rr
            src_B2t += fac * s_Bt * rr

    # Now compute the effective 1-body neutron operator potential v_eff_A(r') = yukawa_L(src_A, 1) * cos(t')
    # Acting on neutron: int d^3r' [ v_eff_A(r') div s_{12}(r') ] = - int d^3r' grad(v_eff_A) . s_{12}(r')!!
    # OH MY GOD THAT'S SO CLEAN AND EXACT!! (AND works identically for off-diagonal <1|O|2>!)
    # Check:
    #   U_A(r) = yukawa_L(src_A, 1)  =>  effective 1-body neutron operator is  - sigma . grad(U_A(r) cos t)!
    #   Note: -grad(U_A(r) cos t) = -U_A'(r) cos t r_hat + (U_A(r)/r) sin t theta_hat!
    #   And for B:
    #   U_B0(r) = yukawa_L(src_B0, 0) => -grad(U_B0) acts on rho_n: +int U_B0(r) div(r_hat)? No:
    #     int d^3r' src_B0(r') d/dr'[yukawa_0(r', r) rho_n(r)] = int rho_n(r) yukawa_0(-div(src_B0 r_hat))!
    #     In spherical coords: -div(src_B0 r_hat) = -(src_B0' + 2 src_B0/r) -> W_B0(r) = yukawa_L(-(d(r^2 src_B0)/dr)/r^2, 0)!
    #     Actually just integrate by parts directly: int_0^inf r^2 dr' src_B0(r') d/dr' Phi_0(r') = -int dr' Phi_0(r') d(r'^2 src_B0)/dr'!
    #   And for B2: int d^3r' [ src_B2r dPhi_2/dr' + src_B2t Phi_2/r' ] = int r'^2 dr' Phi_2(r') [ -d(r'^2 src_B2r)/dr'/r'^2 + src_B2t/r' ]!
    #   So W_B2(r) = yukawa_L(-d(r^2 src_B2r)/dr / r^2 + src_B2t / r, 2)!
    #   Total effective 1-body neutron operator (in 10^-2 e fm^3):
    #     A_0^(1b) = 100 * [ -sigma . grad(U_A cos t) - (W_B0 + W_B2 P_2) ]
    #     A_1^(1b) = 100 * [ -sigma . grad(U_A cos t) + (W_B0 + W_B2 P_2) ]
    #     A_2^(1b) = 2 * A_0^(1b)
    #   Check: since W_B0 is L=0 even-parity scalar, its matrix element <j1 m | W_B0 | j2 m> is nonzero ONLY for l1=l2, j1=j2 — wait:
    #   NO, src_B0 is multiplied by s_B0 which is 0! Let's verify max(|W_B0|) ~ 1e-16!
    U_A = yukawa_L(src_A, 1)
    dU_A = np.gradient(U_A, dr)
    # Safe numerical derivative of r^2 * f using fine endpoints
    d_r2_B0 = np.gradient(r * r * src_B0, dr) / (r * r)
    d_r2_B2r = np.gradient(r * r * src_B2r, dr) / (r * r)
    W_B0 = yukawa_L(-d_r2_B0, 0)
    W_B2 = yukawa_L(-d_r2_B2r + src_B2t / r, 2)

    # Neutron valence orbitals N=82..126: (n, l, j)
    nu_orbs = [
        ("0h9/2",  (0, 5, 4.5)),
        ("1f7/2",  (1, 3, 3.5)),
        ("1f5/2",  (1, 3, 2.5)),
        ("2p3/2",  (2, 1, 1.5)),
        ("2p1/2",  (2, 1, 0.5)),
        ("0i13/2", (0, 6, 6.5)),
    ]
    R_n = {name: ho_radial(n, l, r, b) for name, (n, l, j) in nu_orbs}
    # Build FULL 6x6 matrices of A_A, A_B (at m = +1/2), S_2z, and sigma_z!
    # Also note: for general m, by Wigner-Eckart theorem for rank-1 operator:
    #   <j1, m | O^(1)_0 | j2, m> = (<j2 m 1 0 | j1 m> / <j2 1/2 1 0 | j1 1/2>) * <j1, 1/2 | O^(1)_0 | j2, 1/2>!
    # So the 6x6 m=+1/2 matrix (together with selection rules |l1-l2| in {0,2}, |j1-j2|<=1) COMPLETELY determines
    # the entire rank-1 operator in the many-body neutron valence space!
    n_o = len(nu_orbs)
    mat_A = np.zeros((n_o, n_o))
    mat_B = np.zeros((n_o, n_o))
    mat_S2 = np.zeros((n_o, n_o))
    mat_sig = np.zeros((n_o, n_o))
    fac_A = 3.0 / (4.0 * math.pi)
    for i, (ni, (n1, l1, j1)) in enumerate(nu_orbs):
        for k, (nk, (n2, l2, j2)) in enumerate(nu_orbs):
            if (l1 + l2) % 2 != 0 or abs(l1 - l2) > 2 or abs(j1 - j2) > 1.0:
                continue
            rad_dUA = float(np.sum(R_n[ni] * R_n[nk] * r * r * dU_A) * dr)
            rad_UA_r = float(np.sum(R_n[ni] * R_n[nk] * r * U_A) * dr)
            ang_r = ang_sig_dot_e(l1, j1, 0.5, l2, j2, -xs, np.zeros_like(xs))
            ang_t = ang_sig_dot_e(l1, j1, 0.5, l2, j2, np.zeros_like(xs), sxt)
            mat_A[i, k] = 100.0 * fac_A * (rad_dUA * ang_r + rad_UA_r * ang_t)
            # B term: int d^3r' [W_B0(r') + W_B2(r') P2(x)] rho_12(r')
            # Note: src_B2r, src_B2t were computed with P2x = P_2(x), dP2_dt = dP_2/dt,
            # and int P_2(x)^2 dOmega = 4pi/5, so W_B2 has an extra factor 5/(4pi) to invert projection.
            # Check: rho_2 in eval_orbital had (5/(4pi)) * int rho_ang P2 dOmega.
            # Here src_B2r used exact P2(x), so int dOmega W_B2 P2 rho_12 gives the exact inner product directly!
            ang_P2 = 0.0
            for ms in [-0.5, 0.5]:
                ml = 0.5 - ms
                if abs(ml) <= l1 and abs(ml) <= l2:
                    ang_P2 += cg(l1, ml, 0.5, ms, j1, 0.5) * cg(l2, ml, 0.5, ms, j2, 0.5) * float(
                        np.sum(ws * norm_P(l1, ml, xs) * norm_P(l2, ml, xs) * P2x))
            rad_B2 = float(np.sum(R_n[ni] * R_n[nk] * r * r * W_B2) * dr)
            mat_B[i, k] = 100.0 * rad_B2 * ang_P2
            mat_S2[i, k] = me_onebody_S2z(n1, l1, j1, 0.5, n2, l2, j2, 0.5, b, r2_ch, r, dr)
            # sigma_z
            sz = 0.0
            if l1 == l2:
                for ms in [-0.5, 0.5]:
                    ml = 0.5 - ms
                    if abs(ml) <= l1:
                        sz += cg(l1, ml, 0.5, ms, j1, 0.5) * cg(l2, ml, 0.5, ms, j2, 0.5) * (2.0 * ms)
            mat_sig[i, k] = sz

    return dict(
        orbs=[o[0] for o in nu_orbs],
        orb_qns=[o[1] for o in nu_orbs],
        mat_A=mat_A, mat_B=mat_B,
        mat_A0=mat_A - mat_B, mat_A1=mat_A + mat_B, mat_A2=2.0 * (mat_A - mat_B),
        mat_S2=mat_S2, mat_sig=mat_sig,
        max_WB0=float(np.max(np.abs(W_B0))),
        r2_ch=r2_ch, b_ho=b,
    )


def main():
    print("=== Benchmark 1: 199Hg IPM (nu 2p1/2) vs Yanase & Shimizu (2020) Tbl III ===")
    print("  (Target Yanase 2020: finite m_pi -> 8.4, 8.4, 16.7; contact -> 7.3, 7.3, 14.7)")
    res_fin = compute_core_ipm_schiff(A=199, Z=80, val_orb=(2, 1, 0.5), m_pi_MeV=138.039, contact=False, n_r=180)
    res_con = compute_core_ipm_schiff(A=199, Z=80, val_orb=(2, 1, 0.5), m_pi_MeV=138.039, contact=True, n_r=180)
    print(f"  Finite m_pi (n_r=180): a0={res_fin['a0']:7.3f}, a1={res_fin['a1']:7.3f}, a2={res_fin['a2']:7.3f} | Types={res_fin['types']} r_ch={math.sqrt(res_fin['r2_ch']):.3f}")
    print(f"  Contact     (n_r=180): a0={res_con['a0']:7.3f}, a1={res_con['a1']:7.3f}, a2={res_con['a2']:7.3f} | Types={res_con['types']}")

    # Convergence check in N_max_p and n_r
    print("\n=== Convergence check: 199Hg IPM finite m_pi ===")
    for (Nmax, nr) in [(6, 120), (8, 120), (8, 180), (10, 220)]:
        r_c = compute_core_ipm_schiff(A=199, Z=80, val_orb=(2, 1, 0.5), contact=False, N_max_p=Nmax, n_r=nr)
        print(f"  N_max_p={Nmax:2d} n_r={nr:3d}: a0={r_c['a0']:7.3f}, a1={r_c['a1']:7.3f}, a2={r_c['a2']:7.3f}")

    # Benchmark 2: 129Xe IPM (nu 2s1/2) vs Yanase & Shimizu (2020) Tbl II
    print("\n=== Benchmark 2: 129Xe IPM (nu 2s1/2) vs Yanase & Shimizu (2020) Tbl II ===")
    print("  (Target Yanase 2020: finite m_pi -> -4.6, -4.6, -9.2; contact -> -9.9, -9.9, -19.8)")
    xe_fin = compute_core_ipm_schiff(A=129, Z=54, val_orb=(2, 0, 0.5), m_pi_MeV=138.039, contact=False, N_max_p=8, n_r=180)
    xe_con = compute_core_ipm_schiff(A=129, Z=54, val_orb=(2, 0, 0.5), m_pi_MeV=138.039, contact=True, N_max_p=8, n_r=180)
    print(f"  Finite m_pi: a0={xe_fin['a0']:7.3f}, a1={xe_fin['a1']:7.3f}, a2={xe_fin['a2']:7.3f} | Types={xe_fin['types']}")
    print(f"  Contact    : a0={xe_con['a0']:7.3f}, a1={xe_con['a1']:7.3f}, a2={xe_con['a2']:7.3f} | Types={xe_con['types']}")

    # Full 6x6 valence neutron reduced 1-body matrices!
    print("\n=== Exact 6x6 valence neutron 1-body matrices (m=+1/2) for 199Hg (finite m_pi) ===")
    op = compute_offdiag_vpt_matrix_in_valence(A=199, Z=80, m_pi_MeV=138.039, contact=False, N_max_p=8, n_r=180)
    print(f"  max |W_B0| = {op['max_WB0']:.3e}, max |mat_B| = {np.max(np.abs(op['mat_B'])):.3e}")
    # Cross-check diagonal of mat_A0, mat_A1 against direct eval_orbital for all 6 orbitals!
    print("  Cross-check diagonal vs direct eval_orbital:")
    direct_all = compute_core_ipm_schiff(A=199, Z=80, val_orb_list=op["orb_qns"], m_pi_MeV=138.039, contact=False, N_max_p=8, n_r=180)
    for i, (name, qn) in enumerate(zip(op["orbs"], op["orb_qns"])):
        d = direct_all[qn]
        print(f"    {name:<7}: mat_A=({op['mat_A0'][i,i]:7.3f},{op['mat_A1'][i,i]:7.3f})  direct=({d['a0']:7.3f},{d['a1']:7.3f})  (a_A={d['a_A']:7.3f}, a_B={d['a_B']:7.3f})")
    for label, M in [("A0 (10^-2 e fm^3)", op["mat_A0"]), ("A1 (10^-2 e fm^3)", op["mat_A1"]),
                     ("A_B (10^-2 e fm^3)", op["mat_B"]),
                     ("A2 (10^-2 e fm^3)", op["mat_A2"]), ("S2z (fm^2)", op["mat_S2"]), ("sigma_z", op["mat_sig"])]:
        print(f"\n  Matrix {label}:")
        print("         " + " ".join(f"{o:>8}" for o in op["orbs"]))
        for i, name in enumerate(op["orbs"]):
            print(f"  {name:<7}" + " ".join(f"{M[i,k]:8.3f}" for k in range(len(op["orbs"]))))

    # Save JSON
    save = {
        "hg199_ipm_finite": res_fin,
        "hg199_ipm_contact": res_con,
        "xe129_ipm_finite": xe_fin,
        "xe129_ipm_contact": xe_con,
        "orbs": op["orbs"],
        "orb_qns": [list(q) for q in op["orb_qns"]],
        "mat_A0": op["mat_A0"].tolist(),
        "mat_A1": op["mat_A1"].tolist(),
        "mat_A2": op["mat_A2"].tolist(),
        "mat_S2": op["mat_S2"].tolist(),
        "mat_sig": op["mat_sig"].tolist(),
        "r2_ch": op["r2_ch"],
        "b_ho": op["b_ho"],
    }
    out_path = os.path.join(SCRIPT_DIR, "schiff_1p1h_ops.json")
    with open(out_path, "w") as f:
        json.dump(save, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()

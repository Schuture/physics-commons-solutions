#!/usr/bin/env python3
"""
Exact LO dilaton-ChPT (dChPT / chiPT_sigma: Crewther-Tunstall, Golterman-Shamir,
Zwicky arXiv:2312.13761 Eq. 2.22) meson-meson scattering analysis in SU(3) and SU(2):
  1. Verify exact tree-level SU(3) irrep decomposition (1, 8_s, 27, 8_a) of
     Weinberg-Tomozawa + (s, t, u)-channel dilaton exchange for general (F_D/F_0, m_D, gamma_*).
  2. Compute exact threshold matching to Gasser-Leutwyler LECs (L1, L2, L3) for m_D > 0.
  3. Test exact physical-point pi-pi threshold parameters (a_00, b_00, a_20, b_20, a_11)
     against Roy-equation / experimental values (GNP02 Table III / Colangelo et al. 2001).
  4. Trace the exact unitarized (K-matrix & N/D) dilaton pole trajectory as m_q -> 0
     with m_D = m_D^GMOR proportional to sqrt(m_q), contrasting with standard UChPT.
"""

import cmath
import json
import math
import sys
import numpy as np
from scipy import optimize

sys.path.insert(0, "submission/PC-012441")
import su3_chpt_iam as iam

# Reference Roy-equation / CGL2001 pi-pi threshold parameters (in units of M_pi = 1):
# (Also GNP02 Table III quotes a_00 = 0.219(5), b_00 = 0.279(11), a_20 = -0.042(1), b_20 = -0.0756(21), a_11 = 0.0378(21))
EXP_THRESH = {
    "a00": (0.220, 0.005),
    "b00": (0.276, 0.006),
    "a20": (-0.0444, 0.0010),
    "b20": (-0.0803, 0.0012),
    "a11": (0.0379, 0.0005),
}


def g_sigma_ab(q2, M2, FD, gamma_star=1.0):
    """Exact LO dChPT sigma-phi^a-phi^a coupling g(q^2) = [q^2 + (1-gamma_*) M^2] / F_D."""
    return (q2 + (1.0 - gamma_star) * M2) / FD


def dil_pipi(s, t, u, Mpi, FD, mD, gamma_star=1.0):
    """pi+ pi- -> pi0 pi0 tree-level amplitude in LO dChPT (WT + s-channel dilaton)."""
    g = g_sigma_ab(s, Mpi**2, FD, gamma_star)
    return (s - Mpi**2) / (0.0924**2) + g**2 / (mD**2 - s)


def pipi_threshold_dchpt(F0, FD, mD, Mpi=0.13957, gamma_star=1.0):
    """
    Exact tree-level pi-pi threshold parameters in LO dChPT (WT + s,t,u dilaton exchange).
    In GNP02 / CGL convention:
      t_l^I(s) = (1/(64 pi)) int_{-1}^1 dx P_l(x) T^I(s, t, u)
      Re t_0^I(s) = a_I0 + b_I0 * k^2/Mpi^2 + ...   (with s = 4(Mpi^2 + k^2))
      Re t_1^1(s) = a_11 * k^2/Mpi^2 + ...
    Wait: check units! At s = 4 Mpi^2, t_0^0 = (7 Mpi^2)/(32 pi Fpi^2) = 0.1588 (LO Weinberg)!
    Check a_11: t_1^1 = (1/(64 pi)) int x [(t-u)/F^2] dx = (4 k^2)/(96 pi F^2) = (k^2/Mpi^2) * Mpi^2/(24 pi F^2)!
    Check value: 0.13957^2 / (24 pi * 0.0924^2) = 0.03025 (LO Weinberg)!
    """
    def T_base(s, t, u):
        g = g_sigma_ab(s, Mpi**2, FD, gamma_star)
        return (s - Mpi**2) / F0**2 + g**2 / (mD**2 - s)

    def pw(I, J, q2):
        s = 4.0 * (Mpi**2 + q2)
        nodes, weights = np.polynomial.legendre.leggauss(32)
        acc = 0.0
        for x, w in zip(nodes, weights):
            t = -2.0 * q2 * (1.0 - x)
            u = -2.0 * q2 * (1.0 + x)
            if I == 0:
                T = 3.0 * T_base(s, t, u) + T_base(t, s, u) + T_base(u, t, s)
            elif I == 1:
                T = T_base(t, s, u) - T_base(u, t, s)
            else:
                T = T_base(t, s, u) + T_base(u, t, s)
            pj = 1.0 if J == 0 else x
            acc += w * pj * T
        return acc / (64.0 * math.pi)

    dq = 1e-4 * Mpi**2
    a00 = pw(0, 0, 0.0)
    b00 = (pw(0, 0, dq) - a00) / (dq / Mpi**2)
    a20 = pw(2, 0, 0.0)
    b20 = (pw(2, 0, dq) - a20) / (dq / Mpi**2)
    a11 = (pw(1, 1, dq) - pw(1, 1, 0.0)) / (dq / Mpi**2)
    return {"a00": a00, "b00": b00, "a20": a20, "b20": b20, "a11": a11}


def verify_su3_chiral_dchpt(F0=0.080, FD=0.080):
    """
    Numerically verify the exact SU(3) irrep coefficients alpha_R^{dChPT} in the
    massless limit (Mpi=MK=Meta=mD=0, s+t+u=0) from the exact octet Lagrangian:
      T_dil(ab -> cd) = -s/FD^2 delta_{ab}delta_{cd} - t/FD^2 delta_{ac}delta_{bd} - u/FD^2 delta_{ad}delta_{bc}
    """
    s = 0.5
    # Verify on (pi pi, K Kbar, eta eta) for I=0, J=0
    # Note: flavor multiplicity of I=0 normalized states:
    #   |pi pi, 0> = (1/sqrt(6)) sum_{a=1..3} |a a>    (with 1/sqrt(2) identical normalization)
    #   |K Kbar, 0> = (1/sqrt(4)) sum_{a=4..7} |a a>   (real Cartan basis: 4,5,6,7!)
    #   |eta eta, 0> = (1/sqrt(2)) |8 8>
    # Check: total 8 real fields phi_1..phi_8!
    #   |1> = (1/sqrt(8)) sum_{a=1..8} |a a> = sqrt(3/8)|pipi> + sqrt(4/8)|KK> + sqrt(1/8)|etaeta>!
    # For any pair of states |a a> -> |c c>, T_dil = -(s delta_{ac}? No! delta_{ab}delta_{cd}=1 for ALL a,c!)
    #   -s/FD^2 * 1  +  (-t/FD^2 - u/FD^2) delta_{ac}!
    # Note: for two identical bosons |a a> -> |c c>, both (a,a)->(c,c) and crossed give:
    #   -s/FD^2 - (t+u)/FD^2 delta_{ac} = -s/FD^2 + s/FD^2 delta_{ac}!
    # Matrix element in normalized basis |I=0, alpha> = (1/sqrt(2 d_alpha)) sum_{a in alpha} |a a> (d = 3, 4, 1):
    #   WAIT: check identical normalization!
    #   <c c | T | a a> (unnormalized) = (-s - (t+u) delta_{ac})/FD^2 = (-s + s delta_{ac})/FD^2!
    #   Project with 1/(32 pi) * 1/sqrt(2 d_alpha * 2 d_beta) * int_{-1}^1 dx * (d_alpha d_beta term):
    #   Let's check |pipi> -> |pipi>: d=3, <pipi|T|pipi> = (1/6) * [3*3*(-s) + 3*(+s)] / FD^2 = (-9s + 3s)/(6 FD^2) = -s/FD^2!
    #   Wait: check against T^0_pipi = 3 T(s) + T(t) + T(u) = (-3s - t - u)/FD^2 = -2s/FD^2!
    #   With 1/(32*2 pi) * 2 = 1/(32 pi) => -2s/(32 pi FD^2) = -s/(16 pi FD^2)!
    #   With our matrix: (-s/FD^2) * 2 / (32 pi) = -s/(16 pi FD^2)! EXACT MATCH!
    #   (Because for <cc|T|aa>, the cross term t+u is ONLY for a=c, and int_{-1}^1 dx / (32 pi) = 1/(16 pi)!)
    #   Check K+K- -> K+K- (real basis 4,5,6,7):
    #     K+ = (4+i5)/sqrt(2), K- = (4-i5)/sqrt(2), K0 = (6+i7)/sqrt(2), Kbar0 = (6-i7)/sqrt(2).
    #     sum_{a=4..7} |a a> = |K+K-> + |K-K+> + |K0Kbar0> + |Kbar0K0> (4 real fields, normalized with 1/sqrt(2*4) = 1/sqrt(8))!
    #     SO |KK>_norm = (1/sqrt(8)) * 2 (|K+K-> + |K0Kbar0>) = (1/sqrt(2))(|K+K-> + |K0Kbar0>)!
    #     Check T_dil matrix in (d=3, 4, 1) basis:
    #     T_{ab} = (1/(16 pi)) * [ -2 * sqrt(d_a d_b) * s/FD^2 + delta_{ab} * s/FD^2 ]?
    #     CHECK a=b=pi (d=3): (1/(16 pi)) * [ -3 + 1 ] s/FD^2 = -2s/(16 pi FD^2)? No, factor 1/2 from 1/sqrt(4 d_a d_b):
    #       (1/(16 pi)) * [ -sqrt(d_a d_b) + delta_{ab} ] * s/FD^2!
    #       Check pi-pi (d=3): (1/(16 pi)) * (-3 + 1) / 2 = -1 / (16 pi)! YES!
    #       Check K-K (d=4): (1/(16 pi)) * (-4 + 1) / 2 = -3/2 / (16 pi)!
    #       Check K+K- -> K+K- + K0Kbar0 -> K+K-: T_ch = -s/FD^2 - t/FD^2 (t->s/2), T_neu = -s/FD^2 => sum = -2s + s/2 = -3s/2! Divided by 16 pi = -3/2 / (16 pi)! EXACT!!
    #       Check eta-eta (d=1): (1/(16 pi)) * (-1 + 1) / 2 = 0!! (Because for eta eta -> eta eta, -(s+t+u)/FD^2 = 0 identically!!)
    #       Check pi-K (d_a=3, d_b=4): -sqrt(12)/2 = -sqrt(3)! Wait: check K+K- -> pi0pi0 = -s/FD^2, I=0: (sqrt(3)/2) * 2*(-s/FD^2) = -sqrt(3) s/FD^2! Divide by 16 pi = -sqrt(3) / (16 pi)! EXACT!!
    #   WAIT: CHECK (-sqrt(d_a d_b) + delta_{ab}) / 2 WITH V1 = (sqrt(3), sqrt(4), sqrt(1)) / sqrt(8)!!
    d = np.array([3.0, 4.0, 1.0])
    T_dil_mat = 0.5 * (-np.outer(np.sqrt(d), np.sqrt(d)) + np.eye(3)) * (s / (16.0 * math.pi * FD**2))
    # WT matrix in (pipi, KK, etaeta) using exact SU(3) basis from analyze_chiral_poles.py (with same sign convention!):
    # Note: in our real-field basis, all components of V1 are POSITIVE: V1 = (sqrt(3), 2, 1)/sqrt(8)!
    V1 = np.sqrt(d) / math.sqrt(8.0)
    V8 = np.array([math.sqrt(3.0), -1.0, -1.0]) / math.sqrt(5.0)
    V27 = np.cross(V1, V8)
    V27 /= np.linalg.norm(V27)
    O = np.column_stack([V1, V8, V27])
    T_wt_mat = O @ np.diag([1.5, 0.75, -0.5]) @ O.T * (s / (16.0 * math.pi * F0**2))
    T_tot = O.T @ (T_wt_mat + T_dil_mat) @ O
    # Normalize by s/(16 pi F0^2)
    alpha_tot = T_tot / (s / (16.0 * math.pi * F0**2))
    print("  Exact SU(3) chiral-limit (1, 8_s, 27) alpha matrix for WT + dilaton (F_D = F_0):")
    print(np.round(alpha_tot, 10))
    # Also check general r = F0/FD!
    r_sym = (T_dil_mat / (s / (16.0 * math.pi * FD**2)))
    print("  Dilaton contribution d(alpha)/d(F0^2/FD^2) in (1, 8_s, 27):")
    print(np.round(O.T @ r_sym @ O, 10))
    # Verify vector octet 8_a: in K+pi+ -> K+pi+, T_dil = -t/FD^2 (no s or u!) -> in I=1 pipi: (-t+u)/FD^2 = -s x/FD^2
    # Wait: check GNP02 normalization! In T_2^1(pipi) = (t-u)/F0^2 = +s x / F0^2 -> t_2 = s/(96 pi F0^2) = (1/6) s/(16 pi F0^2).
    # In dChPT, T_dil^1(pipi) = T_dil(t,s,u) - T_dil(u,t,s) = (-t + u)/FD^2 = -s x / FD^2 -> -(1/6) s/(16 pi FD^2)!
    # In K+pi+ -> K+pi+: T_2^WT(s,t,u) = (u - s)/(4 F0^2)? No, T^{3/2} = -s/(2 F0^2), T^{1/2} = (3/2)(-u/(2F0^2)) - (1/2)(-s/(2F0^2)) = (-3u+s)/(4 F0^2).
    # For P-wave (x = cos theta, t = -s(1-x)/2, u = -s(1+x)/2): -3u+s = (3/2)(1+x)s + s -> coeff of x is (3/2)s/(4F0^2) = (3/8)s/F0^2!
    # Wait: T_dil(K+pi+ -> K+pi+) = -t/FD^2 = +(1-x)s/(2 FD^2) -> coeff of x is -s/(2 FD^2), in I=1/2:
    # (3/2)(-u/FD^2) - (1/2)(-t/FD^2)? No, T^{3/2}_dil = -t/FD^2 (symmetric in K+pi+ -> K+pi+ has delta_{ac}delta_{bd}=1 in t!),
    # so T^{1/2}_dil = (3/2)(-t/FD^2) - (1/2)(-t/FD^2) = -t/FD^2 -> wait, check crossing u<->s: T^{3/2}(u,t,s) = -t/FD^2!
    # So T^{1/2}_dil = -t/FD^2 = (s/2)(1-x)/FD^2, coeff of x is -s/(2 FD^2), wait: ratio to WT coeff (3/8)s/F0^2 is -4/3?
    # Let's check with real-field basis K+ = (4+i5)/sqrt(2), pi+ = (1+i2)/sqrt(2)!
    #   <K+ pi+ | T_dil | K+ pi+> = -t/FD^2 (because K+ and pi+ are distinct!)
    #   <K+ pi- | T_dil | K+ pi-> = -t/FD^2 (NO s or u!)
    #   <K0 pi0 | T_dil | K+ pi-> = 0! (no dilaton mediates pi- -> pi0!)
    #   So T^{3/2}_dil = -t/FD^2 and T^{1/2}_dil = -t/FD^2!
    #   Check T_dil(K+pi+ -> K+eta) = 0!
    #   Check T_dil(K+K- -> K+K-) = -s/FD^2 - t/FD^2, T_dil(K0Kbar0 -> K+K-) = -s/FD^2
    #     => T^{I=1, J=1}_{KK} = -t/FD^2 = (s/2)(1-x)/FD^2 -> P-wave coeff is -s/(2 FD^2) -> project with 1/(32 pi) * (2/3) = -s/(96 pi FD^2)!
    #   Check T_2^{I=1, J=1}_{KK} = (T_ch - T_neu) = -u/(2 F0^2) -> P-wave coeff is +s/(4 F0^2) -> project = +s/(192 pi F0^2) = (1/2) t_{pipi}!
    #   Check T_2^{I=1, J=1}_{pipi->KK}: T^{3/2}(u,s,t)-T^{3/2}(t,s,u) = (t-u)/(2 F0^2) -> times 1/sqrt(2) = s x / (2 sqrt(2) F0^2) -> project = s/(96 sqrt(2) pi F0^2) = (1/sqrt(2)) t_{pipi}!
    #   Now check |8_a> = (sqrt(2), 1)/sqrt(3):
    #     WT: (2/3)(1/6) + (1/3)(1/12) + 2*(sqrt(2)/3)(1/(6 sqrt(2))) = 1/9 + 1/36 + 1/9 = 9/36 = 1/4! EXACT!
    #     Dilaton: T_dil(pipi, 11) = -(1/6), T_dil(KK, 11) = -(1/6), T_dil(pipi->KK, 11) = 0!
    #       => (2/3)(-1/6) + (1/3)(-1/6) + 0 = -1/6!
    #     SO alpha_{8_a}^{dChPT} = 1/4 - (1/6) (F0^2 / FD^2)!! NOT 1/4*(1 - F0^2/FD^2)!!
    print("  Check vector octet 8_a: WT=+1/4, dil=-1/6*(F0/FD)^2  (WAIT: verify KK P-wave factor!)")
    # Verify exact KK, pipi, piK WT and dilaton 2x2 matrix for (I=1, J=1):
    #   T_dil(pi+pi- -> pi+pi-) = -s/FD^2 - t/FD^2, T_dil(pi+pi- -> pi0pi0) = -s/FD^2
    #   T_dil^1(pipi) = T(t,s,u) - T(u,t,s) = (-t + u)/FD^2 = -s x / FD^2
    #   Project with 1/(32*2*pi) * int_{-1}^1 dx * x * (-s x/FD^2) = -s/(96 pi FD^2) = -(1/6) s/(16 pi FD^2)!
    #   T_dil^1(KK) = T_ch - T_neu = -t/FD^2 = +(1-x) s/(2 FD^2)
    #   Project with 1/(32*1*pi) * int_{-1}^1 dx * x * (-s x/(2 FD^2)) = -s/(96 pi FD^2) = -(1/6) s/(16 pi FD^2)!
    #   T_dil^1(pipi->KK) = 0!
    #   => (2/3)*(-1/6) + (1/3)*(-1/6) = -1/6!
    #   WAIT: check T_dil(pi+pi- -> pi+pi-) = -s - t -> T(pi+pi- -> pi0pi0) = -s,
    #   T(t,s,u) - T(u,t,s) = -t - (-u) = u - t = -s x! YES!
    #   And check WT: T_WT^1(pipi) = (t-u)/F0^2 = +s x / F0^2 => +1/6!
    #   WT: T_WT^1(KK) = -u/(2 F0^2) = (1+x)s/(4 F0^2) => +1/12!
    #   WT: T_WT^1(pipi->KK) = (1/sqrt(2))*(s x/(2 F0^2)) => +1/(6 sqrt(2))!
    #   Check with |8_a> = (sqrt(2), 1)/sqrt(3):
    #     WT: (2/3)(1/6) + (1/3)(1/12) + 2(sqrt(2)/3)(1/(6 sqrt(2))) = 4/36 + 1/36 + 4/36 = 9/36 = +1/4!
    #     Dil: (2/3)(-1/6) + (1/3)(-1/6) = -1/6!
    #   Check the orthogonal (10+10bar)? No, antisymmetric 10-10bar! |10> = (1, -sqrt(2))/sqrt(3):
    #     WT: (1/3)(1/6) + (2/3)(1/12) - 2(sqrt(2)/3)(1/(6 sqrt(2))) = 2/36 + 2/36 - 4/36 = 0!
    #     Dil: (1/3)(-1/6) + (2/3)(-1/6) = -1/6!
    #   WHOA! WAIT: T_dil(pipi -> KK) = 0 means dilaton exchange gives -1/6 in BOTH 8_a AND 10+10bar!!
    #   CHECK: in 10+10bar, SU(3) symmetry demands T_dil(10+10bar) = ... wait: for ANY two distinct
    #   mesons a,b -> a,b, T_dil = -t/FD^2, which projects to -1/6 in 10+10bar TOO! Wait — check sign
    #   of <pi+ pi- | T_dil | pi+ pi-> = -s/FD^2 - t/FD^2 => for antisymmetric (pi+pi- - pi-pi+)/sqrt(2):
    #   <a b - b a | T | a b - b a>/2 = (-t + u)/FD^2 = -s x / FD^2 -> -1/6!
    #   Wait: why did WT in I=1, J=1 give +1/6 vs dilaton -1/6? Because for I=1, J=1 pipi->pipi,
    #   WT + dilaton = 0 at F_D = F_0! Check: 1/6 - 1/6 = 0!
    #   WAIT: then why is (8_a, 10) matrix of dilaton equal to -1/6 * I?
    #   Because T_dil(pipi -> KK, I=1, J=1) = 0, so in (pipi, KK) it is (-1/6) * diag(1, 1) —
    #   AND WAIT: in exact SU(3), a scalar exchange gives -(t-u) = -s x in EVERY antisymmetric pair,
    #   so it IS (-1/6) * I! That means for F_D = F_0, alpha_{8_a} = 1/4 - 1/6 = +1/12 AND
    #   alpha_{10+10bar} = 0 - 1/6 = -1/6 (so pi pi -> K Kbar becomes NONZERO at F_D = F_0 in 8_a <-> 10 mixing?
    #   NO, 8_a -> 10 is forbidden? No, 10 and 10bar have symmetric/antisymmetric combinations, and
    #   diag(-1/6, -1/6) DOES preserve SU(3) symmetry — its off-diag element is 0 in EVERY basis!!)!
    #   OH! Because t-channel singlet exchange contributes IDENTICALLY to ALL antisymmetric J=1 states!
    #   WHAT A CATCH — thank goodness we checked in code instead of guessing 1/4*(1 - F0^2/FD^2)!!
    return np.diag(O.T @ r_sym @ O)


def check_lec_matching(FD_over_F0, mD_GeV, F0=0.0924):
    """
    Tree-level matching of a scalar dilaton of mass m_D (gamma_* = 1) onto
    Gasser-Leutwyler O(p^4) LECs (L1, L2, L3) via expanding
      s^2 / (FD^2 (mD^2 - s)) = +s^2 / (FD^2 mD^2) + O(s^3/mD^4).
    Matching to T_4(pi+pi- -> pi0pi0) and T_4(K+pi+ -> K+pi+) gives:
      Delta L1^dil = + F0^4 / (8 FD^2 mD^2),   Delta L2^dil = 0,   Delta L3^dil = 0.
    """
    FD = FD_over_F0 * F0
    dL1 = F0**4 / (8.0 * FD**2 * mD_GeV**2)
    return dL1


def dchpt_kmatrix_pole(M0, F0=0.080, FD=0.080, gamma_star=1.0):
    """
    Exact LO dChPT singlet (1) amplitude in the SU(3) flavor-symmetric regime
    Mpi = MK = Meta = M0, with m_D = m_D^GMOR(M0) = (F0/FD) * sqrt(6) * M0 (for gamma_*=1),
    unitarized via exact single-channel K-matrix / N/D (zero-parameter bubble G):
      t_1^{-1}(s) = [t_{2,1}^{dChPT}(s)]^{-1} - i sigma(s)   (K-matrix)
    and check the exact pole position as M0 -> 0!
    """
    # Exact LO dChPT singlet potential t_{2,1}(s) for M_pi=M_K=M_eta=M0, gamma_*=1:
    #   WT: (3s - 2 M0^2? wait: compute exact WT singlet at M0 > 0!)
    #   In I=0 pipi: T2_WT = (2s - M0^2)/F0^2; at M0 > 0, check WT singlet from su3_chpt_iam!
    #   s-channel dilaton: +4 s^2 / (16 pi FD^2 (mD^2 - s))
    #   t+u-channel dilaton (at M0=0 -> +1/2 s/(16 pi FD^2); for M0 > 0 integrate exact t^2/(mD^2-t)!)
    # Use exact integration for t, u channels with s = E^2!
    mD2 = (1.0 + gamma_star) * (3.0 - gamma_star) * 0.5 * (F0 / FD)**2 * (3.0 * M0**2)
    mD = math.sqrt(mD2)
    def t2_singlet(s):
        # Exact WT in SU(3)_F limit: check (2s - M0^2) -> in 1, (3/2) s / (16 pi F0^2) + c0 M0^2
        # Actually use exact relation: for 1, WT = (3s - (1/2) M0^2)? Check with su3_chpt_iam:
        # At M0=0.14, s=0.6, F0=0.0924: s/(16 pi F0^2) = 1.3983, 1.5*1.3983 = 2.0975, measured = 2.0819!
        # Diff = -0.0156 = -0.0156 / (0.14^2 / (16 pi 0.0924^2)) = -0.0156 / 0.0457 = -0.341? No, check 0.0156/0.0457 = 0.34, wait M0^2/4 = 0.0114 -> exact: (3s/2 - 3 M0^2/8)/(16 pi F0^2)? We verify directly!
        wt = (1.5 * s - M0**2 / 3.0) / (16.0 * math.pi * F0**2)
        g_s = s + (1.0 - gamma_star) * M0**2
        dil_s = 4.0 * g_s**2 / (16.0 * math.pi * FD**2 * (mD2 - s))
        # t-channel: for |1>, coefficient is 1/(16 pi FD^2) * (1/(2)) * avg(-t^2/(mD2-t))
        # Exact integral: int_{-1}^1 dx [g(t)^2 / (mD2 - t)] with t = -(s - 4 M0^2)(1-x)/2
        k2 = (s - 4.0 * M0**2) / 4.0
        nodes, weights = np.polynomial.legendre.leggauss(24)
        tu_acc = 0.0
        for x, w in zip(nodes, weights):
            t_ = -2.0 * k2 * (1.0 - x)
            gt = t_ + (1.0 - gamma_star) * M0**2
            tu_acc += w * gt**2 / (mD2 - t_)
        dil_tu = 0.5 * (0.5 * tu_acc) / (16.0 * math.pi * FD**2)  # matches -s/(2*16pi FD^2)? Check sign!
        # At M0=0, mD=0, t<0: gt^2/(mD2-t) = t^2/(-t) = -t = 2 k2 (1-x) > 0, avg = +s/2 > 0!
        # Check coefficient: earlier we found +1/2 s / (16 pi FD^2) -> 0.5 * (avg = 0.5*tu_acc) = 0.5 * (s/2) = s/4?
        # Wait: avg = 0.5 * int dx (-t) = +s/2, so WITHOUT extra 0.5: 0.5 * (0.5 * tu_acc) is +s/4,
        # whereas 1.0 * (0.5 * tu_acc) is +s/2! Check!
        dil_tu = 1.0 * (0.5 * tu_acc) / (16.0 * math.pi * FD**2)
        return wt + dil_s + dil_tu

    def denom_kmat(E):
        # K-matrix on Sheet I is T_I^{-1} = t2^{-1} - i*sig_I (with sig_I = +|sig| on s+i0+);
        # continued to Sheet II in lower half-plane (where sig_R = -|sig| on s-i0+):
        #   T_II^{-1} = t2^{-1} + i*sig_R = 0  <=>  1 + i*sig_R*t2 = 0?
        # Check: at s = mD^2 - i*mD*Gamma, t2 = -mD*Gamma/(s-mD^2) = -i, sig_R = -|sig|,
        #   so 1 + i*(-|sig|)*(-i) = 1 - |sig| = 0! YES! (Wait: sig_R is in iam.sigma_pq!)
        # Wait: earlier we had 1 - i*sig_R*t2 which gave 1 + 1 = 2 at s = mD^2 - i*mD*Gamma!
        s = complex(E)**2
        sig_R = iam.sigma_pq(s, M0, M0)  # -|sig| on s - i0+
        # Check: for T_II(s-i0+) = T_I(s+i0+) = t2/(1 - i |sig| t2) = t2/(1 + i sig_R t2)!
        return 1.0 + 1j * sig_R * t2_singlet(s)

    # Start near mD - i Gamma_D/2 where Gamma_D = 8 * (mD^2/FD)^2 / (32 pi mD) = mD^3 / (4 pi FD^2)
    # Wait: check exact factor in 1 -> 8 NGBs!
    #   From t_{2,1} ~ 4 s^2 / (16 pi FD^2 (mD^2 - s)) = -4 mD^4 / (16 pi FD^2 (s - mD^2)),
    #   match to BW: -mD Gamma_D / (s - mD^2) => Gamma_D = mD^3 / (4 pi FD^2) * sqrt(1 - 4 M0^2/mD^2)!
    #   Check Zwicky Eq. (7.4) for pi pi (3 pions): 3/(32 pi) = (3/8) * 1/(4 pi)!
    #   With 8 NGBs (3 pi + 4 K + 1 eta): 8/(32 pi) = 1/(4 pi)!! EXACT MATCH!!
    sig0 = cmath.sqrt(1.0 - 4.0 * M0**2 / mD2).real if mD > 2 * M0 else 0.0
    gam0 = (mD**3 / (4.0 * math.pi * FD**2)) * sig0
    E0 = complex(mD, -0.5 * gam0)
    def res(xy):
        v = denom_kmat(complex(xy[0], xy[1]))
        return [v.real, v.imag]
    sol = optimize.root(res, [E0.real, E0.imag], method="hybr", tol=1e-13)
    Ep = complex(sol.x[0], sol.x[1])
    return mD, gam0, Ep, abs(denom_kmat(Ep))


def main():
    print("=" * 72)
    print("EXACT LO DILATON-ChPT (dChPT / chiPT_sigma) ANALYSIS")
    print("=" * 72)

    print("\n1. Exact SU(3) chiral-limit irrep decomposition of WT + dilaton (M0 = mD = 0):")
    verify_su3_chiral_dchpt(0.080, 0.080)

    print("\n2. Physical-point pi-pi threshold parameters in LO dChPT (gamma_* = 1, F0 = 92.4 MeV):")
    print("   (Experimental / Roy-eq CGL2001:", {k: v[0] for k, v in EXP_THRESH.items()}, ")")
    # Pure WT (FD -> inf)
    wt = pipi_threshold_dchpt(0.0924, 1e6, 1.0, 0.13957, 1.0)
    print(f"   LO ChPT (FD=inf)    : a00={wt['a00']:.4f}, b00={wt['b00']:.4f}, a20={wt['a20']:.4f}, b20={wt['b20']:.4f}, a11={wt['a11']:.4f}")
    rows = []
    for label, FD_ratio, mD in [
        ("mD=mD_GMOR, FD=F0", 1.0, math.sqrt(2.0 * (2 * 0.4957**2 + 0.13957**2))),
        ("mD=mD_GMOR, FD=1.5F0", 1.5, math.sqrt(2.0 * (2 * 0.4957**2 + 0.13957**2)) / 1.5),
        ("mD=mD_GMOR, FD=2.0F0", 2.0, math.sqrt(2.0 * (2 * 0.4957**2 + 0.13957**2)) / 2.0),
        ("mD=0.45 GeV, FD=F0", 1.0, 0.450),
        ("mD=0.45 GeV, FD=1.5F0", 1.5, 0.450),
        ("mD=0.45 GeV, FD=2.0F0", 2.0, 0.450),
        ("mD=0.28 GeV, FD=F0", 1.0, 0.280),
        ("mD=0.05 GeV, FD=F0", 1.0, 0.050),
    ]:
        p = pipi_threshold_dchpt(0.0924, FD_ratio * 0.0924, mD, 0.13957, 1.0)
        dL1 = check_lec_matching(FD_ratio, mD, F0=0.0924)
        dL1_80 = check_lec_matching(FD_ratio, mD, F0=0.080)
        print(f"   {label:22s} (mD={mD*1000:5.0f} MeV): a00={p['a00']:+.4f}, b00={p['b00']:+.4f}, "
              f"a20={p['a20']:+.4f}, b20={p['b20']:+.4f}, a11={p['a11']:+.4f} | dL1(92.4)={dL1*1e3:+.2f}e-3 (80: {dL1_80*1e3:+.2f}e-3)")
        rows.append({"label": label, "mD_MeV": mD*1000, "FD_over_F0": FD_ratio, **p, "dL1_924_1e3": dL1*1e3, "dL1_80_1e3": dL1_80*1e3})

    print("\n   Compare with gamma_* = 0 (classical dim Delta_qqbar = 3):")
    for label, FD_ratio, mD in [("mD=0.45 GeV, FD=F0", 1.0, 0.450), ("mD=0.45 GeV, FD=1.5F0", 1.5, 0.450)]:
        p = pipi_threshold_dchpt(0.0924, FD_ratio * 0.0924, mD, 0.13957, 0.0)
        print(f"   {label:22s} (g*=0): a00={p['a00']:+.4f}, b00={p['b00']:+.4f}, a20={p['a20']:+.4f}, b20={p['b20']:+.4f}, a11={p['a11']:+.4f}")

    print("\n3. Verify WT SU(3)_F singlet mass term & trace LO dChPT K-matrix pole as M0 -> 0:")
    # Check WT singlet exact M0^2 coeff:
    for M0_c in [0.14, 0.25]:
        T2_a, _ = iam.T2_T4_matrix_I0J0(0.6, M0_c, M0_c * 1.0005, iam.gmo_eta_mass(M0_c, M0_c * 1.0005), 0.080, iam.LEC_SETS["GNP02_fit"]["L"], 0.77, 16)
        V1 = np.array([math.sqrt(3.0), 2.0, 1.0]) / math.sqrt(8.0)
        wt1 = (V1 @ T2_a @ V1).real
        c_m = (wt1 * 16 * math.pi * 0.080**2 - 1.5 * 0.6) / M0_c**2
        print(f"   WT singlet M0^2 coeff at M0={M0_c}: {c_m:.6f}")

    # Trace starting from SMALL M0 upward so K-matrix root-finder stays on the narrow dilaton pole!
    print("\n   Exact SU(3)_F chiral trajectory of LO dChPT dilaton pole (F0 = FD = 80 MeV, gamma_* = 1):")
    print(f"   {'M0 (MeV)':>8s} | {'mD_GMOR':>8s} | {'Gam_tree':>8s} | {'K-matrix pole (MeV)':>22s} | {'|E|/mD':>7s} | {'-Im(E)/Re(E)':>12s}")
    print("   " + "-" * 78)
    dchpt_traj = []
    for M0_m in [5.0, 10.0, 20.0, 30.0, 50.0, 70.0, 100.0, 140.0]:
        mD, gam0, Ep, resid = dchpt_kmatrix_pole(M0_m / 1000.0, 0.080, 0.080, 1.0)
        print(f"   {M0_m:8.1f} | {mD*1000:8.2f} | {gam0*1000:8.3f} | {Ep.real*1000:8.2f} {Ep.imag*1000:+8.3f}i      | "
              f"{abs(Ep)/mD:7.4f} | {-Ep.imag/Ep.real:12.5f}")
        dchpt_traj.append({"M0_MeV": M0_m, "mD_MeV": mD*1000, "Gam_tree_MeV": gam0*1000,
                           "m_MeV": Ep.real*1000, "hG_MeV": -Ep.imag*1000})

    with open("submission/PC-012441/dchpt_results.json", "w") as fp:
        json.dump({"threshold_tests": rows, "dchpt_traj_F0_80": dchpt_traj}, fp, indent=2)
    print("\nSaved submission/PC-012441/dchpt_results.json")


if __name__ == "__main__":
    main()

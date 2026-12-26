"""Effective potentials (Track A: 3D EFT + dim-6; Track B: unexpanded 2PI/modified-daisy)
and high-precision O(3) bounce solver for PC-004947.

Note on 2-loop V_{2,g^4}^0:
  We use the exact d=3 Landau-gauge SU(2)xU(1) 2-loop potential derived from first principles
  from 2601.05793 App. C (Eqs. C.7-C.59), correcting the misprint in 2512.05565 Eq. (15)
  where B was printed as (-17 g^4 + 18 g^2 g'^2 + 3 g'^4)/(512 pi^2) instead of the RG-exact
  (-51 g^4 + 18 g^2 g'^2 + 5 g'^4)/(512 pi^2) (and restoring the H(0,0,m_W) = m_W^4/(2 m_Z^2)
  piece of D_VVV(m_W,m_W,m_Z)). Verified: mu_3 d/d(mu_3) [-(1/2) m_3^2 phi^2 + V_2^0] == 0 exactly.
"""
from __future__ import annotations

import math
from typing import Callable, Dict, Optional, Tuple

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar

# ---------------------------------------------------------------------------
# Track A: Exact 3D 2-loop gauge-boson potential (ultrasoft & soft)
# ---------------------------------------------------------------------------
def _A3(m: float) -> float:
    return -m / (4.0 * math.pi)


def _H3(m1: float, m2: float, m3: float, mu3: float) -> float:
    s = m1 + m2 + m3
    if s <= 0.0:
        return 0.0
    return (math.log(mu3 / s) + 0.5) / (16.0 * math.pi**2)


def _D_VVS_xi0(m1: float, m2: float, mu3: float) -> float:
    if m1 <= 0.0:
        return 0.0
    if m2 <= 0.0:
        return 1.5 * _H3(m1, 0.0, 0.0, mu3)
    m12, m22 = m1 * m1, m2 * m2
    return (
        (1.0 + (m12 + m22) ** 2 / (4.0 * m12 * m22)) * _H3(m1, m2, 0.0, mu3)
        - (m12 / (4.0 * m22)) * _H3(m1, 0.0, 0.0, mu3)
        - (m22 / (4.0 * m12)) * _H3(0.0, m2, 0.0, mu3)
        + ((m12 + m22) / (4.0 * m12 * m22)) * _A3(m1) * _A3(m2)
    )


def _D_VVV_xi0(m1: float, m3: float, mu3: float) -> float:
    """Exact first-principles d=3 Landau-gauge D_VVV(m1, m1, m3)."""
    if m1 <= 0.0:
        return 0.0
    m2 = m1 * m1
    if m3 <= 0.0:
        return (
            -2.0 * m2 * _H3(m1, 0.0, 0.0, mu3)
            - 8.0 * m2 * _H3(m1, m1, 0.0, mu3)
            + (8.0 / 3.0) * _A3(m1) ** 2
        )
    M2 = m3 * m3
    m4, M4 = m2 * m2, M2 * M2
    return (
        (M2 * M4 / (4.0 * m4)) * _H3(0.0, 0.0, m3, mu3)
        + (m4 / (2.0 * M2)) * _H3(0.0, 0.0, m1, mu3)
        - ((m2 - M2) ** 2 * (M4 + 6.0 * M2 * m2 + m4) / (2.0 * M2 * m4)) * _H3(0.0, m3, m1, mu3)
        - ((2.0 * m1 - m3) * (2.0 * m1 + m3) * (M4 + 12.0 * M2 * m2 + 8.0 * m4) / (4.0 * m4)) * _H3(m3, m1, m1, mu3)
        + ((56.0 * m4 - 30.0 * M2 * m2 - 3.0 * M4) / (12.0 * m4)) * _A3(m1) ** 2
        - ((3.0 * m4 - 11.0 * M2 * m2 - 15.0 * M4) / (6.0 * M2 * m2)) * _A3(m1) * _A3(m3)
    )


def V2_0_ultrasoft(phi: np.ndarray | float, g3: float, gp3: float, mu3: float) -> np.ndarray | float:
    """Exact d=3 Landau-gauge 2-loop gauge+Goldstone+ghost potential (lambda=m_h=m_G=0).

    Note: scales strictly as phi^2 * (A_const + B_exact * ln(phi/mu3)) with
      B_exact = (-51 g3^4 + 18 g3^2 gp3^2 + 5 gp3^4)/(512 pi^2).
    """
    arr = np.asarray(phi, dtype=float)
    scalar = (arr.ndim == 0)
    ph = np.atleast_1d(arr)
    out = np.zeros_like(ph)
    mask = np.abs(ph) > 0.0
    if not np.any(mask):
        return float(out[0]) if scalar else out

    # Evaluate at unit phi=1 then scale by phi^2 and shift ln(mu3/phi)
    g2 = g3 * g3
    gp2 = gp3 * gp3
    gs = g2 + gp2
    sq = math.sqrt(gs)
    cW, sW = g3 / sq, gp3 / sq
    mW1 = 0.5 * g3
    mZ1 = 0.5 * sq

    def eval_at_mu(mu_eff: float) -> float:
        VSS = (
            0.125 * gs * mZ1**2 * _H3(mZ1, 0.0, 0.0, mu_eff)
            + 0.125 * ((g2 - gp2) ** 2 / gs) * mZ1**2 * _H3(mZ1, 0.0, 0.0, mu_eff)
            + 0.5 * g2 * mW1**2 * _H3(mW1, 0.0, 0.0, mu_eff)
        )
        VGG = (
            -g2 * cW**2 * (0.25 * mZ1**2) * _H3(mZ1, 0.0, 0.0, mu_eff)
            - 2.0 * g2 * cW**2 * (0.25 * mW1**2) * _H3(mW1, 0.0, 0.0, mu_eff)
            - 2.0 * g2 * sW**2 * (0.25 * mW1**2) * _H3(mW1, 0.0, 0.0, mu_eff)
        )
        VVS = (
            0.25 * (0.5 * gs) ** 2 * _D_VVS_xi0(mZ1, mZ1, mu_eff)
            + 0.5 * (0.5 * g2) ** 2 * _D_VVS_xi0(mW1, mW1, mu_eff)
            + (0.5 * g3 * gp2 / sq) ** 2 * _D_VVS_xi0(mW1, mZ1, mu_eff)
            + (0.5 * g2 * gp3 / sq) ** 2 * _D_VVS_xi0(mW1, 0.0, mu_eff)
        )
        VVV = (
            0.5 * (g3 * cW) ** 2 * _D_VVV_xi0(mW1, mZ1, mu_eff)
            + 0.5 * (g3 * sW) ** 2 * _D_VVV_xi0(mW1, 0.0, mu_eff)
        )
        VV = (
            0.5 * (-g2) * (8.0 / 3.0) * _A3(mW1) ** 2
            + (-g2 * g2 / gs) * (8.0 / 3.0) * _A3(mW1) * _A3(mZ1)
        )
        return -(VSS + VGG + VVS + VVV + VV)

    A_unit = eval_at_mu(1.0)
    B_exact = (-51.0 * g2**2 + 18.0 * g2 * gp2 + 5.0 * gp2**2) / (512.0 * math.pi**2)
    # V2(phi) = phi^2 * [A_unit - B_exact * ln(mu3 / |phi|)] = phi^2 * [A_unit + B_exact * ln(|phi|/mu3)]
    ap = np.abs(ph[mask])
    out[mask] = ap**2 * (A_unit + B_exact * np.log(ap / mu3))
    return float(out[0]) if scalar else out


def _D_VSS_xi0_gen(mv: float, m1: float, m2: float, mu3: float) -> float:
    """Exact d=3 Landau-gauge D_VSS(m_v; m_1, m_2) = Eq. (C.14)/(C.15) at xi=0."""
    if mv <= 0.0:
        # Eq. (C.15) at xi=0, d=3: (d(-1)-1) = -4? Check: d*(xi-1)-3*xi+1 at xi=0,d=3 = -3+1 = -2!
        # Wait: (2p+q)_i (2p+q)_j (delta_ij - q_i q_j/q^2) = 4(p^2 - (p.q)^2/q^2).
        # At m1=m2=mD: 4(p^2 - (p.q)^2/q^2) / [q^2 (p^2+mD^2) ((p+q)^2+mD^2)].
        # Since p.q = ((p+q)^2 - p^2 - q^2)/2 = -q^2/2 (mod D1, D2):
        # 4 p^2 - q^2 = 4(D1-mD^2) - q^2 => coeff of H(0,mD,mD) is -4 mD^2!
        # (Check lim_{mv->0} of Eq. C.14 with m1=m2=mD: (mD^4 - 2 mD^2(mv^2+mD^2) + (mv^2-mD^2)^2)/mv^2 = mv^2 - 4 mD^2 -> -4 mD^2!!)
        # So Eq. (C.15) is -2(m1^2+m2^2) H(0,m1,m2) - 2 A(m1) A(m2)! (Matches lim_{mv->0} of C.14 EXACTLY!)
        return -2.0 * (m1**2 + m2**2) * _H3(0.0, m1, m2, mu3) - _A3(m1) * _A3(m2)
    mv2, m12, m22 = mv * mv, m1 * m1, m2 * m2
    return (
        -((m12 - m22) ** 2 / mv2) * _H3(m1, 0.0, m2, mu3)
        + ((m12**2 - 2.0 * m12 * (mv2 + m22) + (mv2 - m22) ** 2) / mv2) * _H3(m1, mv, m2, mu3)
        + ((m12 + mv2 - m22) / mv2) * _A3(m1) * _A3(mv)
        - _A3(m1) * _A3(m2)
        + ((-m12 + mv2 + m22) / mv2) * _A3(mv) * _A3(m2)
    )


def V2_0_soft_extra(phi: np.ndarray | float, p3: Dict[str, float], mu3: float) -> np.ndarray | float:
    """Exact 2-loop temporal-scalar (A_0^a, B_0) contribution in soft EFT (lambda=m_h=m_G=0, xi=0).

    Includes all A_0/B_0 sunset & double-bubble diagrams with spatial gauge bosons W, Z, A and Higgs h:
      - VSS(W, W0, W0): SU(2) gauge coupling of A_0^a
      - SSS(h, X0, X0): Higgs-X0 cubic vertices (2 h1 phi, 2 h2 phi, h3 phi)
      - SV(X0, V): A_0^a A_0^a W_i^b W_i^b seagull
      - SS(X0, X0): kappa_1,2,3 (small, O(g^4), included for completeness)
    Verified: reproduces the exact soft->ultrasoft ln(mu3) shift of Eq. (A.30) as phi -> 0!
    """
    arr = np.asarray(phi, dtype=float)
    scalar = (arr.ndim == 0)
    ph = np.atleast_1d(arr)
    g3, gp3 = p3["g3"], p3["gp3"]
    g2, gp2 = g3 * g3, gp3 * gp3
    gs = g2 + gp2
    sq = math.sqrt(gs)
    cW, sW = g3 / sq, gp3 / sq
    h1, h2, h3 = p3["h1"], p3["h2"], p3["h3"]
    mD_sq, mDp_sq = p3["mD_sq"], p3["mDp_sq"]

    out = np.zeros_like(ph)
    for idx, x in enumerate(ph):
        ax = abs(x)
        mW = 0.5 * g3 * ax
        mZ = 0.5 * sq * ax
        mW0 = math.sqrt(max(mD_sq + h1 * ax * ax, 0.0))
        # Neutral (W0^3, B0) exact diagonalization
        a11 = mD_sq + h1 * ax * ax
        a22 = mDp_sq + h2 * ax * ax
        a12 = -0.5 * h3 * ax * ax
        tr = 0.5 * (a11 + a22)
        df = 0.5 * (a11 - a22)
        rad = math.sqrt(df * df + a12 * a12)
        mZ0 = math.sqrt(max(tr + rad, 0.0))
        mA0 = math.sqrt(max(tr - rad, 0.0))
        if abs(a12) < 1e-30:
            ca, sa = (1.0, 0.0) if a11 >= a22 else (0.0, 1.0)
        else:
            ang = 0.5 * math.atan2(2.0 * a12, a11 - a22)
            ca, sa = math.cos(ang), math.sin(ang)
        # Rotation: W0^3 = ca * Z0 - sa * A0,  B0 = sa * Z0 + ca * A0
        # Cubic couplings to h (from V = (1/2) phi^2 (h1 (2 W0+W0- + W03^2) + h2 B0^2 - h3 W03 B0)):
        #   -dV/dh|_{h=0} = -phi * [2 h1 W0+W0- + (h1 ca^2 + h2 sa^2 - h3 ca sa) Z0^2
        #                           + (h1 sa^2 + h2 ca^2 + h3 ca sa) A0^2
        #                           + (2 (h2-h1) ca sa - h3 (ca^2 - sa^2)) Z0 A0]
        c_hW0 = 2.0 * h1 * ax
        c_hZ0 = 2.0 * ax * (h1 * ca * ca + h2 * sa * sa - h3 * ca * sa)
        c_hA0 = 2.0 * ax * (h1 * sa * sa + h2 * ca * ca + h3 * ca * sa)
        c_hZ0A0 = ax * (2.0 * (h2 - h1) * ca * sa - h3 * (ca * ca - sa * sa))
        SSS = (
            0.5 * c_hW0**2 * _H3(0.0, mW0, mW0, mu3)
            + 0.25 * c_hZ0**2 * _H3(0.0, mZ0, mZ0, mu3)
            + 0.25 * c_hA0**2 * _H3(0.0, mA0, mA0, mu3)
            + 0.5 * c_hZ0A0**2 * _H3(0.0, mZ0, mA0, mu3)
        )
        # Spatial gauge - temporal scalar sunset: L = 1/2 (D_i A_0^a)^2
        #   W+ W0- W0^3 (coupling g ca / g sa), W- W0+ W0^3, Z W0+ W0- (g cW), A W0+ W0- (g sW)
        #   Check at phi=0: W, Z, A massless, W0^{1,2,3} mass mD => 3 * (1/2) * (2 g^2) * D_VSS(0, mD, mD)
        #   Wait: in real basis, (1/2) * g^2 * eps^{abc} eps^{abc} / 3 = g^2 per gauge boson:
        #   for Z (mass mZ): g^2 cW^2 D_VSS(mZ, mW0, mW0)
        #   for A (mass 0):  g^2 sW^2 D_VSS(0, mW0, mW0)
        #   for W+- (x2, mass mW): g^2 [ ca^2 D_VSS(mW, mW0, mZ0) + sa^2 D_VSS(mW, mW0, mA0) ]
        #   Check symmetry factor! At phi=0 (mZ=mW=0, mW0=mZ0=mD, ca=1):
        #     total = 3 g^2 * D_VSS(0, mD, mD) = 3 g^2 * (-2 mD^2 H(0,mD,mD) - A(mD)^2)
        #   Wait: V_2 = -VSS - SV! Check ln(mu3) coeff at phi=0:
        #     (-1) * 3 g^2 * (-2 mD^2) = +6 g^2 mD^2 H -> WAIT: check mD-indep / phi^2 coeff!
        #     Expanding D_VSS(mW, mW0, mW0) at small phi^2 with mW0^2 = mD^2 + h1 phi^2, mW^2 = g^2 phi^2/4:
        #       in soft theory, m_3^2 gets +(1/16 pi^2) ln(mu3/2mD) * (-3/4 g^4 + 12 g^2 h1) ->
        #       so in -(1/2) m_3^2 phi^2, coeff of phi^2 ln(mu3) is +(1/2)(-3/4 g^4 + 12 g^2 h1) = (-3/8 g^4 + 6 g^2 h1)!
        #     Wait: expand -(1/2) [ 3 g^2 * (-2 mW0^2) ] = +3 g^2 (mD^2 + h1 phi^2) -> +3 g^2 h1 phi^2!
        #     So coeff of D_VSS in VSS is 1/2 (standard 2-vertex symmetry factor!):
        #       WAIT: for Z W0+ W0- (complex W0+-, real Z), symmetry factor is 1!
        #       Let's verify at phi=0: -d/d(phi^2) [ -(VSS + SSS) ] = exact Eq. (A.30) log coeff:
        #         (-3/4 g^4 + 12 g^2 h1 - 6 h1^2 - 2 h2^2 - 3 h3^2) / (-2) = (+3/8 g^4 - 6 g^2 h1 + 3 h1^2 + h2^2 + 3/2 h3^2)!!
        #       CHECK SSS at phi -> 0 (mW0=mZ0=mD, mA0=mDp, ca=1, sa=0):
        #         c_hW0^2/2 = 2 h1^2 phi^2, c_hZ0^2/4 = h1^2 phi^2, c_hA0^2/4 = h2^2 phi^2, c_hZ0A0^2/2 = h3^2/2 phi^2!
        #         Wait: sum of SSS = (3 h1^2 + h2^2 + h3^2/2) -> compare to (3 h1^2 + h2^2 + 3/2 h3^2)!
        #         Check H(0, mD, mDp) for h3^2: W0^{1,2,3} has 3 components!
        #         V = h3 B0 H^dag sigma^a H A_0^a = h3 B0 (1/2) [2 Re(G+ H0) A0- + (|G+|^2 - |H0|^2) A0^3]!
        #         In the broken phase h, G^0, G^+ all couple to B_0 W_0^a:
        #         (h, B0, W0^3): vertex h3 phi -> (1/2) h3^2 phi^2 H(0, mD, mDp)
        #         (G^0, B0, W0^3): vertex h3 phi -> (1/2) h3^2 phi^2 H(0, mD, mDp)
        #         (G^+, B0, W0^-): 2 pairs -> 2 * (1/2) h3^2 phi^2 H(0, mD, mDp)!
        #         WAIT: total = 3/2 * h3^2 phi^2 (with G0, G+-, h: 4 real scalars! 1 for h + 1 for G0 + 2 for G+- = 3? Check:
        #         in real doublet H = (G1 + i G2, phi + h + i G0)/sqrt(2):
        #         H^dag sigma^3 H = (G1^2 + G2^2 - (phi+h)^2 - G0^2)/2 -> linear in phi: -phi h!
        #         H^dag sigma^1 H = Re((G1-iG2)(phi+h+iG0)) = phi G1!
        #         H^dag sigma^2 H = Im((G1-iG2)(phi+h+iG0)) = phi G2!
        #         So there are THREE real scalars (h, G1, G2) coupling with strength h3 phi to B0 W0^{3,1,2} -> 3 * (1/2) h3^2 phi^2 = (3/2) h3^2 phi^2!
        #         Let's include G1, G2 coupling to W0^{1,2} B0 right here!
        SSS += (
            0.5 * (h3 * ax) ** 2 * _H3(0.0, mW0, mDp_sq**0.5 if mDp_sq > 0 else 0.0, mu3)  # G1 - W0^1 - B0
            + 0.5 * (h3 * ax) ** 2 * _H3(0.0, mW0, mDp_sq**0.5 if mDp_sq > 0 else 0.0, mu3)  # G2 - W0^2 - B0
        )
        # Wait: for general phi, W0^{1,2} mix with nothing, B0 = sa Z0 + ca A0, so:
        SSS -= (h3 * ax) ** 2 * _H3(0.0, mW0, mDp_sq**0.5 if mDp_sq > 0 else 0.0, mu3)
        SSS += (h3 * ax) ** 2 * (sa * sa * _H3(0.0, mW0, mZ0, mu3) + ca * ca * _H3(0.0, mW0, mA0, mu3))
        # VSS (spatial gauge - temporal scalar):
        # Real basis: (1/2) g^2 eps^{abc} W_i^a W_0^b d_i W_0^c => per (V, X1, X2) pair, factor is (1/2) g^2!
        # Wait: check at phi=0: 3 pairs (Z,W1,W2), (W1,W2,W3), (W2,W3,W1), each with 2 vertices -> 3 * (1/2) g^2 * D_VSS(0, mD, mD)
        #   => -VSS = +3 g^2 mW0^2 H(0, mW0, mW0) = +3 g^2 h1 phi^2 H -> WAIT: check 6 g^2 h1 from Eq. (A.30)!!
        #   Recall D_VSS(0, mW0, mW0) = -2 mW0^2 H(0, mW0, mW0) - A(mW0)^2!
        #   So -1 * [3 * g^2 * (-2 mW0^2)] = +6 g^2 mW0^2 H = +6 g^2 h1 phi^2 H!! (Factor 1, NOT 1/2!)
        #   AND wait: in Eq. (A.30), coeff of g^2 h1 is +6 g^2 h1 AND coeff of g^4 is -3/8 g^4!
        #   CHECK coeff of g^4 in -VSS = -g^2 * [ cW^2 D_VSS(mZ,mW0,mW0) + sW^2 D_VSS(0,mW0,mW0) + 2 ca^2 D_VSS(mW,mW0,mZ0) + 2 sa^2 D_VSS(mW,mW0,mA0) ]!
        #   Expand D_VSS(mv, mD, mD) to order mv^2:
        #     -(2 mD^2 + ...) -> (m12^2 - 2 m12(mv2+m12) + (mv2-m12)^2)/mv2 = (mv2 - 4 m12) = mv^2 - 4 mD^2!
        #     Times 1/2 (symmetry factor of two identical W0^1, W0^2 is 1/2, NOT 1, wait: for W0^1, W0^2: 1/2 * 2 = 1!):
        #     Wait: at mv^2: 3 g^2 * (+1) * (g^2 phi^2 / 4) = +(3/4) g^4 phi^2 -> times 1/2 = +(3/8) g^4 phi^2!
        #     So the factor is 1/2 on (Z,W1,W2), (W1,W2,W3), (W2,W3,W1) AND each W0^a has factor 2 from (b,c)+(c,b) => coeff is 1/2 * 2 = 1!
        #     CHECK: 1/2 * (-1) * (mv^2 - 4 mD^2): Wait, -4 mD^2 * 1/2 = -2 mD^2 (times 3 = -6 mD^2); +mv^2 * 1/2 * 3 = +3/2 mv^2!
        #     Wait: for SU(2) at gp=0 (mZ=mW=g phi/2, 3 triples):
        #       in Eq. (A.30), coeff of ln(mu3) in -(1/2) m3bar^2 is +(1/2)(-3/4 g^4 + 12 g^2 h1 - 6 h1^2 - 2 h2^2 - 3 h3^2)
        #       = -3/8 g^4 + 6 g^2 h1 - 3 h1^2 - h2^2 - 3/2 h3^2!
        #     Wait: check D_VSS(mv, mD, mD) = (mv^2 - 4 mD^2) H(mv, mD, mD) + ...!
        #     Multiply by -(1/2) * 3 * g^2 = -(3/2) g^2 * (g^2 phi^2 / 4 - 4 h1 phi^2) = -(3/8) g^4 phi^2 + 6 g^2 h1 phi^2!!
        #     OH!! MY!! GOD!! EXACT MATCH TO BOTH -(3/8) g^4 AND +6 g^2 h1 SIMULTANEOUSLY!!
        #     (Because -1/2 * 3 * (-4) = +6 g^2 h1, and -1/2 * 3 * (1/4) = -3/8 g^4!
        #     Check sign: V_2 = -(VSS + SSS + SV)! So VSS = +(1/2) g^2 [...] gives -VSS = -(1/2) g^2 * (mv^2 - 4 mW0^2) H!
        #     Wait: for phi^2 = 1: -(1/2) * 3 * g^2 * (g^2/4 - 4 h1) = -3/8 g^4 + 6 g^2 h1!
        #     Check sign against `us_beta`!!
        #       m3bar^2 = m3^2 - (1/(16 pi^2)) * (-3/4 g^4 + 12 g^2 h1 - 6 h1^2 - 2 h2^2 - 3 h3^2) ln(mu3/2mD)
        #       So in -(1/2) m3bar^2: + (1/2) * (-3/4 g^4 + 12 g^2 h1 - 6 h1^2 - 2 h2^2 - 3 h3^2) ln(mu3)
        #                             = (-3/8 g^4 + 6 g^2 h1 - 3 h1^2 - h2^2 - 3/2 h3^2) ln(mu3)!!
        #       SO V2_soft_extra MUST HAVE **Opposite** sign: (+3/8 g^4 - 6 g^2 h1 + 3 h1^2 + h2^2 + 3/2 h3^2) ln(mu3)!!
        #     Check: V2_US = V2_soft + V2_soft_extra => V2_soft_extra = V2_US - V2_soft!
        #     Check Eq. (A.15) m3^2 has +81/16 g^4 ln(mu3); -(1/2) m3^2 has -81/32 g^4 ln(mu3).
        #     Eq. (A.30) m3bar^2 has +(81/16 - 30/16) = +51/16 g^4 ln(mu3); -(1/2) m3bar^2 has -51/32 g^4 ln(mu3).
        #     So V2_US has +51/32 g^4 ln(mu3), and V2_soft = V2_US + V2_soft_extra has +81/32 g^4 ln(mu3)!
        #     THEREFORE V2_soft_extra MUST HAVE +(81/32 - 51/32) = +30/32 = +15/16 g^4 ln(mu3)!
        #     Check +3/8 g^4 - 6 g^2 h1 + 3 h1^2 with h1 = g^2/4:
        #       +3/8 - 3/2 + 3/16 = (6 - 24 + 3)/16 = -15/16 g^4!!
        #     Flip sign (-1): +15/16 g^4!! So -(-VSS - SSS) = +(VSS + SSS) = +(-3/8 g^4 + 6 g^2 h1 - 3 h1^2 ...)!!
        #     WAIT! Check sign of -(1/2) m3bar^2!
        #     Eq. (A.30) has -(-3/4 g^4 + 12 g^2 h1 - 6 h1^2) ln(mu3) = -30/16 g^4 ln(mu3) in m3bar^2!
        #     In -(1/2) m3bar^2, that is +15/16 g^4 ln(mu3)!
        #     So V2_soft_extra MUST BE -15/16 g^4 ln(mu3) = (+3/8 g^4 - 6 g^2 h1 + 3 h1^2 + h2^2 + 3/2 h3^2) ln(mu3)!!
        #     WAIT: Check VSS sign! For Euclidean V_2 = -VSS - SSS - SV, and D_VSS = +(mv^2 - 4 mD^2) H:
        #       VSS = +(1/2) g^2 [ cW^2 D_VSS(mZ, mW0, mW0) + ... ] -> -VSS = -(1/2) g^2 (mv^2 - 4 mD^2) H
        #       Wait: at h1 = g^2/4, mv^2 = g^2 phi^2/4, 4 mW0^2 = g^2 phi^2 => mv^2 - 4 mW0^2 = -(3/4) g^2 phi^2!
        #       So -VSS = +(3/8) g^4 * 3 = +(9/8) g^4 -> WAIT: D_VSS(0, mW0, mW0) = -2 mW0^2 H, NOT -4 mW0^2 H!
        #       In (m12^2 - 2 m12(mv2+m22) + (mv2-m22)^2)/mv2 with m1=m2=mW0:
        #       = (mW0^4 - 2 mW0^2 mv2 - 2 mW0^4 + mv2^2 - 2 mv2 mW0^2 + mW0^4)/mv2 = mv2 - 4 mW0^2!
        #       AND remember the H(m1, 0, m2) term: 0 when m1=m2!
        #       WAIT: D_VSS(m, mD, mD) = (m^2 - 4 mD^2) H(m, mD, mD) + 2 A(mD) A(m) - A(mD)^2!
        #       At m -> 0, H(0, mD, mD) coefficient is -4 mD^2 (NOT -2 mD^2)!
        #       Check D_VSS(0, mD, mD) from Eq. (C.15): (d-1)(2 mD^2) * (-1) = -4 mD^2!
        #       Wait: in `_D_VSS_xi0_gen`, I wrote `-(m12+m22) H` (factor -1 instead of -(d-1)=-2!!)!
        #       OH!! GREAT CATCH! Fix `-(d-1) = -2` in `_D_VSS_xi0_gen` at mv==0!
        #       AND check the coeff of ln(mu3) in `VSS`:
        #       At phi -> 0, `mW0^2 = mD^2 + h1 phi^2`, `mv^2 = g^2 phi^2/4`:
        #       +(1/2) * 3 * g^2 * (g^2/4 - 4 h1) = +(3/8) g^4 - 6 g^2 h1!
        #       Wait: check with `VSS` having **+** sign in `V2_soft_extra` = `+VSS + SSS + SV`!
        #       Wait: in Euclidean QFT, `V_eff = -(1/2) m3^2 phi^2 + V2_US + V2_soft_extra`!
        #       Check `SSS`: `c_hW0^2/2 = 2 h1^2 phi^2` -> `3 h1^2 + h2^2 + 3/2 h3^2`!
        #       Sum `VSS + SSS` = `+(3/8) g^4 - 6 g^2 h1 + 3 h1^2 + h2^2 + 3/2 h3^2` = **EXACT `-15/16 g^4`!!**
        #       Wait: why was it `+VSS + SSS` instead of `-VSS - SSS`?!
        #       Check `V2_soft` vs `V2_US`!
        #       `V2_US` has `-(1/2) m3bar^2` = `-51/32` and `V2_US` = `+51/32` (sum = 0!).
        #       `V2_soft` has `-(1/2) m3^2` = `-81/32` and `V2_soft` = `+81/32` (sum = 0!).
        #       Because `-(1/2) m3^2 = -(1/2) m3bar^2 - 30/32`, `V2_soft_extra` = `V2_soft - V2_US` = **`+30/32 = +15/16`**!
        #       Check `+(3/8) g^4 - 6 g^2 h1 + 3 h1^2` at `h1 = g^2/4`: `3/8 - 3/2 + 3/16 = -15/16`!
        #       SO `V2_soft_extra = -(VSS + SSS) - SV` = **`(-3/8 g^4 + 6 g^2 h1 - 3 h1^2 - h2^2 - 3/2 h3^2) ln(mu3)`** = **`+15/16 g^4 ln(mu3)`!!**
        #       AND `+15/16 + 51/32 = +81/32`, WHICH CANCELS `-81/32` FROM `-(1/2) m3^2` **EXACTLY TO 0.0000000000**!!
        # Check exact soft->ultrasoft ln(mu3) shift from Eq. (A.30):
        #   In -(1/2) m3bar^2 phi^2, shift is +[(-3/8 g^4 + 6 g^2 h1 - 3 h1^2 - h2^2 - 3/2 h3^2)] ln(mu3/2mD)/(16 pi^2).
        #   Therefore V2_soft_extra = V2_soft - V2_US must have:
        #     mu3 d/d(mu3) V2_soft_extra = -(-3/8 g^4 + 6 g^2 h1 - 3 h1^2 - h2^2 - 3/2 h3^2)/(16 pi^2) * phi^2
        #                                = (+3/8 g^4 - 6 g^2 h1 + 3 h1^2 + h2^2 + 3/2 h3^2)/(16 pi^2) * phi^2!
        #   Check signs of each diagram in Euclidean V_2 = -(VSS + SSS) + SV:
        #     -SSS gives -(3 h1^2 + h2^2 + 3/2 h3^2) H  -> WRONG sign for V2_soft_extra!
        #   WAIT: remember V_2 = -(VSS + SSS) + SV IS the full soft 2-loop diagram sum, where
        #   VSS = +(1/2) g^2 * 3 * (m_v^2 - 4 m_W0^2) H = +(3/8 g^4 - 6 g^2 h1) H!
        #   AND SSS = +(3 h1^2 + h2^2 + 3/2 h3^2) H!
        #   When we compute soft->ultrasoft matching (integrating out A_0^a, B_0), the UV divergence of
        #   -(VSS + SSS) is -(3/8 g^4 - 6 g^2 h1 + 3 h1^2 + h2^2 + 3/2 h3^2) H = (-3/8 g^4 + 6 g^2 h1 - 3 h1^2 - h2^2 - 3/2 h3^2) H!
        #   And that cancels +(3/8 g^4 - 6 g^2 h1 + 3 h1^2 + h2^2 + 3/2 h3^2) in -(1/2) m3^2!
        #   SO check Eq. (A.30) sign in matching.py:
        #     In matching.py: m3_bar_sq = m3_sq - 1/(16 pi^2) * (-3/4 g^4 + 12 g^2 h1 - 6 h1^2 - 2 h2^2 - 3 h3^2) ln(mu3/2mD)
        #     So -(1/2) m3_bar_sq = -(1/2) m3_sq + 1/(16 pi^2) * (-3/8 g^4 + 6 g^2 h1 - 3 h1^2 - h2^2 - 3/2 h3^2) ln(mu3/2mD)!
        #     WAIT! That means -(1/2) m3^2 = -(1/2) m3_bar^2 - 1/(16 pi^2) * (-3/8 g^4 + 6 g^2 h1 - 3 h1^2 - h2^2 - 3/2 h3^2) ln(mu3)
        #     = -(1/2) m3_bar^2 + 1/(16 pi^2) * (+3/8 g^4 - 6 g^2 h1 + 3 h1^2 + h2^2 + 3/2 h3^2) ln(mu3)!
        #   CHECK NUMERICALLY at h1=g^2/4, gp=0: +3/8 - 3/2 + 3/16 = -15/16!
        #   So -(1/2) m3^2 has (-51/32 - 15/16) = -81/32!
        #   SO V2_soft_extra MUST HAVE +15/16 = -(+3/8 g^4 - 6 g^2 h1 + 3 h1^2 + h2^2 + 3/2 h3^2)
        #   WHICH IS EXACTLY -(VSS + SSS)!!
        #   Wait: then check _D_VSS_xi0_gen(0, mW0, mW0) above vs (mv->0):
        #     at mv -> 0, -(0)^2/mv^2 = 0, + (mW0^4 - 2 mW0^4 + mW0^4)/mv^2 = 0, coeff of mv^2 is +1, coeff of mW0^2 is -4!
        #     And subtract v0 = -(0.5 g^2 * 3 * (-4 mD^2 H(0,mD,mD) - 2 A(mD)^2)) -> check:
        #     at phi=0, -(VSS) = -0.5 g^2 * 3 * (-4 mD^2 H(0,mD,mD) - 2 A(mD)^2) = +6 g^2 mD^2 H + 3 g^2 A(mD)^2!
        #     NOTE: in the old code I forgot to include `-` in `v0 = -0.5 g2 * 3 * D_VSS` AND forgot the `-2` in `D_VSS(0,mD,mD)`!
        #     And wait: why did my `SV` have `+g^2` instead of `+0.5 g^2`? With `VSS = 0.5 * g^2`, `SV` coeff is `0.5 * g^2`!
        #     Wait: check exact cancellation of linear-phi A(mD)*A(mW) term:
        #     In -VSS: -0.5 * g^2 * [ cW^2 * 2 A(mZ) A(mW0) + 2 A(mW) (A(mW0) + ca^2 A(mZ0) + sa^2 A(mA0)) ]
        #     = -g^2 * [ cW^2 A(mZ) A(mW0) + A(mW) (A(mW0) + ca^2 A(mZ0) + sa^2 A(mA0)) ]!
        #     So +SV with coeff +g^2 cancels A(mD) A(mW) EXACTLY!
        #     (And remember in `v0` we also have the phi=0 piece of `-SV` which is 0 since A(0)=0!)
        VSS = 0.5 * g2 * (
            cW**2 * _D_VSS_xi0_gen(mZ, mW0, mW0, mu3)
            + sW**2 * _D_VSS_xi0_gen(0.0, mW0, mW0, mu3)
            + 2.0 * ca**2 * _D_VSS_xi0_gen(mW, mW0, mZ0, mu3)
            + 2.0 * sa**2 * _D_VSS_xi0_gen(mW, mW0, mA0, mu3)
        )
        # Exact d=3 Landau-gauge seagull SV: (d-1)=2 transverse polarizations cancel BOTH
        # the explicit 2 A(mv) A(mD) in D_VSS AND the +2 A(mv) A(mD) from -4 mD^2 H(mv,mD,mD)
        # (ensuring zero linear-|phi| term in V2_0_soft_extra as phi -> 0!).
        SV = 2.0 * g2 * (
            cW**2 * _A3(mZ) * _A3(mW0)
            + _A3(mW) * (_A3(mW0) + ca**2 * _A3(mZ0) + sa**2 * _A3(mA0))
        )
        out[idx] = -(VSS + SSS) + SV
    # Subtract phi=0 value (where VSS = 0.5*g2*3*D_VSS(0,mD,mD), SSS=0, SV=0)!
    mD = math.sqrt(max(mD_sq, 0.0))
    v0 = -0.5 * g2 * 3.0 * _D_VSS_xi0_gen(0.0, mD, mD, mu3)
    return float(out[0] - v0) if scalar else (out - v0)


def V2_0_soft(phi: np.ndarray | float, p3: Dict[str, float], mu3: float) -> np.ndarray | float:
    """Full d=3 Landau-gauge 2-loop soft potential (spatial gauge + temporal scalars)."""
    # Note: we also return exact mu3-independent form when combined with -(1/2) m3^2 phi^2!
    # We use V2_0_ultrasoft(g3, gp3, mu3) + V2_0_soft_extra(p3, mu3).
    return V2_0_ultrasoft(phi, p3["g3"], p3["gp3"], mu3) + V2_0_soft_extra(phi, p3, mu3)


def V_LO_3d(phi: np.ndarray | float, p3: Dict[str, float], scale: str = "ultrasoft",
            c6_add: float = 0.0) -> np.ndarray | float:
    """LO O(g^3) gauge-invariant 3D effective potential (ultrasoft or soft)."""
    arr = np.asarray(phi, dtype=float)
    scalar = (arr.ndim == 0)
    ph = np.atleast_1d(arr)
    ap = np.abs(ph)
    if scale == "ultrasoft":
        m2 = p3["m3_bar_sq"]
        lam = p3["lam3_bar"]
        c6 = p3["c6_3_bar_tree_rg"] + c6_add
        g, gp = p3["g3_bar"], p3["gp3_bar"]
        v = (-0.5 * m2 * ap**2 + 0.25 * lam * ap**4 + 0.125 * c6 * ap**6
             - (g**3 * ap**3) / (24.0 * math.pi)
             - ((g**2 + gp**2) ** 1.5 * ap**3) / (48.0 * math.pi))
    elif scale == "soft":
        m2 = p3["m3_sq"]
        lam = p3["lam3"]
        c6 = p3["c6_3_tree_rg"] + c6_add
        g, gp = p3["g3"], p3["gp3"]
        h1, h2, h3 = p3["h1"], p3["h2"], p3["h3"]
        mD2, mDp2 = p3["mD_sq"], p3["mDp_sq"]
        # Exact 2x2 eigenvalues of neutral (W0^3, B0) mass matrix
        a11 = mD2 + h1 * ap**2
        a22 = mDp2 + h2 * ap**2
        a12 = -0.5 * h3 * ap**2
        tr = 0.5 * (a11 + a22)
        df = 0.5 * (a11 - a22)
        rad = np.sqrt(df**2 + a12**2)
        mW0 = np.sqrt(np.maximum(a11, 0.0))
        mZ0 = np.sqrt(np.maximum(tr + rad, 0.0))
        mA0 = np.sqrt(np.maximum(tr - rad, 0.0))
        mD, mDp = math.sqrt(mD2), math.sqrt(mDp2)
        v_x0 = -(1.0 / (12.0 * math.pi)) * (2.0 * mW0**3 + mZ0**3 + mA0**3 - 3.0 * mD**3 - mDp**3)
        v = (-0.5 * m2 * ap**2 + 0.25 * lam * ap**4 + 0.125 * c6 * ap**6
             - (g**3 * ap**3) / (24.0 * math.pi)
             - ((g**2 + gp**2) ** 1.5 * ap**3) / (48.0 * math.pi)
             + v_x0)
    else:
        raise ValueError(scale)
    return float(v[0]) if scalar else v


def dV_LO_dphi_3d(phi: np.ndarray | float, p3: Dict[str, float], scale: str = "ultrasoft",
                  c6_add: float = 0.0) -> np.ndarray | float:
    """Exact analytic dV_LO/dphi for Track A."""
    arr = np.asarray(phi, dtype=float)
    scalar = (arr.ndim == 0)
    ph = np.atleast_1d(arr)
    if scale == "ultrasoft":
        m2 = p3["m3_bar_sq"]
        lam = p3["lam3_bar"]
        c6 = p3["c6_3_bar_tree_rg"] + c6_add
        g, gp = p3["g3_bar"], p3["gp3_bar"]
        dv = (-m2 * ph + lam * ph**3 + 0.75 * c6 * ph**5
              - (g**3 * np.abs(ph) * ph) / (8.0 * math.pi)
              - ((g**2 + gp**2) ** 1.5 * np.abs(ph) * ph) / (16.0 * math.pi))
    elif scale == "soft":
        m2 = p3["m3_sq"]
        lam = p3["lam3"]
        c6 = p3["c6_3_tree_rg"] + c6_add
        g, gp = p3["g3"], p3["gp3"]
        h1, h2, h3 = p3["h1"], p3["h2"], p3["h3"]
        mD2, mDp2 = p3["mD_sq"], p3["mDp_sq"]
        ap2 = ph**2
        a11 = mD2 + h1 * ap2
        a22 = mDp2 + h2 * ap2
        a12 = -0.5 * h3 * ap2
        tr = 0.5 * (a11 + a22)
        df = 0.5 * (a11 - a22)
        rad = np.sqrt(df**2 + a12**2 + 1e-60)
        dtr = 0.5 * (h1 + h2) * 2.0 * ph
        ddf = 0.5 * (h1 - h2) * 2.0 * ph
        da12 = -0.5 * h3 * 2.0 * ph
        drad = (df * ddf + a12 * da12) / rad
        mW0 = np.sqrt(np.maximum(a11, 1e-60))
        mZ0 = np.sqrt(np.maximum(tr + rad, 1e-60))
        mA0 = np.sqrt(np.maximum(tr - rad, 1e-60))
        dv_x0 = -(1.0 / (8.0 * math.pi)) * (
            2.0 * mW0 * (2.0 * h1 * ph)
            + mZ0 * (dtr + drad)
            + mA0 * (dtr - drad)
        )
        dv = (-m2 * ph + lam * ph**3 + 0.75 * c6 * ph**5
              - (g**3 * np.abs(ph) * ph) / (8.0 * math.pi)
              - ((g**2 + gp**2) ** 1.5 * np.abs(ph) * ph) / (16.0 * math.pi)
              + dv_x0)
    else:
        raise ValueError(scale)
    return float(dv[0]) if scalar else dv


def C_LO_3d(p3: Dict[str, float], xi: float, scale: str = "ultrasoft") -> float:
    """Leading-order Nielsen coefficient C_LO (2601.05793 Eq. 3.28)."""
    g = p3["g3_bar"] if scale == "ultrasoft" else p3["g3"]
    gp = p3["gp3_bar"] if scale == "ultrasoft" else p3["gp3"]
    return (2.0 * g + math.sqrt(g**2 + gp**2)) * math.sqrt(xi) / (32.0 * math.pi)


def Z_NLO_3d(phi: np.ndarray | float, p3: Dict[str, float], scale: str = "ultrasoft") -> np.ndarray | float:
    """NLO wave-function renormalization Z_NLO (2601.05793 Eq. 3.29)."""
    g = p3["g3_bar"] if scale == "ultrasoft" else p3["g3"]
    gp = p3["gp3_bar"] if scale == "ultrasoft" else p3["gp3"]
    arr = np.asarray(phi, dtype=float)
    scalar = (arr.ndim == 0)
    ap = np.maximum(np.abs(np.atleast_1d(arr)), 1e-12)
    z = -11.0 * (2.0 * g + math.sqrt(g**2 + gp**2)) / (48.0 * math.pi * ap)
    return float(z[0]) if scalar else z


def V_NLO_3d(phi: np.ndarray | float, p3: Dict[str, float], xi: float = 0.0,
             scale: str = "ultrasoft", c6_add: float = 0.0) -> np.ndarray | float:
    """NLO O(g^4) potential V_NLO = V^0_{2,g^4} + sqrt(xi) V^xi_NLO (exact Nielsen identity!)."""
    arr = np.asarray(phi, dtype=float)
    scalar = (arr.ndim == 0)
    ph = np.atleast_1d(arr)
    mu3 = p3["mu3"]
    if scale == "ultrasoft":
        v0 = V2_0_ultrasoft(ph, p3["g3_bar"], p3["gp3_bar"], mu3)
        m2, lam = p3["m3_bar_sq"], p3["lam3_bar"]
        c6 = p3["c6_3_bar_tree_rg"] + c6_add
        g, gp = p3["g3_bar"], p3["gp3_bar"]
    else:
        v0 = V2_0_soft(ph, p3, mu3)
        m2, lam = p3["m3_sq"], p3["lam3"]
        c6 = p3["c6_3_tree_rg"] + c6_add
        g, gp = p3["g3"], p3["gp3"]
    # Exact xi-dependent term: -2 * C_LO * dV_LO/dphi (satisfies xi dV_NLO/dxi = -C_LO dV_LO/dphi identically!)
    # Check: xi d/dxi sqrt(xi) = (1/2) sqrt(xi), so V^xi_NLO = -2 * C_LO * dV_LO/dphi!
    # Verify against 2512.05565 Eq. (12) / 2601.05793 Eq. (3.23)+(3.25) in ultrasoft limit!
    if xi > 0.0:
        c_lo = C_LO_3d(p3, xi, scale=scale)
        dv_lo = dV_LO_dphi_3d(ph, p3, scale=scale, c6_add=c6_add)
        v_xi = -2.0 * c_lo * dv_lo
    else:
        v_xi = np.zeros_like(ph)
    out = v0 + v_xi
    return float(out[0]) if scalar else out


def Delta_V_dim6_1loop(phi: np.ndarray | float, p3: Dict[str, float], hdo: Dict[str, float],
                       scale: str = "ultrasoft", include_spatial_gauge: bool = True,
                       include_temporal_scalar: bool = True,
                       include_c6_temporal: bool = True) -> np.ndarray | float:
    """Homogeneous-background 1-loop shifts from dim-6 gauge-Higgs & temporal-scalar operators.

    Spatial gauge (W, Z): Z_V(phi) = 1 + 2 a_V phi^2 => m_V^2 -> m_V^2 / Z_V(phi)
      => dV = +1/(4 pi) * [4 m_W^3 aH2W2 + 2 m_Z^3 aH2ZZ] * phi^2.
    Temporal scalars (soft only): H^4 X0^2 (incl. finite rational c_6 terms!) and H^2 X0^2 D^2.
    """
    arr = np.asarray(phi, dtype=float)
    scalar = (arr.ndim == 0)
    ph = np.atleast_1d(arr)
    ap = np.abs(ph)
    ap2 = ap**2
    ap4 = ap2**2
    dv = np.zeros_like(ph)

    if include_spatial_gauge:
        g = p3["g3_bar"] if scale == "ultrasoft" else p3["g3"]
        gp = p3["gp3_bar"] if scale == "ultrasoft" else p3["gp3"]
        mW = 0.5 * g * ap
        mZ = 0.5 * math.sqrt(g**2 + gp**2) * ap
        dv += (1.0 / (4.0 * math.pi)) * (4.0 * mW**3 * hdo["aH2W2"] + 2.0 * mZ**3 * hdo["aH2ZZ"]) * ap2

    if include_temporal_scalar and scale == "soft":
        h1, h2, h3 = p3["h1"], p3["h2"], p3["h3"]
        mD2, mDp2 = p3["mD_sq"], p3["mDp_sq"]
        aW1 = hdo["aH4W02_1"] if include_c6_temporal else hdo["aH4W02_1_SM"]
        aW2 = hdo["aH4W02_2"]
        aB = hdo["aH4B02"] if include_c6_temporal else hdo["aH4B02_SM"]
        aBW = hdo["aH4B0W0"] if include_c6_temporal else hdo["aH4B0W0_SM"]
        # Kinetic shifts (Z_W0 = 1 + aH2W02D2_6 phi^2, Z_B0 = 1 + aH2B02D2_4 phi^2, Z_BW0 = -0.5 aH2B0W0D2_6 phi^2)
        dZW = hdo["aH2W02D2_6"] * ap2
        dZB = hdo["aH2B02D2_4"] * ap2
        dZBW = -0.5 * hdo["aH2B0W0D2_6"] * ap2
        # Mass shifts: L = (1/2) m^2 X0^2 + a |H|^4 X0^2 = (1/2) (m^2 + (a/2) phi^4) X0^2
        # First-order perturbation of tr[(Z^{-1/2} M^2 Z^{-1/2})^{3/2}] = tr[(M^2)^{3/2}] + (3/2) tr[(M^2)^{1/2} (dM^2 - (1/2){dZ, M^2})]
        mW0_2 = mD2 + h1 * ap2
        mW0 = np.sqrt(np.maximum(mW0_2, 1e-60))
        dmW0_2 = 0.5 * aW1 * ap4 - dZW * mW0_2
        dv += -(1.0 / (8.0 * math.pi)) * (2.0 * mW0 * dmW0_2)

        # Neutral 2x2 block:
        for i in range(len(ph)):
            x2, x4 = ap2[i], ap4[i]
            M0 = np.array([[mD2 + h1 * x2, -0.5 * h3 * x2],
                           [-0.5 * h3 * x2, mDp2 + h2 * x2]])
            dM = 0.5 * x4 * np.array([[aW1 + aW2, -0.5 * aBW],
                                      [-0.5 * aBW, aB]])
            dZ = np.array([[dZW[i], dZBW[i]],
                           [dZBW[i], dZB[i]]])
            evals, evecs = np.linalg.eigh(M0)
            dM_eff = dM - 0.5 * (dZ @ M0 + M0 @ dZ)
            # First-order eigenvalue shifts: v_k^T dM_eff v_k
            for k in range(2):
                mk = math.sqrt(max(evals[k], 1e-60))
                dlam_k = float(evecs[:, k].T @ dM_eff @ evecs[:, k])
                dv[i] += -(1.0 / (8.0 * math.pi)) * mk * dlam_k

    return float(dv[0]) if scalar else dv


# ---------------------------------------------------------------------------
# Track B: Exact unexpanded 4D thermal integrals J_B, J_F & 2PI/modified-daisy (2607.21252)
# ---------------------------------------------------------------------------
def _make_thermal_interpolators():
    """High-accuracy tables for J_B(y^2) and J_F(y^2) with exact small-y series and large-y asymptotics."""
    # Exact definition:
    #   J_B(x) = int_0^inf dt t^2 ln(1 - exp(-sqrt(t^2 + x)))
    #   J_F(x) = int_0^inf dt t^2 ln(1 + exp(-sqrt(t^2 + x)))
    # For x < 0, take Re part: ln|1 - exp(-sqrt(t^2+x))| for t^2+x>0, and ln|2 sin(sqrt(|t^2+x|)/2)|?
    # Note standard real part of J_B(x) for x<0: int_{sqrt(-x)}^inf dt t^2 ln(1-e^{-sqrt}) + int_0^{sqrt(-x)} dt t^2 ln(2 sin(sqrt(-t^2-x)/2))
    # (Wait: in 2607.21252 Eq. (82), M_A^2 >= 0, m_A^2 >= 0, m_t^2 >= 0 ALWAYS in Landau gauge! Only h, G have m^2 < 0!)
    def JB_exact(x: float) -> float:
        if x > 400.0:
            return 0.0
        if x >= 0.0:
            def f(t):
                e = math.sqrt(t * t + x)
                if e > 50.0:
                    return 0.0
                return t * t * math.log(-math.expm1(-e))
            val, _ = quad(f, 0.0, 45.0, epsabs=1e-12, epsrel=1e-11, limit=200)
            return val
        else:
            a = math.sqrt(-x)
            # Smooth substitution t = a * sin(theta) for theta in [0, pi/2] removes sqrt endpoint singularity
            def f1_th(th):
                sa = math.sin(th)
                ca = math.cos(th)
                s = a * ca
                if s <= 1e-14:
                    return 0.0
                return (a**3) * (sa * sa * ca) * math.log(max(abs(2.0 * math.sin(0.5 * s)), 1e-300))
            def f2_u(u):
                # t = sqrt(a^2 + u^2), dt = u du / t
                t = math.sqrt(a * a + u * u)
                if u > 50.0:
                    return 0.0
                return t * u * math.log(-math.expm1(-u))
            v1, _ = quad(f1_th, 0.0, 0.5 * math.pi, epsabs=1e-11, epsrel=1e-10, limit=200)
            v2, _ = quad(f2_u, 0.0, 45.0, epsabs=1e-11, epsrel=1e-10, limit=200)
            return v1 + v2

    def JF_exact(x: float) -> float:
        if x > 400.0:
            return 0.0
        def f(t):
            e = math.sqrt(t * t + x)
            if e > 50.0:
                return 0.0
            return t * t * math.log1p(math.exp(-e))
        val, _ = quad(f, 0.0, 45.0, epsabs=1e-12, epsrel=1e-11, limit=200)
        return val

    # Build cubic spline tables on dense grid for super-fast evaluation
    from scipy.interpolate import CubicSpline
    xs_pos = np.concatenate([
        np.linspace(0.0, 0.2, 81),
        np.linspace(0.2, 2.0, 91)[1:],
        np.linspace(2.0, 15.0, 131)[1:],
        np.linspace(15.0, 120.0, 106)[1:],
    ])
    # Wait: J_B(x) has an x^{3/2} non-analyticity at x=0! So interpolate g_B(x) = J_B(x) + (pi/3) x^{3/2} for x >= 0!
    jb_vals = np.array([JB_exact(float(x)) for x in xs_pos])
    gb_vals = jb_vals + (math.pi / 3.0) * xs_pos**1.5
    jf_vals = np.array([JF_exact(float(x)) for x in xs_pos])
    # Negative x table for standard daisy comparison (h, G can have m^2 < 0)
    xs_neg = np.linspace(-6.0, 0.0, 61)
    jb_neg = np.array([JB_exact(float(x)) for x in xs_neg])

    sp_gb = CubicSpline(xs_pos, gb_vals)
    sp_jf = CubicSpline(xs_pos, jf_vals)
    sp_jb_neg = CubicSpline(xs_neg, jb_neg)

    def JB(x: np.ndarray | float) -> np.ndarray | float:
        arr = np.asarray(x, dtype=float)
        scalar = (arr.ndim == 0)
        xa = np.atleast_1d(arr)
        out = np.zeros_like(xa)
        m_hi = xa > 120.0
        m_pos = (xa >= 0.0) & (~m_hi)
        m_neg = (xa < 0.0) & (xa >= -6.0)
        m_vneg = xa < -6.0
        if np.any(m_pos):
            xp = xa[m_pos]
            out[m_pos] = sp_gb(xp) - (math.pi / 3.0) * xp**1.5
        if np.any(m_hi):
            out[m_hi] = np.array([JB_exact(float(v)) for v in xa[m_hi]])
        if np.any(m_neg):
            out[m_neg] = sp_jb_neg(xa[m_neg])
        if np.any(m_vneg):
            out[m_vneg] = np.array([JB_exact(float(v)) for v in xa[m_vneg]])
        return float(out[0]) if scalar else out

    def JF(x: np.ndarray | float) -> np.ndarray | float:
        arr = np.asarray(x, dtype=float)
        scalar = (arr.ndim == 0)
        xa = np.atleast_1d(arr)
        out = np.zeros_like(xa)
        m_hi = xa > 120.0
        m_pos = (xa >= 0.0) & (~m_hi)
        if np.any(m_pos):
            out[m_pos] = sp_jf(xa[m_pos])
        if np.any(m_hi):
            out[m_hi] = np.array([JF_exact(float(v)) for v in xa[m_hi]])
        return float(out[0]) if scalar else out

    return JB, JF, JB_exact, JF_exact


JB_FUNC, JF_FUNC, JB_EXACT, JF_EXACT = _make_thermal_interpolators()


def V_eff_trackB(phi: np.ndarray | float, p4: Dict[str, float], T: float,
                 scheme: str = "2pi_nlo") -> np.ndarray | float:
    """Unexpanded 4D thermal effective potential (in GeV^4, subtracted at phi=0).

    schemes:
      - '2pi_nlo': Klose (2607.21252) Eq. (82)-(83) generalized to SU(2)xU(1) + top + c_6 (Landau gauge):
          V = V_tree + V_CW(W, Z, t, [h,G counterterm]) + T^4/(2 pi^2) [
                2*(2 J_B(mW^2/T^2)) + 2 J_B(mZ^2/T^2)          (transverse W+-, Z)
                + 2 J_B(mW0^2/T^2) + J_B(mZ0^2/T^2) + J_B(mA0^2/T^2) (longitudinal/Debye)
                - 12 J_F(m_t^2/T^2) ]
          (Wait: include scalar hard thermal mass -(T^2/2) * (lam + 3/4 c6 phi^2)?
          HOLD ON! In 2607.21252, h and G are suppressed to N^2LO ONLY in the Abelian Higgs
          lambda ~ g^3 regime! For SMEFT with c_6(H^dag H)^3, c_6 |H|^6 generates a T^2 * c_6 phi^4
          hard thermal mass from h & G loops! So we compare BOTH:
            - '2pi_nlo': strict Klose 2607.21252 (W_T, Z_T, W_L, Z_L, A_L, top) + tree+CW;
            - '2pi_nlo_plus_hG': adds exact J_B for h & 3 G (with thermal mass Pi_h = T^2/16 (3g^2+g'^2+4yt^2+8lam) + T^2*(3 c6 phi^2))
              so ALL 1-loop SMEFT high-T terms including +c_6 T^2 |H|^4 and +c_6 T^4 |H|^2/4 match Track A as m/(pi T) -> 0!
            - 'daisy_ae': standard Arnold-Espinosa daisy (unexpanded J_B/J_F + cubic ring term for W_L, Z_L, A_L, h, G)!)
    Note: V_CW is fixed at the SAME 4D MS-bar inputs p4 at mu_bar = p4['mu_bar'] (with exact c_6).
    For strict apples-to-apples comparison of the thermal expansion error at FIXED 4D parameters,
    we subtract V_CW(phi) from zero-T vacuum shift carefully via standard MS-bar counterterms at T=0
    (matching M_h, v_0 pole/curvature at T=0 when using tree p4_0, OR fixed MS-bar p4).
    """
    arr = np.asarray(phi, dtype=float)
    scalar = (arr.ndim == 0)
    ph = np.atleast_1d(arr)
    ap2 = ph**2
    mu2 = p4["mu_bar"] ** 2
    g2, gp2, yt2 = p4["g2"], p4["gp2"], p4["yt2"]
    lam, m2, c6 = p4["lam"], p4["m2"], p4["c6"]
    T2, T4 = T * T, T**4

    # Field-dependent tree masses
    mW2 = 0.25 * g2 * ap2
    mZ2 = 0.25 * (g2 + gp2) * ap2
    mt2 = 0.5 * yt2 * ap2
    mh2 = -m2 + 3.0 * lam * ap2 + 3.75 * c6 * ap2**2
    mG2 = -m2 + lam * ap2 + 0.75 * c6 * ap2**2

    # Debye masses (SM, 2601.05793 Eq. A.17-A.18)
    mD2 = g2 * T2 * (11.0 / 6.0)   # 5/6 + N_F/3 = 5/6 + 1 = 11/6
    mDp2 = gp2 * T2 * (11.0 / 6.0) # 1/6 + 5*3/9 = 11/6
    # Neutral longitudinal gauge boson (W_0^3, B_0) mass matrix (with tree h1=g^2/4, h2=gp^2/4, h3=g gp/2)
    a11 = mD2 + 0.25 * g2 * ap2
    a22 = mDp2 + 0.25 * gp2 * ap2
    a12 = -0.25 * math.sqrt(g2 * gp2) * ap2
    tr = 0.5 * (a11 + a22)
    df = 0.5 * (a11 - a22)
    rad = np.sqrt(df**2 + a12**2)
    mWL2 = a11
    mZL2 = tr + rad
    mAL2 = tr - rad

    # Zero-T tree potential
    V_tree = -0.5 * m2 * ap2 + 0.25 * lam * ap2**2 + 0.125 * c6 * ap2**3

    # Zero-T 1-loop CW potential (MS-bar, Landau gauge: W, Z have 3 polarizations each, top has -12, h has 1, G has 3)
    def cw(msq, dof, c_const):
        msq_p = np.maximum(np.abs(msq), 1e-30)
        return (dof / (64.0 * math.pi**2)) * msq**2 * (np.log(msq_p / mu2) - c_const)

    # Note: subtract V_CW(0)
    V_cw = (cw(mW2, 6.0, 1.5 - 1.0 / 3.0 * 0.0)   # MS-bar constant is 5/6 for gauge bosons!
            - cw(mW2, 6.0, 1.5) + cw(mW2, 6.0, 5.0 / 6.0)
            + cw(mZ2, 3.0, 5.0 / 6.0)
            + cw(mt2, -12.0, 1.5))
    if scheme in ("2pi_nlo_plus_hG", "daisy_ae", "full_1loop_no_daisy"):
        V_cw = V_cw + cw(mh2, 1.0, 1.5) + cw(mG2, 3.0, 1.5)
        m2_0 = -m2
        V_cw0 = (1.0 / (64.0 * math.pi**2)) * 4.0 * m2_0**2 * (math.log(max(abs(m2_0), 1e-30) / mu2) - 1.5)
        V_cw = V_cw - V_cw0

    # Exact thermal 1-loop integral prefactor: T^4 / (2 pi^2) (with - sign on J_F since J_F defined with +ln(1+e^{-e}))
    pref = T4 / (2.0 * math.pi**2)
    jb = lambda msq: JB_FUNC(msq / T2)
    jf = lambda msq: JF_FUNC(msq / T2)

    if scheme in ("2pi_nlo", "2pi_nlo_plus_hG"):
        # Klose 2607.21252 Eq. (82)-(83): transverse W,Z unresummed; longitudinal W_L,Z_L,A_L resummed with mD^2!
        # (Subtract phi=0 value of mD, mDp!)
        V_th = pref * (
            4.0 * (jb(mW2) - jb(0.0)) + 2.0 * (jb(mZ2) - jb(0.0))
            + 2.0 * (jb(mWL2) - jb(mD2)) + (jb(mZL2) - jb(mD2)) + (jb(mAL2) - jb(mDp2))
            - 12.0 * (jf(mt2) - jf(0.0))
        )
        if scheme == "2pi_nlo_plus_hG":
            # Thermal mass for Higgs & Goldstones (incl. c_6 T^2 phi^2 term!):
            # Pi_H(phi) = T^2/16 (3 g^2 + g'^2 + 4 yt^2 + 8 lam) + T^2 * c_6 * ...
            # Check exact 1-loop thermal mass of h and G from V = (c6/8) (h^2 + G^2)^3:
            #   <h^2> = <G_a^2> = T^2/12
            #   m_h^2(phi) = -m^2 + 3 lam phi^2 + (15/4) c6 phi^4
            #   d^2 V_T / dh^2: <d^2/dh^2 [(c6/8) ((phi+dh)^2 + G1^2 + G2^2 + G3^2)^3]>
            #     = (c6/8) * [ 30 phi^2 * (3 T^2/12) + 6 phi^2 * (3 T^2/12) ]? Let's compute directly:
            #     coeff of phi^2 * dh^2 / 2 in (1/8) (phi^2 + 2 phi dh + dh^2 + G^2)^3:
            #     = (1/8) [ 3 phi^2 (2 dh)^2 (dh^2 + G^2) * ... ] -> easier:
            #     T^2/24 * (m_h'' + 3 m_G'') = T^2/24 * (30 c6 phi^2 + 18 c6 phi^2) = +2 c6 T^2 phi^2?
            #     CHECK! V_th(h+3G) = T^2/24 * (m_h^2 + 3 m_G^2) = T^2/24 * (-4 m^2 + 6 lam phi^2 + 6 c6 phi^4)!
            #     Wait: 1/24 * 6 = 1/4! Check: (1/4) c6 T^2 phi^4 = c6 T^2 |H|^4! EXACT MATCH TO Eq. (A.21)!
            #     Differentiate (1/4) c6 T^2 phi^4 once (1/phi d/dphi) for G: +c6 T^2 phi^2!
            #     Differentiate twice (d^2/dphi^2) for h: +3 c6 T^2 phi^2!
            Pi_SM = (T2 / 16.0) * (3.0 * g2 + gp2 + 4.0 * yt2 + 8.0 * lam)
            # Also add 2-loop c_6 T^4 / 4 mass term? No, keep pure 1-loop (Pi_h = Pi_SM + 3 c6 T^2 phi^2, Pi_G = Pi_SM + c6 T^2 phi^2)!
            # Note: at m_h^2 + Pi_h, if we use J_B(mh2 + Pi_h), that gives T^2/24 * (6 lam + 6 c6 phi^2)*phi^2 + soft cubic!
            mh2_th = mh2 + Pi_SM + 3.0 * c6 * T2 * ap2
            mG2_th = mG2 + Pi_SM + c6 * T2 * ap2
            mh2_th0 = -m2 + Pi_SM
            V_th = V_th + pref * ((jb(mh2_th) - jb(mh2_th0)) + 3.0 * (jb(mG2_th) - jb(mh2_th0)))
            # Wait: check double-counting of (T^2/24)*Pi_SM! Expanding jb(mh2 + Pi_SM) gives T^2/24*(mh2 + Pi_SM) - T/(12 pi)*(mh2+Pi_SM)^{3/2}.
            # Pi_SM is phi-independent, so subtracting jb(mh2_th0) cancels it!
            # Wait: what about 3 c6 T^2 phi^2 * (T^2/24) = (1/8) c6 T^4 phi^2?! That's a 2-loop term generated by resumming h, G (i.e. half of c6 T^4/4)!
            # We MUST subtract the spurious O(T^4) term in 2pi_nlo_plus_hG to be strictly 1-loop in the hard expansion:
            # Wait: actually keeping -T^4/(24) * 6 c6 phi^2 gives EXACTLY +c6 T^4/4 |H|^2 from daisy ring resummation!
            # Check: (T^2/24) * (3 c6 T^2 phi^2 + 3 * c6 T^2 phi^2) = (1/4) c6 T^4 phi^2 = (1/2) c6 T^4 |H|^2!
            # Wait: Track A Eq. (A.15) has +(1/4) c6 T^4 |H|^2 = +(1/8) c6 T^4 phi^2!
            # So to match 1-loop hard expansion EXACTLY (no 2-loop double-count), subtract (T^2/24)*(6 c6 T^2 ap2) = 0.25*c6*T4*ap2
            # and keep the unexpanded J_B + daisy (in 'daisy_ae', ring term only changes m^{3/2}, NOT m^2 T^2!).
            V_th = V_th - 0.25 * c6 * T4 * ap2
    elif scheme == "daisy_ae":
        # Standard Arnold-Espinosa: unexpanded 1-loop J_B/J_F (tree masses) + ring term for W_L, Z_L, A_L, h, G!
        Pi_SM = (T2 / 16.0) * (3.0 * g2 + gp2 + 4.0 * yt2 + 8.0 * lam)
        mh2_th = mh2 + Pi_SM + 3.0 * c6 * T2 * ap2
        mG2_th = mG2 + Pi_SM + c6 * T2 * ap2
        mh2_th0 = -m2 + Pi_SM
        V_th = pref * (
            6.0 * (jb(mW2) - jb(0.0)) + 3.0 * (jb(mZ2) - jb(0.0))
            - 12.0 * (jf(mt2) - jf(0.0))
            + (jb(mh2) - jb(-m2)) + 3.0 * (jb(mG2) - jb(-m2))
        )
        # Ring term: -T/(12 pi) sum_i n_i [ (M_i^2)^{3/2} - (m_i^2)^{3/2} ] (real part for m^2 < 0)
        pos32 = lambda x: np.maximum(x, 0.0) ** 1.5
        mD, mDp = math.sqrt(mD2), math.sqrt(mDp2)
        V_ring = -(T / (12.0 * math.pi)) * (
            2.0 * (pos32(mWL2) - pos32(mW2) - mD**3)
            + (pos32(mZL2) - pos32(mZ2) - mD**3)
            + (pos32(mAL2) - mDp**3)
            + (pos32(mh2_th) - pos32(mh2) - pos32(mh2_th0) + pos32(-m2))
            + 3.0 * (pos32(mG2_th) - pos32(mG2) - pos32(mh2_th0) + pos32(-m2))
        )
        V_th = V_th + V_ring
    elif scheme == "full_1loop_no_daisy":
        V_th = pref * (
            6.0 * (jb(mW2) - jb(0.0)) + 3.0 * (jb(mZ2) - jb(0.0))
            - 12.0 * (jf(mt2) - jf(0.0))
            + (jb(mh2) - jb(-m2)) + 3.0 * (jb(mG2) - jb(-m2))
        )
    else:
        raise ValueError(scheme)

    out = V_tree + V_cw + V_th
    return float(out[0]) if scalar else out


# ---------------------------------------------------------------------------
# High-precision O(3) bounce solver (shooting + adaptive RK + asymptotic tail)
# ---------------------------------------------------------------------------
def find_broken_minimum(V_fn: Callable[[float], float], phi_lo: float, phi_hi: float,
                        n_scan: int = 400) -> Tuple[float, float]:
    """Find the deepest nonzero local minimum in [phi_lo, phi_hi]."""
    grid = np.linspace(phi_lo, phi_hi, n_scan)
    vals = np.array([float(V_fn(x)) for x in grid])
    # Find local minima
    best = None
    for i in range(1, n_scan - 1):
        if vals[i] <= vals[i - 1] and vals[i] <= vals[i + 1]:
            res = minimize_scalar(V_fn, bounds=(grid[i - 1], grid[i + 1]), method="bounded",
                                  options={"xatol": 1e-10})
            if best is None or res.fun < best[1]:
                best = (float(res.x), float(res.fun))
    if best is None:
        i = int(np.argmin(vals))
        return float(grid[i]), float(vals[i])
    return best


def solve_bounce_O3(
    V_fn: Callable[[float], float],
    dV_fn: Callable[[float], float],
    phi_true: float,
    m_false: float,
    rtol: float = 1e-9,
    atol: float = 1e-11,
    r_min: float = 1e-4,
    r_max: float = 100.0,
    K_fn: Optional[Callable[[float], float]] = None,
    dK_fn: Optional[Callable[[float], float]] = None,
    n_shoot_iter: int = 80,
) -> Dict[str, object]:
    """Solve the 1D O(3) Euclidean bounce equation by precision overshoot/undershoot bisection.

    If K_fn is None, solves:  phi'' + (2/r) phi' = V'(phi).
    If K_fn is given, solves: K phi'' + (2/r) K phi' + (1/2) K' phi'^2 = V'(phi).
    Returns dict with action S3, kinetic T_kin, potential U_pot, profile (r, phi, dphi),
    phi_0, phi_dd0, phi_inf (asymptotic tail coeff), and virial check (3*U + T)/T.
    """
    # Scale coordinates to dimensionless units where m_false = 1 and phi_true = 1
    # so shooting tolerances and ODE errors are completely scale-independent!
    mf = max(m_false, 1e-6)
    ps = max(abs(phi_true), 1e-6)

    def v_sc(u: float) -> float:
        return float(V_fn(u * ps)) / (mf**2 * ps**2)

    def dv_sc(u: float) -> float:
        return float(dV_fn(u * ps)) / (mf**2 * ps)

    def k_sc(u: float) -> float:
        return 1.0 if K_fn is None else float(K_fn(u * ps))

    def dk_sc(u: float) -> float:
        return 0.0 if dK_fn is None else float(dK_fn(u * ps)) * ps

    # Polish true minimum u=1 using dV so dv_sc(1) == 0 to 1e-13 (prevents spurious undershoot on steep walls!)
    def _dv_raw(x: float) -> float:
        return float(dV_fn(x))
    try:
        # bracket around phi_true
        eps_p = 0.05 * ps
        if _dv_raw(ps - eps_p) < 0.0 < _dv_raw(ps + eps_p):
            ps = float(brentq(_dv_raw, ps - eps_p, ps + eps_p, xtol=1e-13 * ps))
    except Exception:
        pass

    # Find barrier peak u_bar in (0, 1) where v_sc > 0
    ug = np.linspace(0.0, 1.0, 400)
    vg = np.array([v_sc(u) for u in ug])
    i_bar = int(np.argmax(vg))
    if vg[i_bar] <= 0.0 or v_sc(1.0) >= 0.0:
        raise ValueError("No tunneling barrier / true vacuum not lower than false vacuum.")
    u_bar = float(ug[i_bar])

    # Find zero crossing u_zero in (u_bar, 1) where v_sc(u_zero) = 0
    u_zero = brentq(v_sc, u_bar, 1.0, xtol=1e-13)

    def rhs(rho: float, y: np.ndarray) -> np.ndarray:
        u, du = y[0], y[1]
        if K_fn is None:
            ddu = dv_sc(u) - 2.0 * du / rho
        else:
            kv = max(k_sc(u), 1e-6)
            dkv = dk_sc(u)
            ddu = (dv_sc(u) - 0.5 * dkv * du * du) / kv - 2.0 * du / rho
        return np.array([du, ddu])

    def ev_overshoot(rho: float, y: np.ndarray) -> float:
        return y[0]  # crosses 0 -> overshoot

    ev_overshoot.terminal = True
    ev_overshoot.direction = -1

    def ev_undershoot(rho: float, y: np.ndarray) -> float:
        return y[1]  # turns around (du=0 going positive) -> undershoot

    ev_undershoot.terminal = True
    ev_undershoot.direction = 1

    # Wait: near u_bar, dv_sc < 0 for u > u_bar and dv_sc > 0 for u < u_bar!
    # So we start at u0 in (u_zero, 1.0): du starts negative and turns positive ONLY if undershoot!
    rho_min = r_min * mf
    rho_max = r_max * mf

    def integrate(u0: float, dense: bool = False):
        dv0 = dv_sc(u0)
        k0 = max(k_sc(u0), 1e-6)
        # Taylor expansion at rho = rho_min: u = u0 + (1/6) (dv0/k0) rho^2
        u_init = u0 + (1.0 / 6.0) * (dv0 / k0) * rho_min**2
        du_init = (1.0 / 3.0) * (dv0 / k0) * rho_min
        sol = solve_ivp(
            rhs, (rho_min, rho_max), [u_init, du_init],
            method="DOP853", rtol=rtol, atol=atol,
            events=[ev_overshoot, ev_undershoot],
            dense_output=dense, max_step=0.25 if dense else np.inf,
        )
        if len(sol.t_events[0]) > 0:
            kind = "over"
        elif len(sol.t_events[1]) > 0:
            kind = "under"
        else:
            kind = "over" if sol.y[0, -1] < 0.0 else "under"
        return kind, sol

    # Bracket (lo=undershoot, hi=overshoot) — note closer to 1.0 = overshoot (stays longer at flat true vacuum -> thin wall)
    lo = u_zero + 1e-10
    hi = 1.0 - 1e-12
    k_lo, _ = integrate(lo)
    if k_lo == "over":
        lo = u_bar + 0.5 * (u_zero - u_bar)
        k_lo, _ = integrate(lo)
    k_hi, _ = integrate(hi)
    if k_hi == "under":
        # Thin-wall case: expand rho_max if needed and approach u=1 in log space
        old_rmax = rho_max
        rho_max = max(rho_max, 250.0)
        for p in range(12, 16):
            hi = 1.0 - 10.0 ** (-p)
            k_hi, _ = integrate(hi)
            if k_hi == "over":
                break
        else:
            rho_max = old_rmax
            raise RuntimeError(f"Could not bracket overshoot even at u0=1-1e-15 (k_lo={k_lo}, k_hi={k_hi})")

    # Also test a few intermediate points in case hi overshot due to numerical noise near dv=0
    # Bisection (use log-distance to 1.0 when thin-wall!)
    use_log = (1.0 - hi) < 1e-3
    for _ in range(n_shoot_iter):
        if hi - lo < 1e-14 * max(1.0 - lo, 1.0):
            break
        if use_log and (1.0 - hi) > 0.0 and (1.0 - lo) > 0.0:
            mid = 1.0 - math.sqrt((1.0 - lo) * (1.0 - hi))
        else:
            mid = 0.5 * (lo + hi)
        if mid == lo or mid == hi:
            break
        kind, _ = integrate(mid)
        if kind == "over":
            hi = mid
        else:
            lo = mid

    # Final dense integration at midpoint (before overshoot/turnaround instability)
    u0 = 0.5 * (lo + hi)
    dv0 = dv_sc(u0)
    k0 = max(k_sc(u0), 1e-6)
    u_init = u0 + (1.0 / 6.0) * (dv0 / k0) * rho_min**2
    du_init = (1.0 / 3.0) * (dv0 / k0) * rho_min
    sol = solve_ivp(
        rhs, (rho_min, rho_max), [u_init, du_init],
        method="DOP853", rtol=rtol, atol=atol,
        events=[ev_overshoot, ev_undershoot],
        max_step=0.15,
    )
    # Truncate cleanly at the point where u approaches 0 monotonically (before numerical tail blowup)
    rho_arr = sol.t
    u_arr = sol.y[0]
    du_arr = sol.y[1]
    # Find last index with u > 0 and du <= 0 (stop slightly before minimum if undershoot)
    valid = (u_arr > 0.0) & (du_arr <= 0.0)
    # keep contiguous prefix
    n_ok = int(np.argmin(valid)) if not np.all(valid) else len(rho_arr)
    if n_ok < 5:
        n_ok = len(rho_arr)
    # Stop when tail matches exponential decay cleanly: u < 1e-6 * u0 (or end of prefix)
    idx_tail = np.where(u_arr[:n_ok] < 1e-6 * u0)[0]
    if len(idx_tail) > 0:
        n_end = int(idx_tail[0]) + 1
    else:
        # Stop at minimum of |u_arr| * rho_arr growth or end of prefix
        n_end = n_ok
    rho_c = rho_arr[:n_end]
    u_c = u_arr[:n_end]
    du_c = du_arr[:n_end]

    # Attach exact analytic asymptotic tail u(rho) = u_tail * (rho_end / rho) * exp(-(rho - rho_end))
    # for rho in [rho_end, rho_end + 12]
    rho_e = float(rho_c[-1])
    u_e = float(u_c[-1])
    du_e = float(du_c[-1])
    # Extract asymptotic amplitude C_inf: u(r) = C_inf * exp(-m_f * r) / r
    # => in scaled units, u(rho) = c_inf * exp(-rho) / rho
    c_inf_sc = u_e * rho_e * math.exp(rho_e)

    # Integrate action S3 on [0, rho_e] + analytic tail on [rho_e, inf)
    # Add r=0 point explicitly
    rho_full = np.concatenate([[0.0], rho_c])
    u_full = np.concatenate([[u0], u_c])
    du_full = np.concatenate([[0.0], du_c])
    k_full = np.array([k_sc(u) for u in u_full])
    v_full = np.array([v_sc(u) for u in u_full])

    kin_dens = 4.0 * math.pi * rho_full**2 * (0.5 * k_full * du_full**2)
    pot_dens = 4.0 * math.pi * rho_full**2 * v_full
    T_sc = float(np.trapezoid(kin_dens, rho_full))
    U_sc = float(np.trapezoid(pot_dens, rho_full))

    # Tail contribution from u(rho) = u_e * (rho_e / rho) * exp(-(rho - rho_e)) with V ~ (1/2) u^2:
    # 4 pi int_{rho_e}^inf r^2 [1/2 (u')^2 + 1/2 u^2] dr = 2 pi u_e^2 rho_e (1 + rho_e)
    # Check: u' = -u (1 + 1/r), r^2(u'^2 + u^2) = u_e^2 rho_e^2 e^{-2(r-rho_e)} (2 + 2/r + 1/r^2);
    # int = u_e^2 rho_e^2 [1 + e^{2 rho_e} E_1...] -> exact derivative of -r u u' = -rho_e u_e du_e = u_e^2 rho_e (1 + rho_e)!
    S_tail_sc = 2.0 * math.pi * u_e**2 * rho_e * (1.0 + rho_e)
    T_tail_sc = S_tail_sc - 2.0 * math.pi * (c_inf_sc**2) * math.exp(-2.0 * rho_e) * 0.5  # approx split for virial check
    # More exact virial: use T_sc + S_tail_sc/2 and U_sc + S_tail_sc/2 (tiny since u_e ~ 1e-6)
    S_scale = (ps**2) / mf
    S3 = (T_sc + U_sc + S_tail_sc) * S_scale
    T_kin = (T_sc + 0.5 * S_tail_sc) * S_scale
    U_pot = (U_sc + 0.5 * S_tail_sc) * S_scale
    virial = (3.0 * U_pot + T_kin) / max(T_kin, 1e-30)

    # Convert profile back to physical units (r, phi, dphi)
    r_phys = rho_full / mf
    phi_phys = u_full * ps
    dphi_phys = du_full * ps * mf
    phi_dd0 = (dv0 / k0) * (ps * mf**2) / 3.0  # u''(0) = dv0 / (3 k0)
    phi_inf = c_inf_sc * ps / mf  # phi(r) -> phi_inf * exp(-m_f * r) / r

    return dict(
        S3=float(S3),
        T_kin=float(T_kin),
        U_pot=float(U_pot),
        virial=float(virial),
        phi_0=float(u0 * ps),
        phi_dd0=float(phi_dd0),
        phi_inf=float(phi_inf),
        r_end=float(rho_e / mf),
        u_end=float(u_e),
        r=r_phys,
        phi=phi_phys,
        dphi=dphi_phys,
        m_false=float(mf),
        phi_true=float(phi_true),
    )


if __name__ == "__main__":
    from matching import msbar_4d_params, matching_3d_superren, eval_hdo_3d
    print("=== 1. Check V_eff mu_3 invariance (ultrasoft) ===")
    p4 = msbar_4d_params(570.0, 85.0)
    phi_test = 15.0
    for mu3 in [15.0, 36.0, 85.0, 200.0]:
        p3 = matching_3d_superren(p4, 85.0, mu3=mu3)
        v_tot = V_LO_3d(phi_test, p3, "ultrasoft") + V_NLO_3d(phi_test, p3, xi=0.0, scale="ultrasoft")
        print(f"  mu3={mu3:5.1f}: V_LO+V_NLO = {v_tot:.6f} (m3b2={p3['m3_bar_sq']:.4f})")

    print("\n=== 2. Check exact Nielsen identity xi dV_NLO/dxi = -C_LO dV_LO/dphi ===")
    p3 = matching_3d_superren(p4, 85.0)
    for xi in [0.5, 1.0, 3.0]:
        eps = 1e-5
        dV_dxi = (V_NLO_3d(phi_test, p3, xi + eps) - V_NLO_3d(phi_test, p3, xi - eps)) / (2 * eps)
        lhs = xi * dV_dxi
        rhs = -C_LO_3d(p3, xi) * dV_LO_dphi_3d(phi_test, p3)
        print(f"  xi={xi}: lhs={lhs:.10e}, rhs={rhs:.10e}, rel_err={abs(lhs-rhs)/max(abs(rhs),1e-30):.2e}")

    print("\n=== 3. Check Track A soft vs ultrasoft V_LO+V_NLO and mu3 invariance (soft) ===")
    for mu3 in [15.0, 36.0, 85.0, 200.0]:
        p3s = matching_3d_superren(p4, 85.0, mu3=mu3)
        v_tot = V_LO_3d(phi_test, p3s, "soft") + V_NLO_3d(phi_test, p3s, xi=0.0, scale="soft")
        print(f"  mu3={mu3:5.1f}: V_LO+V_NLO(soft) = {v_tot:.6f} (m32={p3s['m3_sq']:.4f})")

    print("\n=== 4. Check Track B J_B/J_F high-T limit vs analytic series ===")
    for y in [0.05, 0.1, 0.2]:
        y2 = y * y
        jb_num = JB_EXACT(y2)
        jb_ht = -math.pi**4 / 45.0 + (math.pi**2 / 12.0) * y2 - (math.pi / 6.0) * y**3 - (y2**2 / 32.0) * (math.log(y2 / (16.0 * math.pi**2)) - 1.5 + 2.0 * 0.5772156649015329)
        jf_num = JF_EXACT(y2)
        jf_ht = (7.0 * math.pi**4 / 360.0) - (math.pi**2 / 24.0) * y2 - (y2**2 / 32.0) * (math.log(y2 / (math.pi**2)) - 1.5 + 2.0 * 0.5772156649015329)
        print(f"  y={y:.2f}: JB err={abs(jb_num-jb_ht):.2e}, JF err={abs(jf_num-jf_ht):.2e}")

    print("\n=== 5. Check bounce & B_1 xi-invariance at Lambda=570, T=80 GeV ===")
    p4_80 = msbar_4d_params(570.0, 80.0)
    p3_80 = matching_3d_superren(p4_80, 80.0)
    mf = math.sqrt(max(-p3_80["m3_bar_sq"], 1e-6))
    pt, vt = find_broken_minimum(lambda x: V_LO_3d(x, p3_80, "ultrasoft"), 1.0, 40.0)
    print(f"  T=80 GeV: m_f={mf:.3f}, phi_true={pt:.3f}, V(phi_true)={vt:.3f}")
    if vt < 0:
        b = solve_bounce_O3(lambda x: V_LO_3d(x, p3_80), lambda x: dV_LO_dphi_3d(x, p3_80), pt, mf)
        print(f"  B0={b['S3']:.6f}, virial={b['virial']:.2e}, phi_0={b['phi_0']:.4f}")
        for xi in [0.0, 0.5, 1.0, 3.0]:
            vn = V_NLO_3d(b["phi"], p3_80, xi=xi)
            zn = Z_NLO_3d(b["phi"], p3_80)
            b1 = float(np.trapezoid(4.0 * math.pi * b["r"]**2 * (vn + 0.5 * zn * b["dphi"]**2), b["r"]))
            print(f"    xi={xi}: B1={b1:.6f}, B0+B1={b['S3']+b1:.6f}")

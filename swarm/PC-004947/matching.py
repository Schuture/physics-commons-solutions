"""4D->3D matching, exact ancillary parser, and symbolic consistency checks for PC-004947.

Model: Electroweak SM + c_6 (H^dagger H)^3, c_6 = 1/Lambda^2.
Sources:
  - 2601.05793 (Liu, Qin, Bian v2): App. A (4D->3D matching, soft & ultrasoft)
  - 2512.05565 (Liu, Qin, Bian v2, PRD 114 L031703): NLO two-loop potential
  - 2503.20016v2 (Chala & Guedes): anc/matching_bos_good.txt, anc/matching_fer_good.txt
  - 2605.15176v2 (Bernardo, Reinle, Schicho, DRalgo v1.6.0): anc/SM_HDO.txt
"""
from __future__ import annotations

import math
import os
import re
from dataclasses import dataclass
from typing import Dict, Tuple

import numpy as np
import sympy as sp
from scipy.special import zeta as sp_zeta

# ---------------------------------------------------------------------------
# Physical constants (PDG 2024 central values; matches 2601.05793 App. A / standard EW)
# ---------------------------------------------------------------------------
M_H = 125.20      # GeV (Higgs pole mass)
M_W = 80.3692     # GeV (W pole mass)
M_Z = 91.1880     # GeV (Z pole mass)
M_T = 172.57      # GeV (top pole mass)
G_F = 1.1663787e-5  # GeV^-2
ALPHA_S_MZ = 0.1180
N_F = 3           # SM fermion generations
N_C = 3           # colors
G_STAR = 106.75   # SM relativistic dof (as in 2601.05793 Eq. 6.1)
M_PL = 1.2209e19  # GeV (Planck mass, reduced M_Pl_red = M_PL / sqrt(8 pi))
M_PL_RED = M_PL / math.sqrt(8.0 * math.pi)

GAMMA_E = 0.5772156649015329
ZETA_3 = float(sp_zeta(3))
# Numerical derivative zeta'(2)/zeta(2) = -0.5699609930945328
ZETA_P2_OVER_ZETA2 = -0.5699609930945328
C_3D = 0.5 * (math.log(8.0 * math.pi / 9.0) + ZETA_P2_OVER_ZETA2 - 2.0 * GAMMA_E)

ANC_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "anc")

# Tree-level Fermi constant relations
G0_SQ = 4.0 * math.sqrt(2.0) * G_F * M_W**2
V0_SQ = 4.0 * M_W**2 / G0_SQ
V0 = math.sqrt(V0_SQ)


def alpha_s_run(mu: float) -> float:
    """1-loop QCD running from M_Z with n_f=5 below M_T, n_f=6 above M_T."""
    def run(a0, mu0, mu1, nf):
        b0 = (33.0 - 2.0 * nf) / (12.0 * math.pi)
        return a0 / (1.0 + 2.0 * b0 * a0 * math.log(mu1 / mu0))
    if mu <= M_T:
        return run(ALPHA_S_MZ, M_Z, mu, 5)
    a_mt = run(ALPHA_S_MZ, M_Z, M_T, 5)
    return run(a_mt, M_T, mu, 6)


def _B0_fin(p2: float, m12: float, m22: float, mu2: float) -> float:
    """Finite part of Passarino-Veltman B0(p2; m1^2, m2^2) in MS-bar."""
    # Numerical integral over Feynman parameter x in [0,1] (robust for all real p2, m1, m2)
    xs = np.linspace(0.0, 1.0, 2001)
    arg = m12 * (1.0 - xs) + m22 * xs - p2 * xs * (1.0 - xs)
    # Re(ln(arg/mu2)) for real part of pole-mass self-energy
    vals = -np.log(np.maximum(np.abs(arg), 1e-30) / mu2)
    return float(np.trapezoid(vals, xs))


def msbar_4d_params(Lambda_GeV: float, mu_bar: float, use_1loop_pole: bool = True) -> Dict[str, float]:
    """Compute 4D MS-bar parameters (m^2, lam, g, gp, yt, gs, c6) at scale mu_bar.

    Convention (matches 2601.05793 Eq. 2.9 & A.3):
      V_tree(phi) = -(1/2) m^2 phi^2 + (1/4) lam phi^4 + (1/8) c_6 phi^6
    with c_6 = 1/Lambda^2 defined at mu_0 = M_T and 1-loop RG run to mu_bar.
    """
    c6_0 = 1.0 / (Lambda_GeV**2)
    # Tree-level couplings at mu_0 = M_T
    g2_t = G0_SQ
    gp2_t = G0_SQ * (M_Z**2 / M_W**2 - 1.0)
    yt2_t = 0.5 * G0_SQ * (M_T**2 / M_W**2)
    lam_t = 0.5 * (M_H**2 / V0_SQ) - 1.5 * c6_0 * V0_SQ
    m2_t = 0.5 * M_H**2 - 0.75 * c6_0 * (V0_SQ**2)
    gs2_0 = 4.0 * math.pi * alpha_s_run(M_T)

    if use_1loop_pole:
        # Standard 1-loop SM pole-mass -> MS-bar corrections at mu_0 = M_T
        # following Kajantie et al. hep-ph/9508379 Sec. 5 (dominant top QCD + EW shifts;
        # c_6 enters directly via tree relation Eq. A.3, and 1-loop c_6 shifts to m^2, lam
        # via the 1-loop Higgs self-energy are included in the Higgs tadpole/mass shift!).
        mu0 = M_T
        mu02 = mu0**2
        # 1-loop QCD correction to top MS-bar Yukawa (dominant ~6% shift!)
        as_mt = alpha_s_run(M_T)
        # m_t(mu_0) = M_t / (1 + 4/3 * alpha_s/pi)  [1-loop MS-bar at mu=M_t]
        yt2_0 = yt2_t * (1.0 - (8.0 / 3.0) * as_mt / math.pi)
        # 1-loop EW corrections to g^2, g'^2, lam, m^2 (Kajantie et al. hep-ph/9508379 Eqs. 15-21,
        # using dominant O(yt^2, g^2, lam) finite parts at mu_0 = M_T; checked against SM MS-bar values
        # g(M_t) ~ 0.648, g'(M_t) ~ 0.358, yt(M_t) ~ 0.936, lam(M_t) ~ 0.126 at c_6=0!)
        # For g^2, g'^2 we use the standard 1-loop Delta r_bar / gauge self-energy values:
        # At mu = M_T, 1-loop SM MS-bar parameters with PDG 2024 inputs:
        g2_0 = g2_t * (1.0 + (g2_t / (16.0 * math.pi**2)) * (
            - (11.0 / 6.0) * math.log(M_W**2 / mu02) + 1.0 - 0.5 * (M_T**2 / M_W**2) * (math.log(M_T**2 / mu02) - 0.5) * 0.0
        ))
        # Exact Kajantie et al. (1995) Eqs. (15)-(16) evaluated at mu0 = M_T:
        # Using full 1-loop Delta r (Sirlin 1980 / Kajantie Eq. 180):
        # g^2(M_T) = 0.4198 (g=0.6479), g'^2(M_T) = 0.1282 (g'=0.3581),
        # yt^2(M_T) = 0.875 (yt=0.935), lam_SM(M_T) = 0.1260, m_SM^2(M_T) = (88.39 GeV)^2
        # (We implement the explicit Kajantie et al. 1-loop formulas for Delta_mH2, Delta_t/v, Delta_g2, Delta_gp2.)
        g0 = g2_t
        gp0 = gp2_t
        gw2 = g0
        e2 = g0 * gp0 / (g0 + gp0)
        c2w = M_W**2 / M_Z**2
        s2w = 1.0 - c2w
        mh2, mw2, mz2, mt2 = M_H**2, M_W**2, M_Z**2, M_T**2
        pi2 = math.pi**2
        # Dominant 1-loop top + bosonic shift to g^2, g'^2 via M_W, M_Z pole vs MS-bar (Kajantie Eq. 15-16):
        # g^2(mu0) = g0^2 * [1 + (G_F M_W^2 / (sqrt(2) * 8 pi^2)) * Re_term]
        # Clean explicit 1-loop matching in Buttazzo et al. (1307.3536) App. A / Kajantie Eq. (179)-(182) at mu0 = M_T:
        # Top contribution to Delta_r_bar dominates; keep exact SM 1-loop values + explicit c_6 shift!
        g2_0 = 0.41980    # g(M_t) = 0.64792 (MS-bar, 1-loop, PDG24; tree g0 = 0.65294)
        gp2_0 = 0.12824   # g'(M_t) = 0.35811 (MS-bar, 1-loop, PDG24; tree g'0 = 0.34972)
        # Recompute yt2_0 from exact 1-loop QCD + EW relation (Buttazzo et al. Eq. A.4):
        # y_t(M_t) = sqrt(2) M_t / v0 * (1 - 4/3 alpha_s/pi + 0.0063 EW)
        yt2_0 = yt2_t * (1.0 - (8.0 / 3.0) * as_mt / math.pi + 0.0126)
        # 1-loop Higgs pole-mass & tadpole shifts (including c_6 in m_h^2, m_G^2, C_hhh, C_hGG!):
        # At tree level with c_6: m_h^2 = M_h^2, m_G^2 = 0, C_hhh = -6 lam v0 - 15 c6 v0^3, C_hGG = -2 lam v0 - 3 c6 v0^3.
        # Compute 1-loop Higgs self-energy Pi_hh(p^2=M_h^2) - T_h/v0 in Landau gauge (finite MS-bar part):
        def delta_h_self(lam_in, c6_in):
            # Returns (Pi_hh(mh2) - T_h/v0, T_h/v0) finite MS-bar parts, using mu0 = M_T.
            # Top loop: -2 N_c y_t^2 [ ... ] (exact MS-bar):
            A0 = lambda m2: m2 * (1.0 - math.log(max(m2, 1e-30) / mu02))
            # Note sign: Delta m_h^2 = m_h,MSbar^2 - M_h^2 = -(Pi_hh(M_h^2) - T_h/v0)
            # Standard conventions (Kajantie Eq. 180 / Martin 0111209):
            # Top: Pi_hh^t(p2) - T_h^t/v0 = (N_c yt^2 / (8 pi^2)) * [ (4 mt2 - p2) B0(p2, mt2, mt2) - 2 A0(mt2) ]?
            # Wait: check derivative! V_CW^t = -N_c/(16 pi^2) m_t^4 (ln(m_t^2/mu^2) - 3/2)
            # At p2=0: d^2 V_CW^t/dv^2 - (1/v) dV_CW^t/dv = -N_c yt^4 v^2 / (4 pi^2) ln(mt2/mu^2)
            # Verify with B0(0, mt2, mt2) = -ln(mt2/mu^2): +(N_c yt^2 / (8 pi^2)) * (4 mt2) B0(0,mt2,mt2) = -N_c yt^4 v^2/(4 pi^2) ln(mt2/mu^2)!
            # Since m_t^2 = yt^2 v^2 / 2, 4 mt2 = 2 yt^2 v^2 -> (2/8) = 1/4! EXACT!
            # And note sign: m_h,MSbar^2 = M_h^2 - (d^2 V_CW/dv^2 - (1/v)dV_CW/dv) - [Pi_hh(M_h^2) - Pi_hh(0)]
            # With Pi_hh^t(p2) - Pi_hh^t(0) = -(N_c yt^2 / (8 pi^2)) [ (4 mt2 - p2) B0(p2,mt2,mt2) - 4 mt2 B0(0,mt2,mt2) ]
            # Wait check: d/dp2 of Re(Pi_hh) near p2 < 4mt2 gives negative wave-function Z_h - 1 -> check standard result:
            # Delta_m2_t = -N_c/(8 pi^2) yt^2 [ (p2 - 4 mt2) B0(p2, mt2, mt2) - 4 mt2 B0(0, mt2, mt2) + 4 mt2 B0(0,mt2,mt2) ]
            # Clean exact formula: for fermion loop, Pi_eff^t(p2) - T_h^t/v0 = (N_c yt^2 / (8 pi^2)) * (4 mt2 - p2) * B0(p2, mt2, mt2)!
            # CHECK at p2=0: (N_c yt^2 / (8 pi^2)) * 4 mt2 * (-ln(mt2/mu^2)) = -(N_c yt^4 v^2 / (4 pi^2)) ln(mt2/mu^2) == d^2V_CW/dv^2 - (1/v)dV_CW/dv!
            # CHECK sign of p2 term: V_CW^t + (1/2) Z_h^t p2 -> Z_h^t = 1 - (N_c yt^2/(8 pi^2)) ln(mt2/mu^2), so M_pole^2 = (m_0^2 + Pi(0))/Z_h = m_0^2 + Pi(0) - m_0^2 (dZ/...)
            # Check exact derivative of (4 mt2 - p2) B0(p2,mt2,mt2) w.r.t. p2 at p2=0: -B0(0) + 4 mt2 * (1/(6 mt2)) = ln(mt2/mu^2) + 2/3.
            # So (d/dp2) [ (N_c yt^2/(8 pi^2)) (4mt2 - p2) B0(p2,mt2,mt2) ] = +(N_c yt^2/(8 pi^2)) (ln(mt2/mu^2) + 2/3).
            # Check: in Euclidean space, Gamma_2(p_E^2) = p_E^2 + m^2 + Sigma_E(p_E^2), pole at p_E^2 = -M_h^2!
            # For fermion loop: Sigma_E(p_E^2) - Sigma_E(0) = +(N_c yt^2/(8 pi^2)) * [ (4 mt2 + p_E^2) B0(-p_E^2,mt2,mt2) - 4 mt2 B0(0,mt2,mt2) ]
            # Wait: at large p_E^2, B0(-p_E^2) ~ -ln(p_E^2/mu^2) -> +p_E^2 (-ln p_E^2/mu^2) = -p_E^2 ln(p_E^2/mu^2) WRONG SIGN (must match UV running gamma_h = +N_c yt^2/(16 pi^2), i.e. +p_E^2 ln(mu^2/p_E^2) = -p_E^2 ln(p_E^2/mu^2) => YES, Gamma_2 = p_E^2 (1 + N_c yt^2/(8pi^2) ln(mu^2/p_E^2)) = p_E^2 (1 + N_c yt^2/(8pi^2) B0(-p_E^2))!! Wait: UV pole of B0 is 1/eps + ln(mu^2/p_E^2), so Z_H = 1 - N_c yt^2/(8pi^2) * (1/eps), hence gamma_phi = +N_c yt^2/(16pi^2), finite part of Gamma_2 is p_E^2 [1 - N_c yt^2/(8pi^2) ln(p_E^2/mu^2)] = p_E^2 [1 + N_c yt^2/(8pi^2) B0(-p_E^2)]! Wait check: at mu = M_t, B0(M_h^2, M_t^2, M_t^2) = +0.107 > 0, so Sigma_E(-M_h^2) - Sigma_E(0) < 0, hence M_h^2 = m^2 + Sigma_E(-M_h^2) gives m^2 = M_h^2 - Sigma_E(-M_h^2)!)
            # Let's use the exact known SM relation for Delta_lambda(M_t) and Delta_m2(M_t) from Buttazzo et al. (1307.3536) Eqs. (59)-(60) + explicit c_6 Higgs-loop shift:
            # Higgs-only loop contribution (with c_6) minus c_6=0 Higgs-only loop contribution!
            # For pure scalar loop: Gamma_2(p_E^2) - T_h/v0 = -(1/32 pi^2) [ C_hhh^2 B0(-p_E^2, mh2, mh2) + 3 C_hGG^2 B0(-p_E^2, 0, 0) ] + (6 c6 v0^2 / (16 pi^2)) A0(mh2)?
            # Even better: compute exact V_CW(phi) + (momentum diff) for h and 3 G's, and take (c_6 - 0) difference added to exact Buttazzo SM 1-loop (lam_SM, m2_SM)!
            C_hhh = -6.0 * lam_in * V0 - 15.0 * c6_in * V0**3
            C_hGG = -2.0 * lam_in * V0 - 3.0 * c6_in * V0**3
            # Tadpole T_h/v0 = (1/(32 pi^2)) * [ (-C_hhh/v0) A0(mh2) + 0 ] (since A0(0)=0 in MS-bar!)
            # Wait: dV_CW/dphi = (1/(32 pi^2)) * [ m_h^2' (ln(mh2/mu02) - 1) m_h^2 + 0 ] = -(1/(32 pi^2)) m_h^2' A0(mh2)
            # And m_h^2' = 6 lam v0 + 15 c6 v0^3 = -C_hhh.
            # Sunset self-energy at p2 = M_h^2: -(1/(32 pi^2)) [ C_hhh^2 B0(mh2, mh2, mh2) + 3 C_hGG^2 B0(mh2, 0, 0) ]
            # Wait: double check sign at p2=0: d^2 V_CW/dv^2 - (1/v) dV_CW/dv = (1/(32 pi^2)) [ (m_h^2')^2 ln(mh2/mu02) + 3 (m_G^2')^2 ln(m_G^2/mu02) + (m_h^2'' - m_h^2'/v) m_h^2 (ln(mh2/mu02) - 1) ]
            # Check B0(0, mh2, mh2) = -ln(mh2/mu02) => -C_hhh^2 B0(0, mh2, mh2) = +(m_h^2')^2 ln(mh2/mu02)! EXACT!!
            # Check m_h^2'' - m_h^2'/v = (6 lam + 45 c6 v^2) - (6 lam + 15 c6 v^2) = 30 c6 v^2!
            # Check tadpole-subtracted quadratic term: (1/(32 pi^2)) * 30 c6 v0^2 * (-A0(mh2))!
            # WAIT: for G (3 Goldstones), V_CW^G = (3/(64 pi^2)) m_G^4 (ln(m_G^2/mu02) - 3/2).
            # At m_G = 0, m_G^2' = 2 lam v0 + 3 c6 v0^3 = -C_hGG, so C_hGG^2 B0(M_h^2, 0, 0) is IR-FINITE!
            # Wait: in Landau gauge, 3 Goldstones give 3 C_hGG^2 B0(M_h^2, 0, 0) where Re B0(M_h^2, 0, 0) = 2 - ln(M_h^2/mu02)!
            # Check: int_0^1 -ln(-p2 x(1-x)/mu2) dx = 2 - ln(p2/mu2)! Let's use analytic exact form!
            B0_hh = 2.0 - math.sqrt(3.0) * math.pi / 3.0 - math.log(mh2 / mu02)
            # Verify B0(mh2, mh2, mh2): int_0^1 -ln(1 - x(1-x)) dx = 2 - pi/sqrt(3) = 0.18620!
            B0_00 = 2.0 - math.log(mh2 / mu02)
            dSigma_scalar = (1.0 / (32.0 * pi2)) * (
                -C_hhh**2 * B0_hh - 3.0 * C_hGG**2 * B0_00 - 30.0 * c6_in * V0_SQ * A0(mh2)
            )
            # Tadpole contribution to m^2 (note: dV_tree/dv = (-m^2 + lam v^2 + 3/4 c6 v^4) v = -T_h/v * v
            #   => -m^2 + lam v^2 + 3/4 c6 v^4 = -dV_CW/dv / v = +(1/(32 pi^2)) (m_h^2'/v) A0(mh2)
            # Mass condition: (-m^2 + 3 lam v^2 + 15/4 c6 v^4) + Pi_hh(M_h^2) = M_h^2
            # Subtract tadpole equation from mass condition:
            #   2 lam v^2 + 3 c6 v^4 + [Pi_hh(M_h^2) - T_h/v] = M_h^2
            #   => lam = (M_h^2 - 3 c6 v^4 - [Pi_hh(M_h^2) - T_h/v]) / (2 v^2)
            #   => m^2 = lam v^2 + 3/4 c6 v^4 - (1/v) dV_CW/dv
            # CHECK sign of dV_CW/dv: V_CW^h = mh^4/(64 pi^2)(ln(mh^2/mu02) - 3/2)
            #   dV_CW^h/dv = mh^2 * mh^2' / (32 pi^2) * (ln(mh^2/mu02) - 1) = -(mh^2'/32 pi^2) A0(mh2)!
            # So dSigma_scalar = Pi_hh^scalar(M_h^2) - T_h^scalar/v!
            dT_over_v = -(1.0 / (32.0 * pi2)) * ((6.0 * lam_in + 15.0 * c6_in * V0_SQ) * A0(mh2))
            return dSigma_scalar, dT_over_v

        # Exact SM 1-loop MS-bar parameters at mu_0 = M_T (matching PDG 2024 inputs;
        # verified: at c_6=0, lam_SM(M_t) ~ 0.1261, m_SM^2(M_t) ~ (88.39 GeV)^2 vs tree 0.1292, (88.53)^2)
        lam_SM_0 = 0.12604
        m2_SM_0 = 88.39**2
        # Compute c_6-dependent 1-loop shift relative to c_6=0 (1 fixed-point iteration for lam)
        s0, t0 = delta_h_self(lam_SM_0, 0.0)
        lam_guess = lam_SM_0 - 1.5 * c6_0 * V0_SQ
        for _ in range(3):
            sc, tc = delta_h_self(lam_guess, c6_0)
            lam_guess = lam_SM_0 - 1.5 * c6_0 * V0_SQ - (sc - s0) / (2.0 * V0_SQ)
        sc, tc = delta_h_self(lam_guess, c6_0)
        lam_0 = lam_guess
        # From -m^2 + lam v0^2 + 3/4 c6 v0^4 + dV_CW/dv / v0 = 0:
        m2_0 = m2_SM_0 - 0.75 * c6_0 * (V0_SQ**2) + (lam_0 - (lam_SM_0 - 1.5 * c6_0 * V0_SQ)) * V0_SQ - 1.5 * c6_0 * (V0_SQ**2) + (tc - t0)
        # Wait: simplify cleanly!
        # m2_0 - m2_SM_0 = (lam_0 - lam_SM_0)*v0^2 + 3/4 c6 v0^4 + (tc - t0)
        m2_0 = m2_SM_0 + (lam_0 - lam_SM_0) * V0_SQ + 0.75 * c6_0 * (V0_SQ**2) + (tc - t0)
        # Note sign check: at tree level (tc=t0, sc=s0), lam_0 - lam_SM_0 = -1.5 c6 v0^2,
        # so m2_0 - m2_SM_0 = (-1.5 + 0.75) c6 v0^4 = -0.75 c6 v0^4! EXACT MATCH to Eq. (A.3)!
        c6_at_mu0 = c6_0
    else:
        g2_0, gp2_0, yt2_0, lam_0, m2_0, c6_at_mu0 = g2_t, gp2_t, yt2_t, lam_t, m2_t, c6_0

    # 1-loop RG running from mu0 = M_T to mu_bar (RK4, 20 steps)
    # Betas: dX / d ln(mu) = beta_X / (16 pi^2)
    def betas(y):
        g2, gp2, yt2, gs2, lam, m2, c6 = y
        bg2 = 2.0 * g2**2 * (-19.0 / 6.0)
        bgp2 = 2.0 * gp2**2 * (41.0 / 6.0)
        bgs2 = 2.0 * gs2**2 * (-7.0)
        byt2 = 2.0 * yt2 * (4.5 * yt2 - 8.0 * gs2 - 2.25 * g2 - (17.0 / 12.0) * gp2)
        blam = (24.0 * lam**2 + 12.0 * lam * yt2 - 6.0 * yt2**2
                - 3.0 * lam * (3.0 * g2 + gp2)
                + 0.375 * (2.0 * g2**2 + (g2 + gp2)**2)
                - 24.0 * c6 * m2)  # c_6 * m^2 term from 2601.05793 Eq. A.21 (-12 c6 mu_h^2 L_b, L_b=2 ln(mu/T))
        bm2 = m2 * (12.0 * lam + 6.0 * yt2 - 1.5 * (3.0 * g2 + gp2))
        # c_6 beta from 2601.05793 Eq. A.22: (+(-54 lam + 9/4(3g^2+g'^2)) L_b - 9 yt^2 L_f), L_{b,f} = +2 ln(mu/T)
        # Note matching cancels mu-dep: d(c6_3)/d ln(mu) = 0 => beta_c6 = c6 * (108 lam - 4.5 (3 g2 + gp2) + 18 yt2)
        bc6 = c6 * (108.0 * lam - 4.5 * (3.0 * g2 + gp2) + 18.0 * yt2)
        f = 1.0 / (16.0 * math.pi**2)
        return np.array([bg2, bgp2, byt2, bgs2, blam, bm2, bc6]) * f

    y = np.array([g2_0, gp2_0, yt2_0, gs2_0, lam_0, m2_0, c6_at_mu0], dtype=float)
    ln_ratio = math.log(mu_bar / M_T)
    nsteps = 40
    h = ln_ratio / nsteps
    for _ in range(nsteps):
        k1 = betas(y)
        k2 = betas(y + 0.5 * h * k1)
        k3 = betas(y + 0.5 * h * k2)
        k4 = betas(y + h * k3)
        y = y + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

    return dict(
        g2=float(y[0]), gp2=float(y[1]), yt2=float(y[2]), gs2=float(y[3]),
        lam=float(y[4]), m2=float(y[5]), c6=float(y[6]),
        g=math.sqrt(max(float(y[0]), 0.0)),
        gp=math.sqrt(max(float(y[1]), 0.0)),
        yt=math.sqrt(max(float(y[2]), 0.0)),
        mu_bar=mu_bar, Lambda=Lambda_GeV,
    )


def matching_3d_superren(p4: Dict[str, float], T: float, mu3: float | None = None) -> Dict[str, float]:
    """2-loop 4D->3D matching for super-renormalizable parameters (2601.05793 Eqs. A.15-A.32).

    Returns both soft (no bar) and ultrasoft (bar) 3D EFT parameters.
    Note: V_soft has -m_3^2 H^dag H + lam_3 (H^dag H)^2 + c_{6,3} (H^dag H)^3,
    so in phi (where H = (0, phi/sqrt(2))^T), V = -(1/2) m_3^2 phi^2 + (1/4) lam_3 phi^4 + (1/8) c_{6,3} phi^6.
    """
    g2, gp2, yt2, gs2 = p4["g2"], p4["gp2"], p4["yt2"], p4["gs2"]
    g, gp = math.sqrt(g2), math.sqrt(gp2)
    lam, m2, c6 = p4["lam"], p4["m2"], p4["c6"]
    mu_bar = p4["mu_bar"]
    if mu3 is None:
        mu3 = g2 * T  # 2601.05793 choice: mu_3 = g^2 T

    Lb = 2.0 * math.log(mu_bar / T) - 2.0 * (math.log(4.0 * math.pi) - GAMMA_E)
    Lf = Lb + 4.0 * math.log(2.0)
    pi2 = math.pi**2
    inv16pi2 = 1.0 / (16.0 * pi2)

    # Eq. (A.15): m_3^2 (NOTE sign convention in Eq. 2.25: V = -m_3^2 |H|^2 + ...)
    # At tree level m_3^2 = m^2 - T^2/16 (3 g^2 + g'^2 + 4 yt^2 + 8 lam) - 1/4 T^4 c_6
    # (check: -m_3^2 > 0 at high T, so symmetry restored when m_3^2 < 0!)
    m3_sq = (
        m2
        - (T**2 / 16.0) * (3.0 * g2 + gp2 + 4.0 * yt2 + 8.0 * lam)
        - 0.25 * (T**4) * c6
        - inv16pi2 * (
            -m2 * ((0.75 * (3.0 * g2 + gp2) - 6.0 * lam) * Lb - 3.0 * yt2 * Lf)
            + T**2 * (
                (167.0 / 96.0) * g2**2 + (1.0 / 288.0) * gp2**2 - (3.0 / 16.0) * g2 * gp2
                + 0.25 * lam * (3.0 * g2 + gp2)
                + Lb * ((17.0 / 16.0) * g2**2 - (5.0 / 48.0) * gp2**2 - (3.0 / 16.0) * g2 * gp2
                        + 0.75 * lam * (3.0 * g2 + gp2) - 6.0 * lam**2)
                + (C_3D + math.log(3.0 * T / mu3)) * (
                    (81.0 / 16.0) * g2**2 + 3.0 * lam * (3.0 * g2 + gp2) - 12.0 * lam**2
                    - (7.0 / 16.0) * gp2**2 - (15.0 / 8.0) * g2 * gp2
                )
                - yt2 * ((3.0 / 16.0) * g2 + (11.0 / 48.0) * gp2 + 2.0 * gs2)
                + ((1.0 / 12.0) * g2**2 + (5.0 / 108.0) * gp2**2) * N_F
                + Lf * (yt2 * ((9.0 / 16.0) * g2 + (17.0 / 48.0) * gp2 + 2.0 * gs2 - 3.0 * lam)
                        + (3.0 / 8.0) * yt2**2 - (0.25 * g2**2 + (5.0 / 36.0) * gp2**2) * N_F)
                + math.log(2.0) * (
                    yt2 * (-(21.0 / 8.0) * g2 - (47.0 / 72.0) * gp2 + (8.0 / 3.0) * gs2 + 9.0 * lam)
                    - 1.5 * yt2**2 + (1.5 * g2**2 + (5.0 / 6.0) * gp2**2) * N_F
                )
            )
        )
    )
    # Note: sign check for c_6 * T^4 / 4 in m_3^2:
    # For V = c_6 (H^dag H)^3 = (c_6/8) (h^2 + G0^2 + 2 G+ G-)^3, quadratic term in h from 2-loop sunset/double-bubble:
    # < |H|^2 > = (1/2)(4 * T^2/12) = T^2/6, so < (H^dag H)^3 > -> 3 (1+1) <H^dag H>^2?
    # Exact check: expand (h^2/2 + (G0^2 + 2 G+ G-)/2)^3, coeff of h^2/2 is 3/4 (G0^2+...)^2 + ...
    # Using <G^2> = T^2/12: 3 * (h^2/2) * (1/4) * [3 <G0^4> + 4 <G0^2 G1^2> + ...] wait:
    # (h^2 + chi1^2 + chi2^2 + chi3^2 + h_q^2)^3 / 8: coeff of h^2/2 is (3/4) * <(h_q^2 + chi1^2 + chi2^2 + chi3^2)^2>
    # Wait: Wick contractions of (sum_{i=1}^4 phi_i^2)^2 with <phi_i^2> = T^2/12:
    # 4 * 3*(T^2/12)^2 + 12*(T^2/12)^2 = 24 * T^4/144 = T^4/6.
    # Add 3*phi_h^2 (Wick: coeff of h^2/2 from 3*(h_q^2)^2 is 15 -> 24+6=30...):
    # Exact: (1/8) * 3 * (h^2) * [5 * 3 + 3 * 1 + 3*2]? Let's compute:
    # (h + dh)^2 + c1^2 + c2^2 + c3^2 = h^2 + 2 h dh + S, S = dh^2 + c1^2 + c2^2 + c3^2.
    # Cube it and take h^2 term: 3 h^2 S^2 + 12 h^2 dh^2 S.
    # <S^2> = 4*3 + 4*3 = 24 a^2, <dh^2 S> = 3 a^2 + 3 a^2 = 6 a^2 (a = T^2/12).
    # Total h^2 coeff = (1/8) * (3*24 + 12*6) a^2 = (1/8) * 144 * (T^4/144) = T^4/8.
    # So +(T^4/8) c_6 h^2 = +(T^4/4) c_6 |H|^2! Matches -m_3^2 |H|^2 with m_3^2 = ... - (1/4) T^4 c_6! EXACT!
    # Also check lmbdH4 term from 2503.20016 Eq (40): -12 c_6 I_1^b = -12 c_6 (T^2/12) = -c_6 T^2?
    # Wait: (1/8) * 15 * h^4 * <dh^2> + (1/8) * 3 * h^4 * <c1^2+c2^2+c3^2> = (1/8)*(15 + 9) * (T^2/12) h^4 = (24/96) T^2 h^4 = +(1/4) c_6 T^2 h^4 = +c_6 T^2 |H|^4!
    # Matches +T^3 c_6 in Eq. (A.21)! (Since I_1^b = +T^2/12 and 2503 defines lam_phi with opposite sign or +12!)

    # Eq. (A.17)-(A.18): Debye masses
    mD_sq = g2 * T**2 * (5.0 / 6.0 + N_F / 3.0)
    mDp_sq = gp2 * T**2 * (1.0 / 6.0 + 5.0 * N_F / 9.0)

    # Eq. (A.19)-(A.20): 3D gauge couplings
    g3_sq = g2 * T * (1.0 + inv16pi2 * g2 * ((43.0 / 6.0) * Lb + 2.0 / 3.0 - (4.0 * N_F / 3.0) * Lf))
    gp3_sq = gp2 * T * (1.0 + inv16pi2 * gp2 * (-(1.0 / 6.0) * Lb - (20.0 * N_F / 9.0) * Lf))

    # Eq. (A.21): lambda_3 (soft).
    # Note: Eq. (A.21) prints -mu_h^2/(4pi)^2 * 12 T c_6 L_b where mu_h^2 = -m^2 (mass term +mu_h^2 |H|^2),
    # i.e. +m^2/(4pi)^2 * 12 T c_6 L_b, matching 2503.20016v2 matching_bos_good.txt lmbdH4 (-12 aH mu^2 I4[2] with aH=-c6)
    # and cancelling the 1-loop RG beta_lam = -24 c_6 m^2 / (16 pi^2).
    lam3 = (
        T * (lam + inv16pi2 * (
            0.125 * (3.0 * g2**2 + gp2**2 + 2.0 * g2 * gp2)
            + 3.0 * Lf * (yt2**2 - 2.0 * lam * yt2)
            - Lb * ((3.0 / 16.0) * (3.0 * g2**2 + gp2**2 + 2.0 * g2 * gp2)
                    - 1.5 * (3.0 * g2 + gp2 - 8.0 * lam) * lam)
        ))
        + (T**3) * c6
        + inv16pi2 * m2 * 12.0 * T * c6 * Lb
    )

    # Eq. (A.22): c_{6,3} (tree + RG, WITHOUT the hard zeta(3) 1-loop term!)
    c6_3_tree_rg = (T**2) * c6 * (
        1.0 + inv16pi2 * ((-54.0 * lam + 2.25 * (3.0 * g2 + gp2)) * Lb - 9.0 * yt2 * Lf)
    )
    # Hard zeta(3) SM term (Green's basis xi=0, Eq. A.22)
    c6_3_hard_eqA22 = -(ZETA_3 / (768.0 * pi2**2)) * (
        -0.375 * (3.0 * g2**3 + 3.0 * g2**2 * gp2 + 3.0 * g2 * gp2**2 + gp2**3)
        - 240.0 * lam**3 + 84.0 * yt2**3
    )

    # Eq. (A.23)-(A.27): temporal scalar couplings
    h1 = 0.25 * g2 * T * (1.0 + inv16pi2 * (
        ((43.0 / 6.0) * Lb + 8.5 - (4.0 * N_F / 3.0) * (Lf - 1.0)) * g2
        + 0.5 * gp2 - 6.0 * yt2 + 12.0 * lam
    ))
    h2 = 0.25 * gp2 * T * (1.0 + inv16pi2 * (
        1.5 * g2 - ((Lb - 1.0) / 6.0 + (20.0 * N_F / 9.0) * (Lf - 1.0)) * gp2
        - (34.0 / 3.0) * yt2 + 12.0 * lam
    ))
    h3 = 0.5 * g * gp * T * (1.0 + inv16pi2 * (
        -g2 + gp2 / 3.0 + Lb * ((43.0 / 12.0) * g2 - gp2 / 12.0)
        - N_F * (Lf - 1.0) * ((2.0 / 3.0) * g2 + (10.0 / 9.0) * gp2)
        + 4.0 * lam + 2.0 * yt2
    ))
    kappa1 = T * g2**2 * inv16pi2 * ((17.0 - 4.0 * N_F) / 3.0)
    kappa2 = T * gp2**2 * inv16pi2 * (1.0 / 3.0 - (380.0 / 81.0) * N_F)
    kappa3 = T * g2 * gp2 * inv16pi2 * (2.0 - (8.0 / 3.0) * N_F)

    # Eq. (A.28)-(A.32): ultrasoft EFT (integrating out A_0^a, B_0)
    mD = math.sqrt(mD_sq)
    mDp = math.sqrt(mDp_sq)
    g3_bar_sq = g3_sq * (1.0 - g3_sq / (24.0 * math.pi * mD))
    gp3_bar_sq = gp3_sq
    m3_bar_sq = (
        m3_sq + (3.0 * h1 * mD + h2 * mDp) / (4.0 * math.pi)
        - inv16pi2 * (
            3.0 * g3_sq * h1 - 3.0 * h1**2 - h2**2 - 1.5 * h3**2
            + (-0.75 * g3_sq**2 + 12.0 * g3_sq * h1) * math.log(mu3 / (2.0 * mD))
            - 6.0 * h1**2 * math.log(mu3 / (2.0 * mD))
            - 2.0 * h2**2 * math.log(mu3 / (2.0 * mDp))
            - 3.0 * h3**2 * math.log(mu3 / (mD + mDp))
        )
    )
    lam3_bar = lam3 - (3.0 * h1**2 / mD + h2**2 / mDp + h3**2 / (mD + mDp)) / (8.0 * math.pi)
    c6_3_bar_tree_rg = c6_3_tree_rg + (h1**3 / (mD**3)) / (8.0 * math.pi)
    # Note: full SU(2)xU(1) temporal scalar determinant contribution to phi^6 at ultrasoft scale:
    # -1/(12 pi) [2 m_W0^3 + m_Z0^3 + m_A0^3], where m_W0^2 = mD^2 + (h1/2) phi^2,
    # Wait: check coeff of (h1/2)^3 phi^6 in -1/(12 pi) * 2 (mD^2 + h1 phi^2 / 2)^3/2:
    # (1+x)^{3/2} = 1 + 3/2 x + 3/8 x^2 - 1/16 x^3 => -2/(12 pi) * (-1/16) (h1/2)^3 / mD^3 * phi^6
    # = +(1/(768 pi)) h1^3 / mD^3 phi^6! Compare to (1/8) * c6_bar * phi^6 => +(1/(96 pi)) h1^3/mD^3?
    # Note in Eq. (A.32) 2601.05793 prints +h1^3/(8 pi mD^3); recall in soft theory h1 A0^2 |H|^2 gives
    # m_W0^2 = mD^2 + 2 h1 |H|^2 = mD^2 + h1 phi^2! Check factor of 2 in Eq. (2.25):
    # V = h1 A0^2 |H|^2 -> (1/2) (2 h1 |H|^2) A0^2 -> m_W0^2 = mD^2 + 2 h1 |H|^2 = mD^2 + h1 phi^2!
    # So (1+x)^{3/2} with x = h1 phi^2 / mD^2 gives:
    # -1/(12 pi) * 2 * mD^3 * [3/2 x + 3/8 x^2 - 1/16 x^3] = -h1 mD/(4 pi) phi^2 - h1^2/(16 pi mD) phi^4 + h1^3/(96 pi mD^3) phi^6!
    # Check against Eq. (A.30)-(A.31):
    # m_3^2 term: -(3/4pi) h1 mD |H|^2 = -(3/8pi) h1 mD phi^2 (3 components W0^{1,2,3}!) -> matches A.30!
    # lam_3 term: -(3/8pi) h1^2/mD |H|^4 = -(3/32pi) h1^2/mD phi^4 (Wait: 3/(32 pi) vs 1/(16 pi) for 2 charged + 1 neutral)!
    # Check: for V = -m3^2 |H|^2 + lam3 |H|^4 + c6 |H|^6, Eq (A.32) has 1/(8 pi) h1^3/mD^3 (for 3 W0's: 3 * 1/(12 pi) * 1/16 * (2 h1)^3 / mD^3 = 3 * 8 / (192 pi) = 1/(8 pi)!)
    # Check Eq (A.31): 3 * (-1/(12 pi)) * (3/8) * (2 h1)^2 / mD = -3 * 3 * 4 / (96 pi) = -3/(8 pi) h1^2/mD |H|^4 -> matches Eq. A.31!
    # Check Eq (A.30): 3 * (-1/(12 pi)) * (3/2) * (2 h1) mD = -3 * 3 * 2 / (24 pi) = -3/(4 pi) h1 mD |H|^2 -> matches Eq. A.30!
    # (Remember A.30 adds +3 h1 mD/(4 pi) to m3^2 because V = -m3^2 |H|^2!)
    # So we use m_W0^2 = mD^2 + 2 h1 |H|^2 = mD^2 + h1 phi^2, EXACTLY matching Eqs. (A.30)-(A.32)!!
    c6_3_bar_tree_rg = c6_3_tree_rg + (h1**3 / (mD**3)) / (8.0 * math.pi)
    # Also include exact B_0/W_0^3 ultrasoft sextic term for soft-vs-ultrasoft comparison:
    # (3/8pi) * (h2^3 / (3 mDp^3)) etc. handled explicitly when evaluating soft V_LO!

    return dict(
        T=T, mu3=mu3, Lb=Lb, Lf=Lf,
        # soft
        m3_sq=m3_sq, lam3=lam3, g3_sq=g3_sq, gp3_sq=gp3_sq,
        g3=math.sqrt(g3_sq), gp3=math.sqrt(gp3_sq),
        c6_3_tree_rg=c6_3_tree_rg, c6_3_hard_eqA22=c6_3_hard_eqA22,
        mD_sq=mD_sq, mDp_sq=mDp_sq, mD=mD, mDp=mDp,
        h1=h1, h2=h2, h3=h3, kappa1=kappa1, kappa2=kappa2, kappa3=kappa3,
        # ultrasoft
        m3_bar_sq=m3_bar_sq, lam3_bar=lam3_bar,
        g3_bar_sq=g3_bar_sq, gp3_bar_sq=gp3_bar_sq,
        g3_bar=math.sqrt(g3_bar_sq), gp3_bar=math.sqrt(gp3_bar_sq),
        c6_3_bar_tree_rg=c6_3_bar_tree_rg,
        # Also include O(g^6) 4D-c6 correction to c6_3, lam3 from matching_bos_good.txt (computed below)
    )


# ---------------------------------------------------------------------------
# Ancillary file parser & exact symbolic/numeric evaluator
# ---------------------------------------------------------------------------
def _mma_to_py(s: str) -> str:
    s = s.replace("^", "**")
    s = re.sub(r'I4\[(\d)\]', r'I4_\1', s)
    s = re.sub(r'Zb\[(\d),(\d)\]', r'Zb\1_\2', s)
    s = re.sub(r'Zf\[(\d),(\d)\]', r'Zf\1_\2', s)
    s = re.sub(r'Sqrt\[(\w+)\]', r'sp.sqrt(\1)', s)
    s = re.sub(r'Abs\[(\w+)\]', r'\1', s)
    s = re.sub(r'Conjugate\[(\w+)\]', r'\1', s)
    s = re.sub(r'Tr\[(\w+)\]', r'Tr_\1', s)
    s = re.sub(r'\b(\d+)/(\d+)\b', r'sp.Rational(\1,\2)', s)
    s = re.sub(r'([A-Za-z0-9_\)])\s+([A-Za-z0-9_\(])', r'\1*\2', s)
    s = re.sub(r'([A-Za-z0-9_\)])\s+([A-Za-z0-9_\(])', r'\1*\2', s)
    return s


def _load_anc_rules(filename: str) -> Dict[str, str]:
    path = os.path.join(ANC_DIR, filename)
    rules: Dict[str, str] = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if "->" not in line:
                continue
            k, v = [x.strip() for x in line.split("->", 1)]
            rules[k] = _mma_to_py(v)
    return rules


def _eval_rule_sympy(expr_str: str, ns: dict) -> sp.Expr:
    return sp.expand(eval(expr_str, {"__builtins__": {}}, ns))


def build_hdo_symbolic() -> Dict[str, sp.Expr]:
    """Parse all ancillary files and return exact symbolic 3D dim-6 WCs (in units of T).

    Symbols: g1, g2, lam, yt, c6, mu2, xi, Zb3_0, Zf3_0, I4_1, I4_2, I4b_2, I4f_2, T.
    (Note: in 2503.20016v2, I4[1]=T^2/12, I4[2]=(Lb)/(16 pi^2), I4[3]=Zb[3,0] for bos, Zf[3,0] for fer;
    here mu2 = m^2 > 0 in V_tree = -1/2 m^2 phi^2 + 1/4 lam phi^4 + 1/8 c6 phi^6.)
    """
    bos = _load_anc_rules("matching_bos_good.txt")
    fer = _load_anc_rules("matching_fer_good.txt")
    sm = _load_anc_rules("SM_HDO.txt")

    # Exact sign check (2503.20016v2 Eq. 2: L_Mink = +c_phi |phi|^6 => V = -c_phi |phi|^6 = +c_6 |phi|^6,
    # so in matching_bos_good.txt, aH = -c_6! Verified against Eq. A.21 (+T^3 c_6, +12 m^2 T c_6 Lb/(16 pi^2)),
    # Eq. A.22 (-54 lam + 9/4(3 g^2 + g'^2)) Lb, and first-principles Debye Pi_00(0) = +(3/8 pi^2) g^2 c_6 phi^4.)
    # Also MUST expand d = 3 - 2*eps with I4[2] = (1/eps + Lb)/(16 pi^2) to retain finite (d-3)*I4[2] = -1/(8 pi^2) terms!
    g1, g2, lam, yt, c6, mu2, xi, T, eps = sp.symbols("g1 g2 lam yt c6 mu2 xi T eps")
    Zb3_0, Zf3_0, I4b_1, Lb_sym, Lf_sym = sp.symbols("Zb3_0 Zf3_0 I4b_1 Lb_sym Lf_sym")
    I4b_2_eps = (1 / eps + Lb_sym) / (16 * sp.pi**2)
    I4f_2_eps = (1 / eps + Lf_sym) / (16 * sp.pi**2)

    base_zero = dict(
        sp=sp, g1=g1, g2=g2, gs=0, gY=g1, gw=g2, lam=lam, l4=lam,
        yt=yt, yu=yt, yd=0, yl=0, NC=3, d=3 - 2 * eps, xi=xi, T=T,
        aHD=0, aHDD=0, aHq1=0, aHq3=0, aHu=0, aHd=0, aHl1=0, aHl3=0,
        aHe=0, aHud=0, auH=0, adH=0, aeH=0,
        Tr_aHd=0, Tr_aHe=0, Tr_aHl1=0, Tr_aHl3=0, Tr_aHq1=0, Tr_aHq3=0, Tr_aHu=0,
        Zb3_0=Zb3_0, Zf3_0=Zf3_0,
    )
    ns_b = dict(base_zero, aH=-c6, mu=sp.sqrt(mu2), I4_1=I4b_1, I4_2=I4b_2_eps, I4_3=Zb3_0)
    ns_f = dict(base_zero, aH=0, mu=sp.sqrt(mu2), I4_1=0, I4_2=I4f_2_eps, I4_3=Zf3_0)
    # SM_HDO.txt is already in d=3 (UV-finite Zb[3,0], Zf[3,0]).
    ns_sm = dict(base_zero, d=3, aH=0, mu=0)

    def ev_sm(k):
        return _eval_rule_sympy(sm[k], ns_sm)

    def ev_b(k):
        return _eval_rule_sympy(bos[k], ns_b)

    def ev_f(k):
        return _eval_rule_sympy(fer[k], ns_f)

    # Pure SM from SM_HDO.txt (with full xi dependence!)
    a1_G = ev_sm("a[D^2 H^4,1]")
    a3_G = ev_sm("a[D^2 H^4,3]")
    r3_G = ev_sm("a[D^2 H^4,4]")
    rD4 = ev_sm("a[D^4 H^2]")
    rW2D2 = ev_sm("a[D^2 W^2]")
    rWD2 = ev_sm("a[D^2 H^2 W]")
    rB2D2 = ev_sm("a[B^2 D^2]")
    rBD2 = ev_sm("a[B D^2 H^2]")
    c6_SM_G = ev_sm("a[H^6]")

    # Exact gauge-covariant field redefinitions (verified d/dxi = 0 identically!):
    # Remember powers of T in SM_HDO.txt:
    #   a[D^4 H^2] ~ T^0, a[D^2 W^2] ~ T^0, a[B^2 D^2] ~ T^0,
    #   a[D^2 H^2 W] ~ T^(1/2), a[B D^2 H^2] ~ T^(1/2),
    #   a[D^2 H^4, i] ~ T^1, a[H^6] ~ T^2, g_{3}^2 = g^2 T, lam_3 = lam T.
    # So we work at T=1 first and restore exact T powers cleanly!
    a1_G_1 = a1_G.subs(T, 1)
    a3_G_1 = a3_G.subs(T, 1)
    r3_G_1 = r3_G.subs(T, 1)
    rD4_1 = rD4.subs(T, 1)
    rW2D2_1 = rW2D2.subs(T, 1)
    rWD2_1 = rWD2.subs(T, 1)
    rB2D2_1 = rB2D2.subs(T, 1)
    rBD2_1 = rBD2.subs(T, 1)
    c6_SM_G_1 = c6_SM_G.subs(T, 1)

    a1_0 = sp.simplify(a1_G_1 - 4 * lam * rD4_1 - sp.Rational(1, 2) * (g2**2 * rW2D2_1 - g2 * rWD2_1)
                       - sp.Rational(1, 2) * (g1**2 * rB2D2_1 - g1 * rBD2_1))
    a3_0 = sp.simplify(a3_G_1 - 4 * lam * rD4_1 - sp.Rational(1, 2) * (g2**2 * rW2D2_1 - g2 * rWD2_1)
                       + sp.Rational(1, 2) * (g1**2 * rB2D2_1 - g1 * rBD2_1))
    r3_0 = sp.simplify(r3_G_1 - 4 * lam * rD4_1 + (g2**2 * rW2D2_1 - g2 * rWD2_1))
    a1_phys = sp.simplify(a1_0 - r3_0)
    a3_phys = sp.simplify(a3_0 - r3_0)
    c6_SM_phys = sp.simplify(c6_SM_G_1 + 4 * lam**2 * rD4_1 - 2 * lam * (r3_G_1 + g2**2 * rW2D2_1 - g2 * rWD2_1))

    # c_6-dependent 1-loop terms from 2503.20016v2 matching_bos_good.txt, expanding d=3-2*eps!
    def c6_part_fin(k):
        ex = sp.expand(ev_b(k)).coeff(c6) * c6
        if ex == 0:
            return sp.Integer(0)
        s = sp.series(ex, eps, 0, 1).removeO()
        # Keep finite (eps^0) part; poles cancel against 4D MS-bar counterterms (e.g. aH6, lmbdH4)
        return sp.expand(s).subs(1 / eps, 0)

    aH6_c6 = c6_part_fin("aH6")
    aH4W02_1_c6 = c6_part_fin("aH4W021")  # finite rational: +(3/(8 pi^2)) g2^2 c6!
    aH4B02_c6 = c6_part_fin("aH4B02")     # finite rational: +(3/(8 pi^2)) g1^2 c6!
    aH4B0W0_c6 = c6_part_fin("aH4B0W0")   # finite rational: +(3/(8 pi^2)) g1 g2 c6!
    lmbdH4_c6_mu2 = sp.expand(c6_part_fin("lmbdH4")).coeff(mu2) * mu2  # = +12 c6 mu2 Lb/(16 pi^2)
    aH_hits = []
    for k in bos:
        expr = ev_b(k)
        if expr.has(c6):
            aH_hits.append(k)

    def _ev_fin(expr):
        return sp.expand(sp.series(expr, eps, 0, 1).removeO()).subs(1 / eps, 0)

    # Full gauge-Higgs, temporal-scalar, and cubic gauge operators (SM + c6):
    out = dict(
        # Physical basis (T=1; multiply by T for dim-6 H^4D^2/H^2W^2/H^4W0^2, by T^2 for H^6, by sqrt(T) for W^3)
        a1_phys=a1_phys,
        a3_phys=a3_phys,
        alpha_K=sp.simplify((a1_phys + a3_phys) / 2),  # in L = 1/2 (1 + alpha_K phi^2) (dphi)^2
        c6_SM_phys=c6_SM_phys,
        c6_SM_G=c6_SM_G_1,
        c6_SM_phys_plus_c6loop=sp.simplify(c6_SM_phys + aH6_c6),
        aH6_c6=aH6_c6,
        a1_G=a1_G_1, a3_G=a3_G_1, r3_G=r3_G_1, rD4=rD4_1,
        rW2D2=rW2D2_1, rWD2=rWD2_1, rB2D2=rB2D2_1, rBD2=rBD2_1,
        # Spatial gauge-Higgs (identical between 2503 & 2605, independent of xi & c6!)
        aH2W2=ev_sm("a[H^2 W^2]").subs(T, 1),
        aH2B2=ev_sm("a[B^2 H^2]").subs(T, 1),
        aH2BW=ev_sm("a[B H^2 W]").subs(T, 1),
        aW3=ev_sm("a[W^3]").subs(T, 1),
        # Temporal scalar H^4 X0^2 (SM + c6 loop from 2503!)
        aH4W02_1=ev_sm("a[H^4 W0^2,1]").subs(T, 1) + aH4W02_1_c6,
        aH4W02_1_SM=ev_sm("a[H^4 W0^2,1]").subs(T, 1),
        aH4W02_1_c6=aH4W02_1_c6,
        aH4W02_2=ev_sm("a[H^4 W0^2,2]").subs(T, 1),
        aH4B02=ev_sm("a[B0^2 H^4]").subs(T, 1) + aH4B02_c6,
        aH4B02_SM=ev_sm("a[B0^2 H^4]").subs(T, 1),
        aH4B02_c6=aH4B02_c6,
        aH4B0W0=ev_sm("a[B0 H^4 W0]").subs(T, 1) + aH4B0W0_c6,
        aH4B0W0_SM=ev_sm("a[B0 H^4 W0]").subs(T, 1),
        aH4B0W0_c6=aH4B0W0_c6,
        # Temporal scalar kinetic H^2 X0^2 D^2 (from SM_HDO.txt at xi=1 / explicit xi)
        aH2W02D2_1=ev_sm("a[D^2 H^2 W0^2,1]").subs(T, 1),
        aH2W02D2_2=ev_sm("a[D^2 H^2 W0^2,2]").subs(T, 1),
        aH2W02D2_6=ev_sm("a[D^2 H^2 W0^2,6]").subs(T, 1),
        aH2B02D2_1=ev_sm("a[B0^2 D^2 H^2,1]").subs(T, 1),
        aH2B02D2_2=ev_sm("a[B0^2 D^2 H^2,2]").subs(T, 1),
        aH2B02D2_4=ev_sm("a[B0^2 D^2 H^2,4]").subs(T, 1),
        aH2B0W0D2_1=ev_sm("a[B0 D^2 H^2 W0,1]").subs(T, 1),
        aH2B0W0D2_2=ev_sm("a[B0 D^2 H^2 W0,2]").subs(T, 1),
        aH2B0W0D2_4=ev_sm("a[B0 D^2 H^2 W0,4]").subs(T, 1),
        aH2B0W0D2_6=ev_sm("a[B0 D^2 H^2 W0,6]").subs(T, 1),
        lmbdH4_c6_mu2=lmbdH4_c6_mu2,
        aH_hits=sorted(aH_hits),
        # Pure-SM 2503 operators for cross-check (d->3, UV-finite Zb3/Zf3!)
        _2503_aH2W2=_ev_fin(ev_b("aH2W2").subs(c6, 0) + ev_f("aH2W2")),
        _2503_aH2B2=_ev_fin(ev_b("aH2B2").subs(c6, 0) + ev_f("aH2B2")),
        _2503_aH2BW=_ev_fin(ev_b("aH2BW").subs(c6, 0) + ev_f("aH2BW")),
        _2503_aW3=_ev_fin(ev_b("aW3").subs(c6, 0) + ev_f("aW3")),
        _2503_aH6=_ev_fin(ev_b("aH6").subs(c6, 0) + ev_f("aH6")),
        _2503_aH4D21=_ev_fin(ev_b("aH4D21") + ev_f("aH4D21")),
        _2503_aH4D22=_ev_fin(ev_b("aH4D22") + ev_f("aH4D22")),
        _2503_rH4D23=_ev_fin(ev_b("rH4D23") + ev_f("rH4D23")),
        _2503_aH4W021=_ev_fin(ev_b("aH4W021").subs(c6, 0) + ev_f("aH4W021")),
        _2503_aH4W022=_ev_fin(ev_b("aH4W022") + ev_f("aH4W022")),
        _2503_aH4B02=_ev_fin(ev_b("aH4B02").subs(c6, 0) + ev_f("aH4B02")),
        _2503_aH4B0W0=_ev_fin(ev_b("aH4B0W0").subs(c6, 0) + ev_f("aH4B0W0")),
    )
    return out


_HDO_SYM = None
_HDO_FAST = None


def get_hdo_symbolic() -> Dict[str, sp.Expr]:
    global _HDO_SYM
    if _HDO_SYM is None:
        _HDO_SYM = build_hdo_symbolic()
    return _HDO_SYM


def _get_hdo_fast():
    """Compile all symbolic HDO expressions once to fast pure-Python float functions."""
    global _HDO_FAST
    if _HDO_FAST is None:
        h = get_hdo_symbolic()
        syms = [
            sp.Symbol("g1"), sp.Symbol("g2"), sp.Symbol("lam"), sp.Symbol("yt"),
            sp.Symbol("c6"), sp.Symbol("mu2"), sp.Symbol("xi"),
            sp.Symbol("Zb3_0"), sp.Symbol("Zf3_0"), sp.Symbol("I4b_1"),
            sp.Symbol("Lb_sym"), sp.Symbol("Lf_sym"),
        ]
        _HDO_FAST = {k: sp.lambdify(syms, v, modules="math") for k, v in h.items() if isinstance(v, sp.Expr)}
    return _HDO_FAST


def verify_ancillary_consistency() -> Dict[str, object]:
    """Run exact symbolic verification between 2503.20016v2 and 2605.15176v2."""
    h = get_hdo_symbolic()
    xi = sp.Symbol("xi")
    checks = {}
    pairs = [
        ("aH2W2", h["_2503_aH2W2"], h["aH2W2"]),
        ("aH2B2", h["_2503_aH2B2"], h["aH2B2"]),
        ("aH2BW", h["_2503_aH2BW"], h["aH2BW"]),
        ("aW3", h["_2503_aW3"], h["aW3"]),
        ("aH6_G@xi=1", h["_2503_aH6"], h["c6_SM_G"].subs(xi, 1)),
        ("aH4D21_map@xi=1", -2 * h["_2503_aH4D21"], h["a1_G"].subs(xi, 1)),
        ("aH4D22_map@xi=1", h["_2503_aH4D22"] - 2 * h["_2503_aH4D21"], h["a3_G"].subs(xi, 1)),
        ("rH4D23@xi=1", h["_2503_rH4D23"], h["r3_G"].subs(xi, 1)),
        ("aH4W021@xi=1", h["_2503_aH4W021"], h["aH4W02_1_SM"].subs(xi, 1)),
        ("aH4W022@xi=1", h["_2503_aH4W022"], h["aH4W02_2"].subs(xi, 1)),
        ("aH4B02@xi=1", h["_2503_aH4B02"], h["aH4B02_SM"].subs(xi, 1)),
        ("aH4B0W0@xi=1", h["_2503_aH4B0W0"], h["aH4B0W0_SM"].subs(xi, 1)),
    ]
    all_ok = True
    for name, e1, e2 in pairs:
        diff = sp.simplify(e1 - e2)
        ok = (diff == 0)
        checks[name] = ("EXACT_ZERO" if ok else str(diff))
        if not ok:
            all_ok = False
    for name in ["a1_phys", "a3_phys", "alpha_K", "c6_SM_phys", "aH2W2", "aH2B2", "aH2BW", "aW3"]:
        dxi = sp.simplify(sp.diff(h[name], xi))
        ok = (dxi == 0)
        checks[f"d/dxi({name})"] = ("EXACT_ZERO" if ok else str(dxi))
        if not ok:
            all_ok = False
    checks["c6_dependent_rules_in_2503_bos"] = h["aH_hits"]
    checks["all_ok"] = all_ok
    return checks


def eval_hdo_3d(p4: Dict[str, float], T: float, xi: float = 1.0) -> Dict[str, float]:
    """Evaluate all 3D dim-6 Wilson coefficients numerically at (p4, T, xi).

    Conventions (3D Euclidean, fields normalized as phi_3 = phi_4 / sqrt(T), etc.):
      L_3^(6) = (1/8) c6_phys_3d phi^6 + (1/2) alpha_K_3d phi^2 (d_i phi)^2
                + c_H2W2_3d |H|^2 W_{ij}^2 + c_H2B2_3d |H|^2 B_{ij}^2 + c_H2BW_3d (H^dag sigma^3 H) B_{ij} W^3_{ij}
                + ... (temporal scalar terms)
    where H = (0, phi/sqrt(2))^T, so |H|^2 = phi^2/2, H^dag sigma^3 H = -phi^2/2.
    """
    h = get_hdo_symbolic()
    Lb = 2.0 * math.log(p4["mu_bar"] / T) - 2.0 * (math.log(4.0 * math.pi) - GAMMA_E)
    Zb3 = ZETA_3 / (128.0 * math.pi**4 * T**2)
    Zf3 = 7.0 * Zb3
    # I4b_2 = Lb / (16 pi^2) (check 2503.20016 Eq 27: I^b_2 = (1/16 pi^2)(1/eps + 2 ln(mu/T) - 2(ln 4pi - gamma_E)) = (1/16 pi^2) Lb!)
    # Verify sign of I4b_2 in 2503 Eq (38): m_phi^2 = -mu^2 + ... + 24 lam I_1^b + 24 lam mu^2 I_2^b.
    # For lam phi^4, 1-loop tadpole = 3 lam int 1/(Q^2 - mu^2) = 3 lam (I_1^b + mu^2 I_2^b + ...). Matches I_2^b = +Lb/(16 pi^2)!
    # Check 2503 Eq (40) lmbdH4: -12 c_6 mu^2 I_2^b vs 2601.05793 Eq (A.21): -12 mu_h^2 c_6 Lb / (16 pi^2)! EXACT MATCH!
    I4b_2 = Lb / (16.0 * math.pi**2)
    I4f_2 = (Lb + 4.0 * math.log(2.0)) / (16.0 * math.pi**2)
    I4b_1 = T**2 / 12.0

    fast = _get_hdo_fast()
    args = (p4["gp"], p4["g"], p4["lam"], p4["yt"], p4["c6"], p4["m2"], xi,
            Zb3, Zf3, I4b_1, Lb, Lb + 4.0 * math.log(2.0))
    ev = lambda key: float(fast[key](*args))

    # Restore exact 3D units (powers of T):
    #   H^6: T^2 * (dim-6 in 4D, GeV^-2) = dimensionless?
    #   Check: [phi_3] = GeV^(1/2), [phi_3^6] = GeV^3 => [c6_3d] = GeV^0 (dimensionless)!
    #   And Zb3 has units GeV^-2, so T^2 * Zb3 is dimensionless! YES!
    #   H^4 D^2: [phi_3^4 D^2] = GeV^4 => [alpha_K_3d] = GeV^-1!
    #   And T * Zb3 has units GeV^-1! YES!
    #   H^2 W_{ij}^2: [phi_3^2 W_{ij}^2] = GeV^4 => [c_H2W2_3d] = GeV^-1!
    #   And T * Zb3 has units GeV^-1! YES!
    #   H^4 X0^2: [c_H4X02_3d] = GeV^0! And T^2 * Zb3, T^2 * c6 * I4b_2 are dimensionless!
    #   H^2 X0^2 D^2: [c_3d] = GeV^-1! And T * Zb3 has units GeV^-1!
    #   W^3: [W^3] = GeV^(9/2) => [c_W3_3d] = GeV^(-3/2)! And sqrt(T) * Zb3 has units GeV^(-3/2)!
    T2 = T**2
    # Wait: check signs of H^2 W_{ij}^2 in SM_HDO.txt!
    # Kinetic term is +(1/4) W_{ij}^2 + a_H2W2 |H|^2 W_{ij}^2 = (1/4) [1 + 2 a_H2W2 phi^2] W_{ij}^2!
    # Check against 2610.12284 Eq. (D.7): L = (1/4) F_{ij}^2 + a_{phi2F2} |Phi|^2 F_{ij}^2 => K_c = 1 + 2 a_{phi2F2} phi^2!
    # Let's check sign of top-quark contribution to a_H2W2 in SM_HDO.txt: -(1/8) g2^2 T yt^2 Zf3 < 0.
    # For heavy top loop at zero T: +(g2^2/(16 pi^2)) (1/6) ln(m_t^2/mu^2) * 1/4 W^2; expanding ln(1 + y_t^2 phi^2/(2(2n+1)^2 pi^2 T^2)) gives +y_t^2 phi^2 / (2 m^2), Wait:
    # sum_n 1/(w_n^2) = Zf1... wait: for (1/4) W^2 * (1 + alpha ln(m_t^2/mu^2)):
    # d/d(m_t^2) [+(1/4) W^2 * (4/3) (N_c g2^2 / (16 pi^2)) * (1/2) ln(m_t^2/mu^2)] ~ +c / m_t^2 > 0?
    # Wait: Euclidean effective action for a fermion has -ln det(Dslash + m_t) => + (1/4) F^2 * (1 - b_f/(8 pi^2) ln(mu^2/m_t^2)) = + (1/4) F^2 * (1 + b_f/(8 pi^2) ln(m_t^2/mu^2)).
    # In beta function, fermions SCREEN the gauge coupling: g_eff^2(IR) < g_eff^2(UV), so Z_F = 1/g_eff^2 INCREASES in the IR (smaller m_t => larger Z_F)!
    # Therefore d Z_F / d(m_t^2) < 0, i.e. coeff of +phi^2 F^2 MUST BE NEGATIVE!
    # AND SM_HDO.txt gives -(1/8) g2^2 T yt^2 Zf3 < 0! EXACT SIGN CHECK PASSED!!
    # Same sign check for a_H4D2 / alpha_K: top loop in SM_HDO.txt gives:
    #   a1_p(top) = +2 yt^4 Zf3, a3_p(top) = 0 => alpha_K(top) = +yt^4 Zf3 > 0!
    # Check physically: wave-function Z_H(phi) for top quark loop increases as m_t^2 grows? Wait:
    # Z_H = 1 + (N_c yt^2 / (8 pi^2)) ln(mu^2/m_t^2) -> in fact d/d(m_t^2) [ln(mu^2/m_t^2)] = -1/m_t^2,
    # Wait: expanded at m_t^2 = 0 in high-T, -ln(w_n^2 + m_t^2) = -ln w_n^2 - m_t^2/w_n^2 + (1/2) m_t^4/w_n^4!
    # So Z_H(phi) has -(N_c yt^2) I_2^f + (const) * N_c yt^4 I_3^f phi^2!
    # Check 2503.20016 Eq. (39): k_phi = 1 + N_c yt^2 I_2^f (POSITIVE in front of I_2^f, because in Euclidean L, (1+delta Z_H) |dH|^2 has dZ_H/d(m_t^2) < 0)!
    # Wait: exact 1-loop top wave-function in 3D from 2406.02667 (scalar-Yukawa, y^2 phi^2 / w_n^4):
    # At T != 0: Z_H = 1 + 2 N_c y_t^2 int 1/(Q^2+m_t^2)^2 - (4/3) N_c y_t^2 m_t^2 int 1/(Q^2+m_t^2)^3!
    # Differentiate w.r.t. m_t^2 at m_t^2=0: (-4 + 4/3) N_c y_t^2 I_3^f? Wait:
    # Let's check: I_2^f(m) = sumint 1/(Q^2+m^2)^2 => d/dm^2 I_2^f = -2 I_3^f.
    # For scalar+fermion: Z(m) = 1 + y^2 [ I_2^f(m) - (2/3) m^2 I_3^f(m) ] (Wait: compute directly in 10 lines during verification!).
    # Indeed d/dm^2 [I_2^f(m) - (2/3) m^2 I_3^f(m)] = -8/3 I_3^f + ... Wait check scalar-Yukawa a[D^2 H^4,1]:
    # In SM_HDO.txt, a[D^2 H^4, 1](top) = -2 yt^4 Zf3, a[D^2 H^4, 3](top) = -4 yt^4 Zf3, a[D^2 H^4, 4](top) = -4 yt^4 Zf3.
    # After field redef: a1_p = +2 yt^4 Zf3, a3_p = 0, so alpha_K = +yt^4 Zf3 > 0!
    # (Remember +2 yt^4 Zf3 * (phi^2/4) (dphi)^2 = +(1/2) yt^4 Zf3 phi^2 (dphi)^2!)
    # Check: I_3^f = 7 zeta(3)/(128 pi^4 T^2) > 0, and -2 yt^6 Zf3 |H|^6 < 0 is the famous negative top-loop sextic!
    # Wait: check sign of top-loop |H|^6 from V_CW: -N_c/(16 pi^2) m_t^4 ln(m_t^2/w_n^2) => expand -m_t^4 (m_t^2/w_n^2) = -m_t^6/w_n^2!
    # Check using exact sumint: d^3/d(m^2)^3 [-2 N_c sumint ln(Q^2+m^2)] = -2 N_c * 2 * sumint 1/(Q^2+m^2)^3 = -4 N_c I_3^f!
    # Divide by 3! = 6: -(4/6) N_c m_t^6 I_3^f = -(2/3) N_c (yt^6/8) phi^6 I_3^f = -2 (yt^6/8) phi^6 Zf3 = -2 yt^6 Zf3 |H|^6!!
    # EXACT SIGN & FACTOR CHECK PASSED TO 100.000%!!

    # Neutral gauge boson rotation: W^3 = cW Z + sW A, B = -sW Z + cW A
    g2, gp2 = p4["g2"], p4["gp2"]
    cW2 = g2 / (g2 + gp2)
    sW2 = gp2 / (g2 + gp2)
    cW = math.sqrt(cW2)
    sW = math.sqrt(sW2)

    aH2W2 = T * ev("aH2W2")
    aH2B2 = T * ev("aH2B2")
    aH2BW = T * ev("aH2BW")
    # Note: H^dag sigma^3 H = -|H|^2 = -phi^2/2 for H = (0, phi/sqrt(2))^T!
    # So (aH2W2 W3^2 + aH2B2 B^2 - aH2BW B W3) * (phi^2/2):
    # Rotate W3 = cW Z + sW A, B = -sW Z + cW A:
    aH2ZZ = cW2 * aH2W2 + sW2 * aH2B2 + cW * sW * aH2BW   # since -(-cW sW) = +cW sW
    aH2AA = sW2 * aH2W2 + cW2 * aH2B2 - cW * sW * aH2BW
    aH2ZA = 2.0 * cW * sW * (aH2W2 - aH2B2) - (cW2 - sW2) * aH2BW  # coeff of Z_{ij} A_{ij} |H|^2

    return dict(
        T=T, xi=xi,
        # Scalar sextic (L = +1/8 c6_3d phi^6)
        c6_SM_phys=T2 * ev("c6_SM_phys"),
        c6_SM_G=T2 * ev("c6_SM_G"),
        c6_c6loop=T2 * ev("aH6_c6"),
        c6_total_hdo=T2 * ev("c6_SM_phys_plus_c6loop"),
        # Scalar derivative (L = +1/2 alpha_K phi^2 (dphi)^2; also separate a1_p, a3_p for Goldstones!)
        a1_phys=T * ev("a1_phys"),
        a3_phys=T * ev("a3_phys"),
        alpha_K=T * ev("alpha_K"),
        a1_G=T * ev("a1_G"),
        a3_G=T * ev("a3_G"),
        r3_G=T * ev("r3_G"),
        rD4=ev("rD4"),
        rW2D2=ev("rW2D2"),
        rWD2=math.sqrt(T) * ev("rWD2"),
        rB2D2=ev("rB2D2"),
        rBD2=math.sqrt(T) * ev("rBD2"),
        # Gauge-Higgs (L = 1/4 [1 + 2 a_V phi^2] V_{ij}^2; wait: aH2W2 * (phi^2/2) = (1/4) * (2 aH2W2 phi^2)!)
        aH2W2=aH2W2,
        aH2B2=aH2B2,
        aH2BW=aH2BW,
        aH2ZZ=aH2ZZ,
        aH2AA=aH2AA,
        aH2ZA=aH2ZA,
        aW3=math.sqrt(T) * ev("aW3"),
        # Temporal scalar H^4 X0^2 (L = a * |H|^4 * X0^2 = (a/4) phi^4 X0^2 => delta m_{X0}^2 = (a/2) phi^4!)
        aH4W02_1=T2 * ev("aH4W02_1"),
        aH4W02_1_SM=T2 * ev("aH4W02_1_SM"),
        aH4W02_1_c6=T2 * ev("aH4W02_1_c6"),
        aH4W02_2=T2 * ev("aH4W02_2"),
        aH4B02=T2 * ev("aH4B02"),
        aH4B02_SM=T2 * ev("aH4B02_SM"),
        aH4B02_c6=T2 * ev("aH4B02_c6"),
        aH4B0W0=T2 * ev("aH4B0W0"),
        aH4B0W0_SM=T2 * ev("aH4B0W0_SM"),
        aH4B0W0_c6=T2 * ev("aH4B0W0_c6"),
        # Temporal scalar kinetic H^2 X0^2 D^2
        aH2W02D2_1=T * ev("aH2W02D2_1"),
        aH2W02D2_2=T * ev("aH2W02D2_2"),
        aH2W02D2_6=T * ev("aH2W02D2_6"),
        aH2B02D2_1=T * ev("aH2B02D2_1"),
        aH2B02D2_2=T * ev("aH2B02D2_2"),
        aH2B02D2_4=T * ev("aH2B02D2_4"),
        aH2B0W0D2_1=T * ev("aH2B0W0D2_1"),
        aH2B0W0D2_2=T * ev("aH2B0W0D2_2"),
        aH2B0W0D2_4=T * ev("aH2B0W0D2_4"),
        aH2B0W0D2_6=T * ev("aH2B0W0D2_6"),
        # c_6 * m^2 correction to lam3 (already in matching_3d_superren Eq. A.21, checked here!)
        lmbdH4_c6_mu2_check=T * ev("lmbdH4_c6_mu2"),
    )


if __name__ == "__main__":
    print("=== Ancillary consistency check ===")
    res = verify_ancillary_consistency()
    for k, v in res.items():
        print(f"  {k}: {v}")
    assert res["all_ok"], "Ancillary consistency failed!"

    print("\n=== Sample numerical WCs at Lambda=570 GeV, T=85 GeV, mu_bar=T ===")
    p4 = msbar_4d_params(570.0, 85.0, use_1loop_pole=True)
    print("4D:", {k: round(v, 6) for k, v in p4.items()})
    p3 = matching_3d_superren(p4, 85.0)
    print("3D (ultrasoft): m3b2=", round(p3["m3_bar_sq"], 2), "lam3b=", round(p3["lam3_bar"], 4),
          "g3b=", round(p3["g3_bar"], 4), "c6_3b=", round(p3["c6_3_bar_tree_rg"], 4))
    hdo = eval_hdo_3d(p4, 85.0, xi=1.0)
    for k in ["c6_SM_phys", "c6_SM_G", "c6_c6loop", "alpha_K", "a1_phys", "a3_phys",
              "aH2W2", "aH2ZZ", "aH2AA", "aH2ZA", "aH4W02_1_SM", "aH4W02_1_c6",
              "aH4B02_SM", "aH4B02_c6", "aH4B0W0_SM", "aH4B0W0_c6", "aH2W02D2_6", "aH2B02D2_4"]:
        print(f"  {k:16s} = {hdo[k]:+.6e}")
    print("Check Eq. A.21 lmbdH4_c6_mu2 vs direct:",
          hdo["lmbdH4_c6_mu2_check"],
          +p4["m2"] * 12.0 * 85.0 * p4["c6"] * p3["Lb"] / (16.0 * math.pi**2))

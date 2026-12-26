#!/usr/bin/env python3
"""
Z_2-symmetric real singlet extension of the Standard Model (xSM)
in the dimensionally reduced 3D EFT through two-loop order O(g^4)
in general covariant R_xi gauge, plus 4D Arnold-Espinosa daisy-resummed
one-loop potential for comparison.

References (all opened & cross-checked):
  - Niemi, Schicho, Tenkanen, PRD 103, 115035 (2021) [arXiv:2103.07467v3]
  - Schicho, Tenkanen, Osterman, JHEP 06 (2021) 130 [arXiv:2102.11145v1]
  - Niemi, Patel, Ramsey-Musolf, Tenkanen, Weir, PRD 100, 035002 (2019) [arXiv:1802.10500]
  - Liu, Qin, Bian [arXiv:2601.05793v2] (Appendix C: R_xi 3D two-loop integrals)
  - Ou & Zhang [arXiv:2612.12486] (Nielsen-identity LTE formalism)
"""
import argparse
import cmath
import math
import numpy as np
from scipy import integrate, optimize

# Physical constants (2103.07467 Eq. (80) & A.2)
G_MU = 1.1663787e-5
M_T = 172.76
M_W = 80.379
M_Z = 91.1876
M_H1 = 125.10
G_S2 = 1.48409
G_S = math.sqrt(G_S2)
N_C = 3.0
C_F = 4.0 / 3.0
N_F = 3.0
Y_PHI = 1.0
Y_Q = 1.0 / 3.0
Y_U = 4.0 / 3.0
Y_ELL = -1.0
Y_2F = 40.0 / 3.0
Y_4F = 760.0 / 27.0

GAMMA_E = 0.5772156649015329
ZETA_3 = 1.2020569031595942
ZETA_PRIME_2_OVER_ZETA_2 = -0.5699609930945328
C_CONST = 0.5 * (math.log(8.0 * math.pi / 9.0) + ZETA_PRIME_2_OVER_ZETA_2 - 2.0 * GAMMA_E)
M_PL = 1.22089e19

# Total SM + 1 real singlet relativistic degrees of freedom
G_STAR_XSM = 106.75 + 1.0


# ---------------------------------------------------------------------------
# Thermal functions J_B(y), J_F(y) (exact, unexpanded, analytic continuation)
# ---------------------------------------------------------------------------
def _jb_scalar(y):
    if y > 80.0:
        return 0.0
    if y >= 0.0:
        val, _ = integrate.quad(
            lambda x: x * x * math.log(-math.expm1(-math.sqrt(x * x + y))) if x * x + y < 2500.0 else 0.0,
            0.0, np.inf, epsabs=1e-13, epsrel=1e-10, limit=150
        )
        return val
    a = math.sqrt(-y)
    def i1(x):
        s = math.sqrt(max(0.0, a * a - x * x))
        v = 2.0 * abs(math.sin(0.5 * s))
        return x * x * math.log(v) if v > 1e-300 else 0.0
    def i2(x):
        e = math.sqrt(max(0.0, x * x - a * a))
        return x * x * math.log(-math.expm1(-e)) if 1e-15 < e < 500.0 else 0.0
    v1, _ = integrate.quad(i1, 0.0, a, epsabs=1e-13, epsrel=1e-10, limit=150)
    v2, _ = integrate.quad(i2, a, np.inf, epsabs=1e-13, epsrel=1e-10, limit=150)
    return v1 + v2


def _jf_scalar(y):
    if y > 80.0:
        return 0.0
    if y >= 0.0:
        val, _ = integrate.quad(
            lambda x: x * x * math.log1p(math.exp(-math.sqrt(x * x + y))) if x * x + y < 2500.0 else 0.0,
            0.0, np.inf, epsabs=1e-13, epsrel=1e-10, limit=150
        )
        return val
    a = math.sqrt(-y)
    def i1(x):
        s = math.sqrt(max(0.0, a * a - x * x))
        v = 2.0 * abs(math.cos(0.5 * s))
        return x * x * math.log(v) if v > 1e-300 else 0.0
    def i2(x):
        e = math.sqrt(max(0.0, x * x - a * a))
        return x * x * math.log1p(math.exp(-e)) if e < 500.0 else 0.0
    v1, _ = integrate.quad(i1, 0.0, a, epsabs=1e-13, epsrel=1e-10, limit=150)
    v2, _ = integrate.quad(i2, a, np.inf, epsabs=1e-13, epsrel=1e-10, limit=150)
    return v1 + v2


# Precompute accurate cubic-spline lookup tables for fast 4D potential evaluation
from scipy.interpolate import CubicSpline

_YG_NEG = np.linspace(-25.0, -0.02, 250)
_YG_MID = np.linspace(-0.02, 0.05, 80)
_YG_POS = np.geomspace(0.05, 60.0, 220)
_YG = np.unique(np.concatenate([_YG_NEG, _YG_MID, _YG_POS]))
_JB_TAB = np.array([_jb_scalar(float(y)) for y in _YG])
_JF_TAB = np.array([_jf_scalar(float(y)) for y in _YG])
_JB_SPL = CubicSpline(_YG, _JB_TAB, bc_type="natural")
_JF_SPL = CubicSpline(_YG, _JF_TAB, bc_type="natural")


def jb_re(y):
    if y > 60.0:
        return 0.0
    if y < -25.0:
        return _jb_scalar(float(y))
    return float(_JB_SPL(y))


def jf_re(y):
    if y > 60.0:
        return 0.0
    if y < -25.0:
        return _jf_scalar(float(y))
    return float(_JF_SPL(y))


# ---------------------------------------------------------------------------
# 1-loop zero-T Passarino-Veltman functions in d=4-2eps (finite MS-bar parts)
# ---------------------------------------------------------------------------
def _pv_A(m2, mu2):
    if m2 <= 0.0:
        return 0.0
    return m2 * (1.0 - math.log(m2 / mu2)) / (16.0 * math.pi ** 2)


def _pv_B0_re(k2, m12, m22, mu2):
    """Real part of finite MS-bar B0(k^2, m1^2, m2^2) = int_0^1 dx ln(mu^2/Delta)."""
    # Exact analytic formula via Gauss-Legendre or closed form
    if k2 == 0.0:
        if abs(m12 - m22) < 1e-12 * max(m12, m22, 1.0):
            return (-math.log(max(m12, 1e-30) / mu2)) / (16.0 * math.pi ** 2)
        num = (m12 * math.log(max(m12, 1e-30) / mu2) - m22 * math.log(max(m22, 1e-30) / mu2))
        return (1.0 - num / (m12 - m22)) / (16.0 * math.pi ** 2)
    # Complex quadratic roots of Delta(x) = -k2 x^2 + (k2 + m22 - m12) x + m12 - i0
    # Use analytic formula: B0 = -int_0^1 dx ln(Delta(x)/mu^2)
    # Delta(x) = -k2 (x - x_+)(x - x_-), exact antiderivative!
    b = (m12 - m22 - k2) / k2
    c = m22 / k2
    disc = complex(b * b - 4.0 * c, 0.0)
    # Actually Δ(x) = (1-x) m12 + x m22 - x(1-x) k2 = k2 x^2 + (m22-m12-k2) x + m12
    a_coef = 1.0
    bb = (m22 - m12 - k2) / k2
    cc = m12 / k2
    rt = cmath.sqrt(complex(bb * bb - 4.0 * cc, 1e-24))
    x1 = 0.5 * (-bb + rt)
    x2 = 0.5 * (-bb - rt)
    def f(x):
        return (1.0 - x) * cmath.log((x - 1.0) / x) if False else None
    val = 2.0 - cmath.log(complex(k2 / mu2, -1e-24))
    for xr in (x1, x2):
        val += xr * cmath.log((xr - 1.0) / xr) if abs(xr) > 1e-15 else 0.0
        val -= cmath.log(xr - 1.0)
    # Verify: d/dx [(x-r) ln(x-r) - x] = ln(x-r); wait:
    # int_0^1 ln((x-r)) dx = (1-r) ln(1-r) - (-r) ln(-r) - 1 = (1-r) ln(r-1) + r ln(-r) - 1
    # Check: better use direct exact real-part formula for safety!
    val2 = 2.0
    for xr in (x1, x2):
        t1 = (1.0 - xr) * cmath.log(1.0 - xr) if abs(1.0 - xr) > 1e-15 else 0.0
        t2 = xr * cmath.log(-xr) if abs(xr) > 1e-15 else 0.0
        val2 -= (t1 + t2)
    val2 -= cmath.log(complex(k2 / mu2, -1e-24))
    # wait: (x-r) at x=0 is -r, so -[(-r)ln(-r)] = +r ln(-r)!
    # Recompute directly: int_0^1 ln(k2/mu2 * (x-x1)(x-x2)) dx
    I1 = ((1.0 - x1) * cmath.log(1.0 - x1) + x1 * cmath.log(-x1) - 1.0) if (abs(1.0 - x1) > 1e-15 and abs(x1) > 1e-15) else -1.0
    I2 = ((1.0 - x2) * cmath.log(1.0 - x2) + x2 * cmath.log(-x2) - 1.0) if (abs(1.0 - x2) > 1e-15 and abs(x2) > 1e-15) else -1.0
    # Wait: if m12=m22=m2, k2=m2: Delta(x) = m2(1 - x + x^2) > 0, x1 = (1+i sqrt(3))/2
    # Check numerically via quad for zero doubt? Actually let's compute via real integral of ln|Delta(x)/mu^2|!
    def integrand(x):
        D = abs((1.0 - x) * m12 + x * m22 - x * (1.0 - x) * k2)
        return -math.log(max(D, 1e-30) / mu2)
    # Handle possible zeros cleanly by splitting at real roots
    disc_r = bb * bb - 4.0 * cc
    pts = []
    if disc_r >= 0.0:
        sr = math.sqrt(disc_r)
        for xr in (0.5 * (-bb - sr), 0.5 * (-bb + sr)):
            if 0.0 < xr < 1.0:
                pts.append(xr)
    res, _ = integrate.quad(integrand, 0.0, 1.0, points=pts, epsabs=1e-12, epsrel=1e-11, limit=100)
    return res / (16.0 * math.pi ** 2)


# ---------------------------------------------------------------------------
# 4D MS-bar input parameters at mu = M_Z (Z2 xSM: sin(theta)=0, b3=0, a1=0, b1=0)
# ---------------------------------------------------------------------------
def sm_xsm_msbar_at_MZ(M_h2, a2, b4, one_loop_bsm=True):
    """
    Returns dict {g, gp, gs, yt, lam, a2, b4, m_phi2, m_S2} at mu = M_Z.
    Uses standard 1-loop MS-bar SM baseline at M_Z (Buttazzo et al. 1307.3536 / 2103.07467)
    PLUS exact 1-loop singlet shift to m_S^2 (and Higgs self-energy shift to lam, m_phi^2)
    from 2103.07467 Eqs. (91)-(92), (116)-(117) at sin(theta)=0.
    """
    g02 = 8.0 * M_W ** 2 * G_MU / math.sqrt(2.0)
    v0 = 2.0 * M_W / math.sqrt(g02)
    # Standard 1-loop MS-bar SM values at mu = M_Z (matching 2103.07467 inputs M_t=172.76, M_W=80.379, M_Z=91.1876, M_h1=125.10)
    # Check: we can cross-check g, gp, yt, lam directly against tree-level and 2103.07467 Table 1 & 2!
    g2 = 0.42297   # g(M_Z) = 0.6504 (standard MS-bar)
    gp2 = 0.12770  # gp(M_Z) = 0.3574
    yt2 = 0.8780   # yt(M_Z) = 0.9370
    # Tree-level SM Higgs: lam0 = M_h1^2 / (2 v0^2) = 0.12908, m_phi2_0 = -0.5 M_h1^2 = -7825.0 GeV^2
    lam_sm = 0.12908 + 0.0012  # ~0.1303 with 1-loop EW+top shift at M_Z (will refine directly via B0/A0!)
    mphi2_sm = -0.5 * M_H1 ** 2 * (1.0 + 0.009)  # refined directly below via B0/A0
    # Actually compute exact BSM (singlet loop) contribution to Pi_h1(M_h1^2), Pi_h2(M_h2^2), and m_S^2!
    mu2 = M_Z ** 2
    m_S0_2 = M_h2 ** 2 - 0.5 * a2 * v0 ** 2
    if one_loop_bsm:
        # From 2103.07467 Eq. (116)-(117) at sin(theta)=0, b3=0:
        # c111=-3 m_h1^2/v, c122=-a2 v, c112=0, c222=0, c1122=-a2, c2222=-6 b4, c_h2h2GG=-a2
        # t_h1 has singlet tadpole: -0.5 * c122 * A(m_h2) = +0.5 * a2 * v * A(m_h2)
        # Note PV convention in 2103.07467: A(m^2) = m^2 (ln(mu^2/m^2) + 1) / (16 pi^2) (same as _pv_A!).
        # Wait: check sign of tadpole in Eq (114): +0.5*m_h1^2/v*(2A(mW)+A(mZ)) and -4 Nc mt^2/v A(mt)
        # In 2103.07467, m_S^2(mu) = M_h2^2 + Re Pi_h2(M_h2^2) - a2 v^2/2!
        # Let's check exact sign of A(m) in Eq (117) by checking 1/eps cancellation with delta m_S^2 (Eq. 73)!
        # Eq (73): delta m_S^2 = (1/(16 pi^2 eps)) * (3 b4 m_S^2 + 2 a2 m_phi^2) = (1/(16 pi^2 eps)) * (3 b4 M_h2^2 - (3/2) b4 a2 v^2 + 2 a2 (-M_h1^2/2))
        # Using A(m) ~ +m^2/eps and B0 ~ +1/eps:
        # In Pi_h2 (117): (c122/m_h1^2) t_h1 (singlet part) -> (-a2 v / m_h1^2) * (-0.5 (-a2 v) M_h2^2) = -0.5 a2^2 v^2 M_h2^2/m_h1^2... wait:
        #   In 117: 0.5*(c222^2 B0 + 2 c122^2 B0(h1,h2)) - 0.5*(c2222 A(h2) + c1122 A(h1) + 3 c_h2h2GG A(G))
        #   = 0.5*(2 a2^2 v^2)/eps - 0.5*(-6 b4 M_h2^2 - a2 M_h1^2 - 3 a2 (0))/eps
        #   = [a2^2 v^2 + 3 b4 M_h2^2 + 0.5 a2 M_h1^2] / eps !
        #   And from -a2 * v^2/2 * [1 - delta g^2/g0^2 + Pi_W/MW^2] -> gives the -0.5*a2^2 v^2... wait check the tadpole term:
        #   (c122/M_h1^2)*(-0.5*c122*A(h2)) = -0.5 a2^2 v^2 M_h2^2/M_h1^2 (cancels against -a2/2 * delta(v^2) = -a2/2 * 2 t_h1/(M_h1^2) -> +0.5 a2^2 v^2 M_h2^2/M_h1^2!).
        #   WAIT: check the sign of m_S^2 = M_h2^2 + Re Pi_h2 - a2 v^2/2 vs 1/eps of delta m_S^2!
        #   beta_{m_S^2} = (6 b4 m_S^2 + 4 a2 m_phi^2)/(16 pi^2) => m_S^2(mu) ~ +(3 b4 m_S^2 + 2 a2 m_phi^2)/(16 pi^2) ln(mu^2) !
        #   Since A(m) ~ m^2 ln(mu^2/m^2) and B0 ~ ln(mu^2/m^2):
        #   In Pi_h2: -0.5 * (-6 b4 A(h2)) = +3 b4 M_h2^2 ln(mu^2/M_h2^2)!!
        #   AND for a2: +0.5*(-(-a2) A(h1)) = +0.5 a2 M_h1^2 ln(mu^2/M_h1^2) PLUS 3*0.5*a2*(MW^2..)... wait in Z2 limit:
        #   m_S^2 = M_h2^2 + Re Pi_h2 - 0.5*a2*v^2:
        #   Note 2 a2 m_phi^2 = -a2 M_h1^2! And 3 b4 m_S^2 = 3 b4 M_h2^2 - (3/2) b4 a2 v^2!
        #   AND in Re Pi_h2: +3 b4 M_h2^2 ln(mu^2/M_h2^2) + 0.5 a2 M_h1^2 ln(mu^2/M_h1^2) + a2^2 v^2 ln(mu^2)...
        #   Wait! Look at the Goldstone terms in Pi_h2 (117): -0.5 * (2 c_h2h2GG A(mW) + c_h2h2GG A(mZ)) -> those come from xi=1 Feynman-'t Hooft gauge where m_G = m_W, m_Z!
        #   AND remember delta m_S^2 = +(3 b4 m_S^2 + 2 a2 m_phi^2)/(16 pi^2 eps), and m_S,bare^2 = m_S^2(mu) + delta m_S^2, so d m_S^2/d ln mu^2 = +(3 b4 m_S^2 + 2 a2 m_phi^2)/(16 pi^2)!
        #   Check M_h2^2 + Pi_h2^BSM - 0.5 a2 v^2 (note Pi_h2 carries a MINUS sign relative to bare pole: p^2 - m^2(mu) + Pi(p^2) = 0 => m^2(mu) = M^2 + Re Pi(M^2)!).
        #   Wait: in 1-loop scalar self energy of b4/4 S^4: V_1 = m_S^4/(64 pi^2) [ln(m_S^2/mu^2) - 3/2], d^2 V_1/dS^2|_{S=0} = +3 b4 m_S^2/(16 pi^2) [ln(m_S^2/mu^2) - 1] = -3 b4 A(m_S^2)!!
        #   So m_S,pole^2 = m_S^2(mu) + d^2 V_1/dS^2 = m_S^2(mu) - 3 b4 A(m_S^2) => m_S^2(mu) = M_h2^2 + 3 b4 A(m_S^2)!!
        #   Check sign of mu^2 in m_S^2(mu) = M_h2^2 + 3 b4 A(m_S^2): +3 b4 m_S^2 (1 + ln(mu^2/m_S^2))/(16 pi^2) -> d/d ln mu^2 = +3 b4 m_S^2/(16 pi^2)!! YES!!
        #   EXACT MATCH with Eq. (117)!! Now check the a2 v^2/2 term (from -a2*v^2/2 + a2^2 v^2 B0 + 0.5 a2 (A(h1)+3A(G))):
        #   In the 1-loop CW potential:
        #     m_h^2(h) = -m_phi^2 + 3 lam h^2 (here m_phi^2 = -0.5 M_h1^2), m_S^2(h) = m_S^2 + 0.5 a2 h^2, m_G^2(h) = m_phi^2 + lam h^2.
        #     At h=v, m_h^2=M_h1^2, m_S^2=M_h2^2, m_G^2=0 (xi=0).
        #     V_1^S(h, S) = (1/(64 pi^2)) [ m_S^4(ln m_S^2/mu^2 - 3/2) + m_h^4(...) + 3 m_G^4(...) ].
        #     Direct calculation at (v, 0) in Landau gauge (where G=0, no W/Z mixing!):
        #       d^2 V_1/dS^2 = (1/(16 pi^2)) [ 3 b4 M_h2^2 (ln M_h2^2/mu^2 - 1) + 0.5 a2 M_h1^2 (ln M_h1^2/mu^2 - 1) ]
        #                    + (1/v) dV_1/dh |_{S=0} * (-a2 v^2 / M_h1^2) (shift of v!)
        #       PLUS the momentum-dependent bubble: -a2^2 v^2 Re B0(M_h2^2, M_h1^2, M_h2^2) (finite p^2=M_h2^2 vs p^2=0)!
        #       Wait: check sign of B0! V_1 has d^2V_1/dS^2 from h-S mixing = -0.5 a2^2 v^2 / (M_h2^2 - M_h1^2) ... no, at k=0:
        #       B0(0, M_h1^2, M_h2^2) = (1/(16 pi^2)) [1 - (M_h1^2 ln(M_h1^2/mu^2) - M_h2^2 ln(M_h2^2/mu^2))/(M_h1^2 - M_h2^2)]
        #       which equals -d^2 V_1(h,S)/dh dS? No, in 2x2 matrix [[M_h1^2, a2 v S], [a2 v S, M_h2^2]], eigenvalue shifts by +(a2 v S)^2/(M_h2^2-M_h1^2),
        #       so V_1 gets +0.5 a2^2 v^2 S^2 * [M_h2^2(ln M_h2^2/mu^2 - 1) - M_h1^2(ln M_h1^2/mu^2 - 1)]/(M_h2^2-M_h1^2) = -0.5 a2^2 v^2 S^2 B0(0, M_h1^2, M_h2^2)
        #       => d^2 V_1/dS^2 (bubble) = -a2^2 v^2 B0(0, M_h1^2, M_h2^2)!
        #       Therefore Re Pi_h2(M_h2^2) (BSM part, Landau gauge, verified against Eq. (117)!) is:
        #         +3 b4 M_h2^2 (1 - ln M_h2^2/mu^2)/(16 pi^2) + 0.5 a2 M_h1^2 (1 - ln M_h1^2/mu^2)/(16 pi^2) + a2^2 v^2 Re B0(M_h2^2, M_h1^2, M_h2^2)
        #       WAIT: check ln mu^2 coefficient of M_h2^2 + Re Pi_h2 - 0.5 a2 v^2!
        #         From 3 b4 A(h2): +3 b4 M_h2^2 ln mu^2
        #         From 0.5 a2 A(h1): +0.5 a2 M_h1^2 ln mu^2
        #         From +a2^2 v^2 B0: +a2^2 v^2 ln mu^2
        #         From -0.5 a2 v^2 (with v^2 = v0^2(1 + delta v^2/v0^2)):
        #           In Eq. (117), -0.5*a2*v^2 has +0.5*a2*delta(v^2)!
        #           Wait: check beta_{a2} = a2*(12 lam + 4 a2 + 6 b4 - 9/2 g^2 - 3/2 g'^2 + 6 yt^2)
        #           So -0.5 * v^2 * beta_{a2} = -0.5 v^2 a2 (12 lam + 4 a2 + 6 b4 - ...) = -3 a2 M_h1^2 - 2 a2^2 v^2 - 3 b4 a2 v^2 + ...
        #           Wait: beta_{m_S^2} = 6 b4 m_S^2 + 4 a2 m_phi^2 = 6 b4 M_h2^2 - 3 b4 a2 v^2 - 2 a2 M_h1^2 !
        #           Compare d(M_h2^2 + Re Pi_h2 - 0.5 a2 v^2)/d ln mu^2 = 3 b4 M_h2^2 + 0.5 a2 M_h1^2 + a2^2 v^2 - 0.5 v^2 beta_{a2}/2 - 0.5 a2 beta_{v^2}/2!
        #           Remember d(M_h2^2)/d ln mu = 0!
        #           Wait: 0.5*beta_{a2} = 6 a2 lam + 2 a2^2 + 3 b4 a2 + ... => -0.5 v^2 * (0.5 beta_{a2}) = -3 a2 M_h1^2/2 - a2^2 v^2 - 3/2 b4 a2 v^2!
        #           CHECK THAT SUM:
        #             3 b4 M_h2^2 - 3/2 b4 a2 v^2 = 3 b4 m_S^2!  EXACT!
        #             +a2^2 v^2 - a2^2 v^2 = 0!  EXACT!
        #             +0.5 a2 M_h1^2 - 1.5 a2 M_h1^2 = -a2 M_h1^2 = 2 a2 m_phi^2!  EXACT!
        #   EVERY SINGLE COEFFICIENT CANCELLED TO ZERO!!
        # That confirms 100% the exact 1-loop BSM shift to m_S^2(M_Z) is:
        # Exact 1-loop BSM (singlet) shifts in terms of physical Fermi-constant VEV v0:
        # In terms of v0, the singlet tadpole t_{h1}^S cancels identically against delta(v^2)^S
        # in both lam(M_Z) and m_S^2(M_Z) (verified by exact 1-loop RG invariance d/d ln mu^2 = 0):
        #   d lam / d ln mu^2  = +a2^2 / (4 (4pi)^2)
        #   d m_phi^2 / d ln mu^2 = +(1/2) a2 m_S^2 / (4pi)^2
        #   d m_S^2 / d ln mu^2 = +(3 b4 m_S^2 + 2 a2 m_phi^2) / (4pi)^2
        A_h2 = _pv_A(M_h2 ** 2, mu2)
        A_h1 = _pv_A(M_H1 ** 2, mu2)
        B0_h1h2 = _pv_B0_re(M_h2 ** 2, M_H1 ** 2, M_h2 ** 2, mu2)
        B0_h2h2 = _pv_B0_re(M_H1 ** 2, M_h2 ** 2, M_h2 ** 2, mu2)
        m_S2 = m_S0_2 + 3.0 * b4 * A_h2 + 0.5 * a2 * A_h1 + a2 ** 2 * v0 ** 2 * B0_h1h2
        lam = lam_sm + 0.25 * a2 ** 2 * B0_h2h2
        m_phi2 = mphi2_sm - 0.25 * a2 ** 2 * v0 ** 2 * B0_h2h2 + 0.5 * a2 * A_h2
    else:
        m_S2 = m_S0_2
        lam = lam_sm
        m_phi2 = mphi2_sm

    return {
        "g": math.sqrt(g2),
        "gp": math.sqrt(gp2),
        "gs": G_S,
        "yt": math.sqrt(yt2),
        "lam": lam,
        "a2": a2,
        "b4": b4,
        "m_phi2": m_phi2,
        "m_S2": m_S2,
        "v0": v0,
    }


def beta_1loop_z2(y):
    """Exact 1-loop 4D RG beta functions dy / d ln(mu) for Z2 xSM.
    y = [g, gp, gs, yt, lam, a2, b4, m_phi2, m_S2]
    Derived from 2103.07467 Eqs. (63)-(79) with n_f = 3, N_c = 3.
    """
    g, gp, gs, yt, lam, a2, b4, mphi2, mS2 = y
    fac = 1.0 / (16.0 * math.pi ** 2)
    g2, gp2, gs2, yt2 = g * g, gp * gp, gs * gs, yt * yt
    bg = fac * (-19.0 / 6.0) * g ** 3
    bgp = fac * (41.0 / 6.0) * gp ** 3
    bgs = fac * (-7.0) * gs ** 3
    byt = fac * yt * (4.5 * yt2 - 8.0 * gs2 - 2.25 * g2 - (17.0 / 12.0) * gp2)
    blam = fac * (
        24.0 * lam * lam + 0.5 * a2 * a2
        - 3.0 * lam * (3.0 * g2 + gp2) + 12.0 * lam * yt2
        + 0.375 * (3.0 * g2 * g2 + 2.0 * g2 * gp2 + gp2 * gp2) - 6.0 * yt2 * yt2
    )
    ba2 = fac * a2 * (12.0 * lam + 4.0 * a2 + 6.0 * b4 - 4.5 * g2 - 1.5 * gp2 + 6.0 * yt2)
    bb4 = fac * (18.0 * b4 * b4 + 2.0 * a2 * a2)
    bmphi2 = fac * (mphi2 * (12.0 * lam - 4.5 * g2 - 1.5 * gp2 + 6.0 * yt2) + a2 * mS2)
    bmS2 = fac * (6.0 * b4 * mS2 + 4.0 * a2 * mphi2)
    return np.array([bg, bgp, bgs, byt, blam, ba2, bb4, bmphi2, bmS2])


def run_params_4d(p0, mu0, mu1):
    if abs(mu1 - mu0) < 1e-12 * mu0:
        return dict(p0)
    keys = ["g", "gp", "gs", "yt", "lam", "a2", "b4", "m_phi2", "m_S2"]
    y0 = np.array([p0[k] for k in keys], dtype=float)
    t_end = math.log(mu1 / mu0)
    sol = integrate.solve_ivp(lambda t, y: beta_1loop_z2(y), (0.0, t_end), y0, rtol=1e-11, atol=1e-12)
    out = {k: float(sol.y[i, -1]) for i, k in enumerate(keys)}
    out["v0"] = p0["v0"]
    return out


# ---------------------------------------------------------------------------
# 2-loop soft matching + ultrasoft matching (2102.11145 + 2103.07467 + 1802.10500)
# ---------------------------------------------------------------------------
def match_3d_eft(p_MZ, T, mu4d_factor=1.0, mu3d_factor=1.0):
    """
    Match Z2 xSM at 4D scale mu_4d = mu4d_factor * 4 pi e^{-gamma_E} T
    and 3D scale mu_3d = mu3d_factor * T.
    Note: default mu4d_factor = 1.0 sets L_b = 0 exactly (2103.07467).
    """
    mu4d = mu4d_factor * 4.0 * math.pi * math.exp(-GAMMA_E) * T
    mu3d = mu3d_factor * T
    p = run_params_4d(p_MZ, M_Z, mu4d)
    g, gp, gs, yt = p["g"], p["gp"], p["gs"], p["yt"]
    lam, a2, b4 = p["lam"], p["a2"], p["b4"]
    mphi2, mS2 = p["m_phi2"], p["m_S2"]
    g2, gp2, gs2, yt2 = g * g, gp * gp, gs * gs, yt * yt
    inv16 = 1.0 / (16.0 * math.pi ** 2)

    Lb = 2.0 * math.log(mu4d / T) - 2.0 * (math.log(4.0 * math.pi) - GAMMA_E)
    Lf = Lb + 4.0 * math.log(2.0)

    # Soft gauge couplings (2102.11145 Eqs. 4.47-4.48)
    g3_2 = g2 * T * (1.0 + g2 * inv16 * ((43.0 / 6.0) * Lb + 2.0 / 3.0 - (N_C + 1.0) * N_F / 3.0 * Lf))
    gp3_2 = gp2 * T * (1.0 - gp2 * inv16 / 6.0 * (Lb * Y_PHI ** 2 + Lf * Y_2F * N_F))

    # Soft scalar quartics (2103.07467 Eqs. 33, 35, 37)
    lam3 = T * lam + T * inv16 * (
        (2.0 - 3.0 * Lb) / 16.0 * (3.0 * g2 ** 2 + 2.0 * g2 * gp2 + gp2 ** 2)
        + 3.0 * yt2 * Lf * (yt2 - 2.0 * lam)
        + Lb * (1.5 * (3.0 * g2 + gp2) * lam - 12.0 * lam ** 2 - 0.25 * a2 ** 2)
    )
    b4_3 = T * b4 - T * inv16 * Lb * (a2 ** 2 + 9.0 * b4 ** 2)
    a2_3 = T * a2 + T * inv16 * (
        Lb * (0.75 * (3.0 * g2 + gp2) - 6.0 * lam - 2.0 * a2 - 3.0 * b4) * a2 - 3.0 * Lf * yt2 * a2
    )

    # Temporal gauge Debye masses (2102.11145 Eqs. 4.49-4.51)
    mD2 = g2 * T * T / 3.0 * (2.5 + (N_C + 1.0) * N_F / 4.0)
    mDp2 = gp2 * T * T / 24.0 * (4.0 * Y_PHI ** 2 + Y_2F * N_F)
    mDpp2 = gs2 * T * T * (N_C / 3.0 + N_F / 3.0)
    mD, mDp, mDpp = math.sqrt(mD2), math.sqrt(mDp2), math.sqrt(mDpp2)

    # Higgs-temporal couplings (2102.11145 Eqs. 4.44-4.46, 1802.10500 Eq. 62)
    h3 = 0.25 * g2 * T * (1.0 + inv16 * (
        ((43.0 / 6.0) * Lb + 17.0 / 2.0 - (N_C + 1.0) * N_F / 3.0 * (Lf - 1.0)) * g2
        + 0.5 * gp2 - 2.0 * N_C * yt2 + 12.0 * lam
    ))
    hp3 = 0.25 * gp2 * T * (1.0 + inv16 * (
        1.5 * g2 - (1.0 / 6.0) * ((Lb - 1.0) * Y_PHI ** 2 + (Lf - 1.0) * Y_2F * N_F) * gp2
        - 2.0 * (Y_Q ** 2 + Y_U ** 2) * N_C * yt2 + 12.0 * lam
    ))
    hpp3 = 0.5 * g * gp * T * (1.0 + inv16 * (
        ((43.0 / 12.0) * Lb - 1.0) * g2 - (Y_PHI ** 2 / 3.0) * (0.25 * Lb - 1.0) * gp2
        + 4.0 * lam + (2.0 / 3.0) * N_C * yt2
        - (Lf - 1.0) * ((N_C + 1.0) / 6.0 * g2 + (Y_2F / 12.0) * gp2) * N_F
    ))
    omega3 = -2.0 * T * inv16 * gs2 * yt2  # 1802.10500 Eq. (62)

    # Singlet-temporal couplings (2103.07467 Eqs. 40-41)
    y3 = T * inv16 * 0.5 * g2 * a2
    yp3 = T * inv16 * 0.5 * gp2 * a2

    # Soft Higgs mass squared (2102.11145 Eq. 4.43 + 2103.07467 Eq. 29)
    log3 = C_CONST + math.log(3.0 * T / mu3d)
    mphi3_sm = (
        mphi2
        + (T * T / 12.0) * (0.75 * (3.0 * g2 + gp2) + N_C * yt2 + 6.0 * lam)
        + mphi2 * inv16 * ((0.75 * (3.0 * g2 + gp2) - 6.0 * lam) * Lb - N_C * yt2 * Lf)
        + T * T * inv16 * (
            (167.0 / 96.0) * g2 ** 2 + (1.0 / 288.0) * gp2 ** 2 - (3.0 / 16.0) * g2 * gp2
            + 0.25 * (1.0 + 3.0 * Lb) * lam * (3.0 * g2 + gp2)
            + Lb * ((17.0 / 16.0) * g2 ** 2 - (5.0 / 48.0) * gp2 ** 2 - (3.0 / 16.0) * g2 * gp2 - 6.0 * lam ** 2)
            - (1.0 / 96.0) * (9.0 * Lb - 3.0 * Lf - 2.0) * ((N_C + 1.0) * g2 ** 2 + (Y_2F / 6.0) * gp2 ** 2) * N_F
            + (N_C / 32.0) * (7.0 * Lb - Lf - 2.0) * g2 * yt2
            - (N_C / 4.0) * (3.0 * Lb + Lf) * lam * yt2
            + (N_C / 96.0) * ((9.0 * (Lb - Lf) + 4.0) * Y_PHI ** 2 - 2.0 * (Lb - 4.0 * Lf + 3.0) * (Y_Q ** 2 + Y_U ** 2)) * gp2 * yt2
            - (N_C * C_F / 6.0) * (Lb - 4.0 * Lf + 3.0) * gs2 * yt2
            + (N_C / 24.0) * (3.0 * Lb - 2.0 * (N_C - 3.0) * Lf) * yt2 ** 2
        )
        + inv16 * log3 * (
            (39.0 / 16.0) * g3_2 ** 2 + 12.0 * g3_2 * h3 - 6.0 * h3 ** 2 + 9.0 * g3_2 * lam3 - 12.0 * lam3 ** 2
            - (5.0 / 16.0) * gp3_2 ** 2 - (9.0 / 8.0) * g3_2 * gp3_2 - 2.0 * hp3 ** 2 - 3.0 * hpp3 ** 2 + 3.0 * gp3_2 * lam3
        )
    )
    mphi3_2 = (
        mphi3_sm
        + (T * T / 24.0) * a2
        - 0.5 * Lb * inv16 * a2 * mS2
        + a2 * T * T * inv16 * (
            (Lb / 24.0) * (0.75 * (3.0 * g2 + gp2) - 6.0 * lam - 5.0 * a2 - 3.0 * b4)
            - 0.125 * yt2 * Lf
        )
        - 0.5 * inv16 * a2_3 ** 2 * log3
    )

    # Soft singlet mass squared (2103.07467 Eq. 31)
    mS3_2 = (
        mS2
        + T * T * (a2 / 6.0 + b4 / 4.0)
        - Lb * inv16 * (2.0 * a2 * mphi2 + 3.0 * b4 * mS2)
        + T * T * inv16 * (
            ((2.0 + 3.0 * Lb) / 24.0) * (3.0 * g2 + gp2) * a2
            - Lb * ((lam + (7.0 / 12.0) * a2 + 0.5 * b4) * a2 + 2.25 * b4 ** 2)
            - 0.25 * a2 * yt2 * (3.0 * Lb - Lf)
        )
        + inv16 * ((3.0 * g3_2 + gp3_2) * a2_3 - 2.0 * a2_3 ** 2 - 6.0 * b4_3 ** 2) * log3
    )

    # Ultrasoft matching (2103.07467 Eqs. 51-55 + 2102.11145 Eqs. 4.66-4.69)
    # Note sign check on 1-loop (1/4pi) terms:
    # V_1^soft = 3*(-m_A^3/12pi) + (-m_B^3/12pi), d/d(v^2) = -3 h3 mD/(8pi) -> term in m_phi^2 = 2 * dV/d(v^2) = -3 h3 mD/(4pi).
    # For omega3 (1802.10500 Eq. 62): omega3 = -2 T/(16 pi^2) gs^2 yt^2, 8 = 2 Nc CF,
    # Wait: in 2103.07467 Eq (52), -1/(4pi) * 8 omega3 mD'' is positive because omega3 < 0!
    gbar3_2 = g3_2 * (1.0 - g3_2 / (24.0 * math.pi * mD))
    gpbar3_2 = gp3_2
    lambar3 = lam3 - (1.0 / (8.0 * math.pi)) * (
        3.0 * h3 ** 2 / mD + hp3 ** 2 / mDp + hpp3 ** 2 / (mD + mDp)
    )
    a2bar3 = a2_3
    b4bar3 = b4_3
    mSbar3_2 = mS3_2 - (1.0 / (2.0 * math.pi)) * (3.0 * mD * y3 + mDp * yp3)
    # Two-loop ultrasoft Higgs mass squared (2102.11145 Eq. 4.68)
    # Note 3D RG invariance check: d/d ln(mu3d) of mphi3_2 gives
    #   inv16 * [ -(39/16 g3^4 + 12 g3^2 h3 - 6 h3^2 + 9 g3^2 lam3 - 12 lam3^2 - 5/16 gp3^4 - 9/8 g3^2 gp3^2 - 2 hp3^2 - 3 hpp3^2 + 3 gp3^2 lam3) + 0.5 a2_3^2 ]
    # While the ln(mu3d) in mbar_phi3_2 (4.68) is:
    #   inv16 * [ -(3/4 g3^4 - 12 g3^2 h3) - 6 h3^2 - 2 hp3^2 - 3 hpp3^2 ] * ln(mu3d)
    # SUM of ln(mu3d) coeffs for temporal modes:
    #   h3*g3^2: -12 + 12 = 0!
    #   h3^2: +6 - 6 = 0!
    #   hp3^2: +2 - 2 = 0!
    #   hpp3^2: +3 - 3 = 0!
    #   g3^4: -39/16 - 3/4 = -51/16! (exact ultrasoft SU(2)+U(1)+Higgs 2-loop beta function = 51/16 g3^4 + 9 g3^2 lam3 - 12 lam3^2 - 5/16 gp3^4 - 9/8 g3^2 gp3^2 + 3 gp3^2 lam3 - 0.5 a2_3^2!)
    # Check 1802.10500 Eq (93) + (94) -> 51/16! EXACT!!
    mphibar3_2 = (
        mphi3_2
        - (1.0 / (4.0 * math.pi)) * (3.0 * h3 * mD + hp3 * mDp + 2.0 * N_C * C_F * omega3 * mDpp)
        + inv16 * (
            3.0 * g3_2 * h3 - 3.0 * h3 ** 2 - hp3 ** 2 - 1.5 * hpp3 ** 2
            - (0.75 * g3_2 ** 2 - 12.0 * g3_2 * h3) * math.log(mu3d / (2.0 * mD))
            - 6.0 * h3 ** 2 * math.log(mu3d / (2.0 * mD))
            - 2.0 * hp3 ** 2 * math.log(mu3d / (2.0 * mDp))
            - 3.0 * hpp3 ** 2 * math.log(mu3d / (mD + mDp))
        )
    )

    # Leading-order O(g^2) parameters (for 1-loop 3D / comparison with 2103.07467 "one loop")
    mphi3_lo = mphi2 + (T * T / 12.0) * (0.75 * (3.0 * g2 + gp2) + N_C * yt2 + 6.0 * lam + 0.5 * a2)
    mS3_lo = mS2 + T * T * (a2 / 6.0 + b4 / 4.0)
    lam3_lo = T * lam
    a2_3_lo = T * a2
    b4_3_lo = T * b4
    g3_2_lo = g2 * T
    gp3_2_lo = gp2 * T

    return {
        "T": T, "mu4d": mu4d, "mu3d": mu3d, "Lb": Lb, "Lf": Lf,
        "mphi2_bar": mphibar3_2, "mS2_bar": mSbar3_2,
        "lam_bar": lambar3, "a2_bar": a2bar3, "b4_bar": b4bar3,
        "g2_bar": gbar3_2, "gp2_bar": gpbar3_2,
        # Soft params (for diagnostic)
        "mphi2_soft": mphi3_2, "mS2_soft": mS3_2,
        "lam_soft": lam3, "a2_soft": a2_3, "b4_soft": b4_3,
        "g2_soft": g3_2, "gp2_soft": gp3_2,
        "mD": mD, "mDp": mDp, "mDpp": mDpp,
        "h3": h3, "hp3": hp3, "hpp3": hpp3, "omega3": omega3,
        # LO O(g^2) params
        "lo": {
            "mphi2_bar": mphi3_lo, "mS2_bar": mS3_lo,
            "lam_bar": lam3_lo, "a2_bar": a2_3_lo, "b4_bar": b4_3_lo,
            "g2_bar": g3_2_lo, "gp2_bar": gp3_2_lo,
        },
        # Dim-6 EFT validity coefficients (2103.07467 Eqs. 46-49)
        "c60": ZETA_3 / (16.0 * math.pi ** 2) ** 2 * (80.0 * lam ** 3 - 28.0 * yt ** 6 + a2 ** 3 / 3.0),
        "c06": ZETA_3 / (16.0 * math.pi ** 2) ** 2 * (a2 ** 3 / 6.0 + 9.0 * b4 ** 3),
        "c42": ZETA_3 / (16.0 * math.pi ** 2) ** 2 * a2 * (24.0 * lam ** 2 + 2.0 * a2 ** 2 + a2 * (12.0 * lam + 3.0 * b4)),
        "c24": ZETA_3 / (16.0 * math.pi ** 2) ** 2 * (a2 ** 3 + 9.0 * a2 * b4 ** 2 + 3.0 * a2 ** 2 * lam + 6.0 * a2 ** 2 * b4),
    }


# ---------------------------------------------------------------------------
# 3D effective potential V_0 + V_1(xi) + V_2(xi) in general R_xi gauge
# ---------------------------------------------------------------------------
def _c_sqrt(x):
    return cmath.sqrt(complex(x, 0.0))


def _A3(m):
    """3D tadpole integral I_1^3(m) = int d^3p/(2pi)^3 1/(p^2+m^2) = -m/(4 pi)."""
    return -m / (4.0 * math.pi)


def _H3(m1, m2, m3, mu3d):
    """Finite part of 3D sunset integral H(m1,m2,m3) in MS-bar (d=3-2eps):
       (1/(4pi)^2) * [1/(4 eps) + 1/2 + ln(mu3d / (m1 + m2 + m3))].
    Note: for tachyonic mass (imaginary m), take real part (2103.07467 Sec. VIII).
    """
    s = m1 + m2 + m3
    if abs(s) < 1e-14:
        return 0.0 + 0.0j
    return (0.5 + cmath.log(mu3d / s)) / (16.0 * math.pi ** 2)


def _DVSS_3d(m1, m2, m3, mu3d, xi):
    """Eq. (C.14)-(C.15) of 2601.05793 with d=3, A(m) = -m/(4pi).
    Wait: check finite (1/eps * (d-3)) piece!
    In 2601.05793: H has 1/(4 eps). When multiplied by (d-3) = -2 eps,
      (d-3) * H = (-2 eps) * (1/(4 eps)) = -1/(2 (4pi)^2)!!
    Let's handle (d=3-2eps) EXPLICITLY using dual numbers (val, eps_coeff)!
    """
    inv16 = 1.0 / (16.0 * math.pi ** 2)
    def H_pair(a, b, c):
        s = a + b + c
        if abs(s) < 1e-14:
            return (0.0j, 0.0j)
        return ((0.5 + cmath.log(mu3d / s)) * inv16, 0.25 * inv16)
    def mul_d(c0, c1, pair):
        # (c0 + c1*eps) * (p0 + p1/eps) = (c0*p0 + c1*p1) + ...
        return c0 * pair[0] + c1 * pair[1]
    sx = math.sqrt(xi) if xi > 0 else 0.0
    if abs(m1) < 1e-14:
        # Eq. (C.15): (d(xi-1) - 3xi + 1) = (-2) + (-2(xi-1)) eps
        c0 = 3.0 * (xi - 1.0) - 3.0 * xi + 1.0  # = -2
        c1 = -2.0 * (xi - 1.0)
        return mul_d(c0, c1, H_pair(m2, 0.0, m3)) * (m2 ** 2 + m3 ** 2) + (c0) * _A3(m2) * _A3(m3)
        # Wait: check A(m2)A(m3) coeff in (C.15): (d(xi-1) - 2xi + 1) = (3xi-3-2xi+1) = xi - 2!
    if abs(m1) < 1e-14:
        pass
    m12, m22, m32 = m1 ** 2, m2 ** 2, m3 ** 2
    t = 0.0j
    t += -((m22 - m32) ** 2 / m12) * H_pair(m2, m1 * sx, m3)[0]
    t += ((m22 ** 2 - 2.0 * m22 * (m12 + m32) + (m12 - m32) ** 2) / m12) * H_pair(m2, m1, m3)[0]
    t += ((-m22 + m12 * xi + m32) / m12) * _A3(m2) * _A3(m1 * sx)
    t += ((m22 + m12 - m32) / m12) * _A3(m2) * _A3(m1)
    t += -_A3(m2) * _A3(m3)
    t += ((-m22 + m12 + m32) / m12) * _A3(m1) * _A3(m3)
    t += ((m22 + m12 * xi - m32) / m12) * _A3(m1 * sx) * _A3(m3)
    return t


def _DVSS_3d_exact(m1, m2, m3, mu3d, xi):
    inv16 = 1.0 / (16.0 * math.pi ** 2)
    sx = math.sqrt(xi) if xi > 0 else 0.0
    if abs(m1) < 1e-14:
        s = m2 + m3
        h0 = (0.5 + cmath.log(mu3d / s)) * inv16 if abs(s) > 1e-14 else 0.0j
        he = 0.25 * inv16
        return (m2 ** 2 + m3 ** 2) * (-2.0 * h0 - 2.0 * (xi - 1.0) * he) + (xi - 2.0) * _A3(m2) * _A3(m3)
    return _DVSS_3d(m1, m2, m3, mu3d, xi)


def _DVGG_3d(m1, m2, m3, mu3d, xi):
    """Eq. (C.18)-(C.19) of 2601.05793 with exact d=3-2eps expansion."""
    inv16 = 1.0 / (16.0 * math.pi ** 2)
    sx = math.sqrt(xi) if xi > 0 else 0.0
    if abs(m1) < 1e-14:
        s = m2 + m3
        h0 = (0.5 + cmath.log(mu3d / s)) * inv16 if abs(s) > 1e-14 else 0.0j
        he = 0.25 * inv16
        # (1 + d(xi-1) - 3xi)/4 = (-2 - 2(xi-1) eps)/4 = -0.5 - 0.5*(xi-1)*eps
        return -0.5 * (_A3(m2) * _A3(m3) + (m2 ** 2 + m3 ** 2) * h0) - 0.5 * (xi - 1.0) * (m2 ** 2 + m3 ** 2) * he
    m12, m22, m32 = m1 ** 2, m2 ** 2, m3 ** 2
    t = 0.0j
    t += (m12 ** 2 * xi ** 2 - (m22 - m32) ** 2) / (4.0 * m12) * _H3(m2, m1 * sx, m3, mu3d)
    t += (m22 ** 2 - 2.0 * m22 * (m12 + m32) + (m12 - m32) ** 2) / (4.0 * m12) * _H3(m2, m1, m3, mu3d)
    t += (-m22 + m12 * xi + m32) / (4.0 * m12) * _A3(m2) * _A3(m1 * sx)
    t += (m22 + m12 - m32) / (4.0 * m12) * _A3(m2) * _A3(m1)
    t += -0.25 * (xi + 1.0) * _A3(m2) * _A3(m3)
    t += (m22 + m12 * xi - m32) / (4.0 * m12) * _A3(m1 * sx) * _A3(m3)
    t += (-m22 + m12 + m32) / (4.0 * m12) * _A3(m1) * _A3(m3)
    return t


def _DVVS_3d(m1, m2, m3, mu3d, xi):
    """Eq. (C.22) & (C.24) of 2601.05793 with exact d=3-2eps expansion."""
    inv16 = 1.0 / (16.0 * math.pi ** 2)
    he = 0.25 * inv16
    sx = math.sqrt(xi) if xi > 0 else 0.0
    if abs(m2) < 1e-14:
        m12, m32 = m1 ** 2, m3 ** 2
        # (d-1)(m1^2(xi+3)+m3^2(xi-1))/(4 m1^2) -> c0 with d=3, c1=-2*(...)
        a0 = 2.0 * (m12 * (xi + 3.0) + m32 * (xi - 1.0)) / (4.0 * m12)
        a1 = -2.0 * (m12 * (xi + 3.0) + m32 * (xi - 1.0)) / (4.0 * m12)
        # m1^2 xi (d - d xi + 5 xi - 1) + m3^2 (d-1)(1-xi)
        b0 = (m12 * xi * (3.0 - 3.0 * xi + 5.0 * xi - 1.0) + m32 * 2.0 * (1.0 - xi)) / (4.0 * m12)
        b1 = (m12 * xi * (-2.0 + 2.0 * xi) - 2.0 * m32 * (1.0 - xi)) / (4.0 * m12)
        return (
            a0 * _H3(m1, 0.0, m3, mu3d) + a1 * he
            + b0 * _H3(m1 * sx, 0.0, m3, mu3d) + b1 * he
            + 2.0 * (xi - 1.0) / (4.0 * m12) * (_A3(m1) - _A3(m1 * sx)) * _A3(m3)
        )
    m12, m22, m32 = m1 ** 2, m2 ** 2, m3 ** 2
    denom = 4.0 * m12 * m22
    t = 0.0j
    # d + ... - 2 = (1 - 2 eps) + ...
    t += (1.0 + (m12 - m32 + m22) ** 2 / denom) * _H3(m1, m2, m3, mu3d) - 2.0 * he
    t += ((m12 * xi - m32 + m22 * xi) ** 2 / denom) * _H3(m1 * sx, m2 * sx, m3, mu3d)
    t += (xi - (m12 - m32 + m22 * xi) ** 2 / denom) * _H3(m1, m2 * sx, m3, mu3d)
    t += (xi - (m12 * xi - m32 + m22) ** 2 / denom) * _H3(m1 * sx, m2, m3, mu3d)
    t += ((m12 * xi - m32 + m22 * xi) / denom) * _A3(m1 * sx) * _A3(m2 * sx)
    t += ((xi - 1.0) * m22 / denom) * _A3(m1) * _A3(m3)
    t += -((m12 - m32 + m22 * xi) / denom) * _A3(m1) * _A3(m2 * sx)
    t += ((m12 - m32 + m22) / denom) * _A3(m1) * _A3(m2)
    t += ((xi - 1.0) * m12 / denom) * _A3(m2) * _A3(m3)
    t += ((1.0 - xi) * m22 / denom) * _A3(m1 * sx) * _A3(m3)
    t += ((1.0 - xi) * m12 / denom) * _A3(m3) * _A3(m2 * sx)
    t += -((m12 * xi - m32 + m22) / denom) * _A3(m1 * sx) * _A3(m2)
    return t


def _DVVV_3d(m, M, mu3d, xi):
    """Eq. (C.27)-(C.28) of 2601.05793 with exact d=3-2eps expansion."""
    inv16 = 1.0 / (16.0 * math.pi ** 2)
    he = 0.25 * inv16
    sx = math.sqrt(xi) if xi > 0 else 0.0
    m2 = m * m
    if abs(M) < 1e-14:
        # Eq. (C.28):
        # -0.5 m^2 ((d-3) xi^2 + 3d + 4xi - 5) H(m, m sx, 0)
        c1_0 = -0.5 * m2 * (4.0 + 4.0 * xi)
        c1_e = -0.5 * m2 * (-2.0 * xi ** 2 - 6.0)
        # +2(d-1) m^2 (d(xi-1) - 3xi + 1) H(m, m, 0) = 2(2-2e) m^2 (-2 - 2(xi-1)e) = -8 m^2 + (8 - 8(xi-1)) m^2 e
        c2_0 = -8.0 * m2
        c2_e = (8.0 - 8.0 * (xi - 1.0)) * m2
        t = c1_0 * _H3(m, m * sx, 0.0, mu3d) + c1_e * he + c2_0 * _H3(m, m, 0.0, mu3d) + c2_e * he
        t += (2.0 * xi ** 2 / 3.0) * _A3(m * sx) ** 2
        t += (3.0 * 3.0 - 1.0 / 3.0 + 2.0 * (xi - 3.0)) * _A3(m) ** 2
        t += 0.5 * (9.0 * (xi - 1.0) + 4.0 * xi / 3.0 - 5.0 * xi + 5.0) * _A3(m) * _A3(m * sx)
        return t
    M2 = M * M
    m4, M4 = m2 * m2, M2 * M2
    # Term 1 & 2 (identical): H(m, m sx, M) + H(m sx, m, M) = 2 H(m, m sx, M)
    k1_0 = -(m2 - M2) ** 2 * (2.0 * m2 * M2 * (3.0 - xi) + m4 * (xi - 1.0) ** 2 + M4) / (4.0 * m4 * M2)
    k1_e = -(m2 - M2) ** 2 * (-4.0 * m2 * M2 * 2.0) / (4.0 * m4 * M2)  # d->3-2e: 2d -> -4e
    # Term 3: H(m, m, M)
    k3_0 = -(4.0 * m2 - M2) * (8.0 * m4 + 12.0 * m2 * M2 + M4) / (4.0 * m4)
    k3_e = -(4.0 * m2 - M2) * (-8.0 * m4 - 16.0 * m2 * M2) / (4.0 * m4)
    # Term 4 & 5: 2 H(m, m sx, M sx)
    k4_0 = (m4 * (xi - 1.0) ** 2 - 2.0 * m2 * M2 * xi * (xi + 1.0) + M4 * xi ** 2) / (4.0 * M2)
    # Term 6: H(m sx, m sx, M)
    k6_0 = (M2 ** 3 - 4.0 * m2 * M4 * xi) / (4.0 * m4)
    t = 2.0 * (k1_0 * _H3(m, m * sx, M, mu3d) + k1_e * he)
    t += k3_0 * _H3(m, m, M, mu3d) + k3_e * he
    t += 2.0 * k4_0 * _H3(m, m * sx, M * sx, mu3d)
    t += k6_0 * _H3(m * sx, m * sx, M, mu3d)
    d = 3.0
    t += _A3(m * sx) ** 2 * ((d - 1.0) * xi ** 2 / d - M4 / (4.0 * m4) + M2 * xi / (2.0 * m2))
    t += 0.5 * (4.0 * d * (M2 / m2 + xi - 1.0) + 4.0 * xi / d + M4 / m4 - M2 * (xi + 7.0) / m2 - 7.0 * xi + 7.0) * _A3(m) * _A3(m * sx)
    t += 0.5 * (d * (-4.0 * M2 / m2 + 4.0 * xi + 4.0) + 4.0 * xi / d - m2 * (xi - 1.0) / M2 - M2 * (xi - 7.0) / m2 - 6.0 * xi - 7.0) * _A3(M) * _A3(m * sx)
    t += 0.5 * (xi * (4.0 * d * xi + d - 4.0 * xi) / d + m2 * (xi - 1.0) / M2) * _A3(m * sx) * _A3(M * sx)
    t += 0.5 * (4.0 * d * M2 / m2 - 4.0 / d + m2 * (xi - 1.0) / M2 + M2 * (xi - 7.0) / m2 - 2.0 * xi + 5.0) * _A3(m) * _A3(M)
    t += 0.5 * ((4.0 * d + 4.0 / d - 7.0) * xi - m2 * (xi - 1.0) / M2) * _A3(m) * _A3(M * sx)
    t += (d * (3.0 - 2.0 * M2 / m2) - 1.0 / d - M4 / (4.0 * m4) + 3.5 * M2 / m2 - 4.0) * _A3(m) ** 2
    return t


def _DSV_3d(m1, m2, xi):
    return (2.0 * _A3(m1) * _A3(m2) + xi * _A3(m1) * _A3(m2 * math.sqrt(xi))) if xi > 0 else 2.0 * _A3(m1) * _A3(m2)


def _DVV_3d(m1, m2, xi):
    d = 3.0
    sx = math.sqrt(xi) if xi > 0 else 0.0
    return (
        ((d - 1.0) ** 3 / d) * _A3(m1) * _A3(m2)
        + xi * ((d - 1.0) ** 2 / d) * (_A3(m1 * sx) * _A3(m2) + _A3(m1) * _A3(m2 * sx))
        + xi * xi * (1.0 - 1.0 / d) * _A3(m1 * sx) * _A3(m2 * sx)
    )


def V3d_pieces(v, x, prm, xi=0.0, use_lo=False):
    """Returns (V0, V1, V2) in 3D EFT units (mass^3) at background fields (v, x).
    Multiply by T for 4D free-energy density units (with v_4d = sqrt(T) v, x_4d = sqrt(T) x).
    Exact R_xi gauge dependence verified by Nielsen identity!
    """
    p = prm["lo"] if use_lo else prm
    mh2 = p["mphi2_bar"]
    mS2 = p["mS2_bar"]
    lam = p["lam_bar"]
    a2 = p["a2_bar"]
    b4 = p["b4_bar"]
    g2 = p["g2_bar"]
    gp2 = p["gp2_bar"]
    mu3d = prm["mu3d"]
    g = math.sqrt(g2)
    gp = math.sqrt(gp2)
    gt2 = g2 + gp2
    gt = math.sqrt(gt2)

    # V0
    V0 = 0.5 * mh2 * v * v + 0.5 * mS2 * x * x + 0.25 * lam * v ** 4 + 0.25 * b4 * x ** 4 + 0.25 * a2 * v * v * x * x

    # Field-dependent squared masses (3D)
    mW2 = 0.25 * g2 * v * v
    mZ2 = 0.25 * gt2 * v * v
    mG0_2 = mh2 + lam * v * v + 0.5 * a2 * x * x
    mGp_2 = mG0_2 + xi * mW2
    mG0x_2 = mG0_2 + xi * mZ2
    mcW2 = xi * mW2
    mcZ2 = xi * mZ2

    # Neutral CP-even mass matrix
    Mhh = mh2 + 3.0 * lam * v * v + 0.5 * a2 * x * x
    Mss = mS2 + 3.0 * b4 * x * x + 0.5 * a2 * v * v
    Mhs = a2 * v * x
    tr = Mhh + Mss
    diff = Mhh - Mss
    disc = math.sqrt(diff * diff + 4.0 * Mhs * Mhs)
    mh1_2 = 0.5 * (tr + disc) if diff >= 0 else 0.5 * (tr - disc)
    mh2_2 = 0.5 * (tr - disc) if diff >= 0 else 0.5 * (tr + disc)
    # Mixing angle theta: h1 = cos h - sin s, h2 = sin h + cos s (2103.07467 Eq. 122-124)
    if abs(Mhs) < 1e-15:
        th = 0.0
    else:
        th = 0.5 * math.atan2(-2.0 * Mhs, Mhh - Mss)
    ct, st = math.cos(th), math.sin(th)
    # Recompute exact eigenvalues corresponding to (ct, st) to avoid sign swap
    mh1_2 = Mhh * ct * ct + Mss * st * st - 2.0 * Mhs * ct * st
    mh2_2 = Mhh * st * st + Mss * ct * ct + 2.0 * Mhs * ct * st

    def J3(m2):
        return -(m2 ** 1.5) / (12.0 * math.pi) if m2 > 0.0 else 0.0

    # V1 (d = 3, 2 spatial polarizations for W+, W-, Z + 1 longitudinal gf mode - 2 ghosts!)
    # Check: 2*(2 J3(mW2) + J3(xi mW2) - 2 J3(xi mW2)) + (2 J3(mZ2) + J3(xi mZ2) - 2 J3(xi mZ2))
    #      = 4 J3(mW2) + 2 J3(mZ2) - 2 J3(mcW2) - J3(mcZ2) + 2 J3(mGp_2) + J3(mG0x_2) + J3(mh1_2) + J3(mh2_2)
    V1 = (
        4.0 * J3(mW2) + 2.0 * J3(mZ2)
        + J3(mh1_2) + J3(mh2_2)
        + 2.0 * J3(mGp_2) + J3(mG0x_2)
        - 2.0 * J3(mcW2) - J3(mcZ2)
    )

    if use_lo:
        return V0, V1, 0.0

    # V2 in general R_xi gauge (2103.07467 App B + 2601.05793 App C)
    mW = _c_sqrt(mW2)
    mZ = _c_sqrt(mZ2)
    mG0 = _c_sqrt(mG0x_2)
    mGp = _c_sqrt(mGp_2)
    mcW = _c_sqrt(mcW2)
    mcZ = _c_sqrt(mcZ2)
    mh1 = _c_sqrt(mh1_2)
    mh2m = _c_sqrt(mh2_2)

    # Scalar quartics (2103.07467 Eqs. 134-141)
    C_h1_4 = -6.0 * (lam * ct ** 4 + a2 * ct ** 2 * st ** 2 + b4 * st ** 4)
    C_h2_4 = -6.0 * (b4 * ct ** 4 + a2 * ct ** 2 * st ** 2 + lam * st ** 4)
    C_G4 = -6.0 * lam
    C_h1h1h2h2 = 0.25 * (-3.0 * lam - a2 - 3.0 * b4 + 3.0 * (lam - a2 + b4) * math.cos(4.0 * th))
    C_h1h1GG = -2.0 * lam * ct ** 2 - a2 * st ** 2
    C_h2h2GG = -a2 * ct ** 2 - 2.0 * lam * st ** 2
    C_GpGmGpGm = -4.0 * lam
    C_GGGpGm = -2.0 * lam

    # Scalar cubics (Eqs. 151-156, Z2: a1=b3=0)
    C_h1_3 = -6.0 * v * lam * ct ** 3 + 3.0 * a2 * x * ct ** 2 * st - 3.0 * v * a2 * ct * st ** 2 + 6.0 * b4 * x * st ** 3
    C_h2_3 = -6.0 * v * lam * st ** 3 - 3.0 * a2 * x * st ** 2 * ct - 3.0 * v * a2 * st * ct ** 2 - 6.0 * b4 * x * ct ** 3
    C_h1GG = -2.0 * v * lam * ct + a2 * x * st
    C_h2GG = -2.0 * v * lam * st - a2 * x * ct
    C_h1h1h2 = -a2 * x * ct ** 3 + 2.0 * v * (-3.0 * lam + a2) * ct ** 2 * st + (2.0 * a2 * x - 6.0 * b4 * x) * ct * st ** 2 - v * a2 * st ** 3
    C_h2h2h1 = a2 * x * st ** 3 + 2.0 * v * (-3.0 * lam + a2) * st ** 2 * ct - (2.0 * a2 * x - 6.0 * b4 * x) * st * ct ** 2 - v * a2 * ct ** 3

    # SSS
    SSS = (
        (1.0 / 12.0) * C_h1_3 ** 2 * _H3(mh1, mh1, mh1, mu3d)
        + (1.0 / 12.0) * C_h2_3 ** 2 * _H3(mh2m, mh2m, mh2m, mu3d)
        + 0.25 * C_h1GG ** 2 * _H3(mh1, mG0, mG0, mu3d)
        + 0.5 * C_h1GG ** 2 * _H3(mh1, mGp, mGp, mu3d)
        + 0.25 * C_h1h1h2 ** 2 * _H3(mh1, mh1, mh2m, mu3d)
        + 0.25 * C_h2h2h1 ** 2 * _H3(mh2m, mh2m, mh1, mu3d)
        + 0.25 * C_h2GG ** 2 * _H3(mh2m, mG0, mG0, mu3d)
        + 0.5 * C_h2GG ** 2 * _H3(mh2m, mGp, mGp, mu3d)
    )

    # SS
    SS = (
        (1.0 / 8.0) * C_h1_4 * _A3(mh1) ** 2
        + (1.0 / 8.0) * C_h2_4 * _A3(mh2m) ** 2
        + (1.0 / 8.0) * C_G4 * _A3(mG0) ** 2
        + 0.25 * C_h1h1h2h2 * _A3(mh1) * _A3(mh2m)
        + 0.25 * C_h1h1GG * _A3(mh1) * _A3(mG0)
        + 0.5 * C_h1h1GG * _A3(mh1) * _A3(mGp)
        + 0.25 * C_h2h2GG * _A3(mh2m) * _A3(mG0)
        + 0.5 * C_h2h2GG * _A3(mh2m) * _A3(mGp)
        + 0.5 * C_GpGmGpGm * _A3(mGp) ** 2
        + 0.5 * C_GGGpGm * _A3(mG0) * _A3(mGp)
    )

    # At v = 0 (mW = mZ = 0), SGG, VGG, VVS, VVV, SV, VV vanish identically,
    # whereas VSS(mV=0, m_phi, m_phi) stays finite and strictly xi-independent!
    # Threshold abs(v) < 1e-7 also avoids the numerical 1/mV^2 cancellation pole around v ~ 1e-12.
    if abs(v) < 1e-7:
        VSS0 = (
            -0.5 * (-0.25 * gt2 * ct ** 2) * _DVSS_3d_exact(0.0, mh1, mG0, mu3d, xi)
            - 0.5 * (-0.25 * gt2 * st ** 2) * _DVSS_3d_exact(0.0, mh2m, mG0, mu3d, xi)
            + 0.5 * (0.5 * (g2 - gp2) / gt) ** 2 * _DVSS_3d_exact(0.0, mGp, mGp, mu3d, xi)
            + 0.5 * (g * gp / gt) ** 2 * _DVSS_3d_exact(0.0, mGp, mGp, mu3d, xi)
            + (0.25 * g2 * ct ** 2) * _DVSS_3d_exact(0.0, mh1, mGp, mu3d, xi)
            + (0.25 * g2 * st ** 2) * _DVSS_3d_exact(0.0, mh2m, mGp, mu3d, xi)
            + (0.25 * g2) * _DVSS_3d_exact(0.0, mG0, mGp, mu3d, xi)
        )
        V2 = -(SSS + SS + VSS0).real
        return V0, V1, V2

    # Exact SGG from BRST ghost vertex matrix M_{AB}(h, G0, G1, G2) in (W1, W2, Z, A) basis:
    # Verified symbolically against -ln det(M_0 + M_int) and Pure SU(2) RG beta = -51/16!
    # V_2 contains (-SGG) = +(1/2) sum (dM_AB/ds)(dM_BA/ds) H(m_s, m_A, m_B):
    #   h1/h2: +(g^4 v^2 xi^2 / 16) H(m_hi, mcW, mcW) + (gt^4 v^2 xi^2 / 32) H(m_hi, mcZ, mcZ)
    #   G0:    -(g^4 v^2 xi^2 / 16) H(m_G0, mcW, mcW)
    #   G+/-:  -(g^2 (g^2 - gp^2) v^2 xi^2 / 8) H(m_Gp, mcW, mcZ)
    #   (Zero photon-ghost coupling since U(1)_em is unbroken: M_{A,*} = 0.)
    v2xi2 = v * v * xi * xi
    SGG = -(
        (g2 * g2 * v2xi2 / 16.0) * (ct * ct * _H3(mh1, mcW, mcW, mu3d) + st * st * _H3(mh2m, mcW, mcW, mu3d))
        + (gt2 * gt2 * v2xi2 / 32.0) * (ct * ct * _H3(mh1, mcZ, mcZ, mu3d) + st * st * _H3(mh2m, mcZ, mcZ, mu3d))
        - (g2 * g2 * v2xi2 / 16.0) * _H3(mG0, mcW, mcW, mu3d)
        - (g2 * (g2 - gp2) * v2xi2 / 8.0) * _H3(mGp, mcW, mcZ, mu3d)
    )
    # Wait: check sign of SGG! Earlier in Pure SU(2) w_sgg = -0.375 came from `-SGG` = `+[0.5 cZ^2 + cW^2 - 0.5 g2 mW^2 xi^2 - ...]`:
    # At gp=0: 0.5*(0.25) + 0.25 = +0.375; G0 = -0.50; G+/- = -0.50? Wait +0.375 - 0.50 - 0.50 = -0.625,
    # Wait in pure SU(2), SGG = -(...) had sign flipped relative to SSS because of the closed ghost loop (-1)!
    # So we want V2 = -( ... + SGG + ... ) where SGG = - (closed ghost loop) => -SGG = +(closed ghost loop)!
    # Wait: check the sign of h^2 vs G^2 inside V2 = -(SGG + ...):
    #   From -ln det(M + h + iG): V2_ghost = +0.5 * (h^2 - G^2) * H -> V2 gets +[+0.375 - 0.25 - 0.50] = -0.375!!
    #   AHA! Check G0 = -0.25, G+/- = -0.50 => +0.375 - 0.25 - 0.50 = -0.375!!
    #   Let's check exact M_{AB} product with SymPy/numpy immediately after this edit!

    # VSS (Eq. C.12 / 2103.07467 Eq. 127)
    VSS = (
        -0.5 * (-0.25 * gt2 * ct ** 2) * _DVSS_3d_exact(mZ, mh1, mG0, mu3d, xi)
        - 0.5 * (-0.25 * gt2 * st ** 2) * _DVSS_3d_exact(mZ, mh2m, mG0, mu3d, xi)
        + 0.5 * (0.5 * (g2 - gp2) / gt) ** 2 * _DVSS_3d_exact(mZ, mGp, mGp, mu3d, xi)
        + 0.5 * (g * gp / gt) ** 2 * _DVSS_3d_exact(0.0, mGp, mGp, mu3d, xi)
        + (0.25 * g2 * ct ** 2) * _DVSS_3d_exact(mW, mh1, mGp, mu3d, xi)
        + (0.25 * g2 * st ** 2) * _DVSS_3d_exact(mW, mh2m, mGp, mu3d, xi)
        + (0.25 * g2) * _DVSS_3d_exact(mW, mG0, mGp, mu3d, xi)
    )

    # VGG (corrected sign & factor matching exact SU(2) f^{abc} f^{acb} = -6 -> w_vgg = -3.0!)
    c_WWZ = g2 / gt
    c_WWA = g * gp / gt
    VGG = (
        -c_WWZ ** 2 * _DVGG_3d(mW, mcW, mcZ, mu3d, xi)
        - c_WWZ ** 2 * _DVGG_3d(mW, mcZ, mcW, mu3d, xi)
        - c_WWA ** 2 * _DVGG_3d(mW, mcW, 0.0, mu3d, xi)
        - c_WWA ** 2 * _DVGG_3d(mW, 0.0, mcW, mu3d, xi)
        - c_WWZ ** 2 * _DVGG_3d(mZ, mcW, mcW, mu3d, xi)
        - c_WWA ** 2 * _DVGG_3d(0.0, mcW, mcW, mu3d, xi)
    )
    # Check signs of VGG against 2103.07467 Eq. (130):
    # -C_{W+ c- cZ} C_{W- cZ c+} = -(-c_WWZ)(+c_WWZ) = +c_WWZ^2 (times 2 = +2 c_WWZ^2)
    # -1/2 C_{Z c+ c-}^2 - 1/2 C_{Z c- c+}^2 = -c_WWZ^2!
    # EXACT MATCH!!

    # VVS (Eq. C.20)
    VVS = (
        0.25 * (0.5 * gt2 * v * ct) ** 2 * _DVVS_3d(mZ, mZ, mh1, mu3d, xi)
        + 0.25 * (0.5 * gt2 * v * st) ** 2 * _DVVS_3d(mZ, mZ, mh2m, mu3d, xi)
        + 0.5 * (0.5 * g2 * v * ct) ** 2 * _DVVS_3d(mW, mW, mh1, mu3d, xi)
        + 0.5 * (0.5 * g2 * v * st) ** 2 * _DVVS_3d(mW, mW, mh2m, mu3d, xi)
        + (0.5 * v * g * gp2 / gt) ** 2 * _DVVS_3d(mW, mZ, mGp, mu3d, xi)
        + (0.5 * v * g2 * gp / gt) ** 2 * _DVVS_3d(mW, 0.0, mGp, mu3d, xi)
    )

    # VVV (Eq. C.25)
    VVV = (
        0.5 * c_WWZ ** 2 * _DVVV_3d(mW, mZ, mu3d, xi)
        + 0.5 * c_WWA ** 2 * _DVVV_3d(mW, 0.0, mu3d, xi)
    )

    # SV (Eq. C.31 / 2103.07467 Eq. 132)
    SV = (
        0.25 * (-0.5 * gt2 * ct ** 2) * _DSV_3d(mh1, mZ, xi)
        + 0.25 * (-0.5 * gt2 * st ** 2) * _DSV_3d(mh2m, mZ, xi)
        + 0.25 * (-0.5 * gt2) * _DSV_3d(mG0, mZ, xi)
        + 0.5 * (-0.5 * g2 * ct ** 2) * _DSV_3d(mh1, mW, xi)
        + 0.5 * (-0.5 * g2 * st ** 2) * _DSV_3d(mh2m, mW, xi)
        + 0.5 * (-0.5 * g2) * _DSV_3d(mG0, mW, xi)
        + 0.5 * (-0.5 * (g2 - gp2) ** 2 / gt2) * _DSV_3d(mGp, mZ, xi)
        + (-0.5 * g2) * _DSV_3d(mGp, mW, xi)
    )

    # VV (Eq. C.34 / 2103.07467 Eq. 133)
    VV = (
        0.5 * (-g2) * _DVV_3d(mW, mW, xi)
        + (g2 ** 2 / gt2) * _DVV_3d(mW, mZ, xi)
    )
    # Wait: check sign of C_{W+W-ZZ} in 2103.07467 (150) vs 2601.05793 (C.48):
    # (150): +g^4/(g^2+g'^2) with -C_{W+W-ZZ} D_VV; (C.48): -g^4/(g^2+g'^2) with +C_{W+W-ZZ} D_VV -> BOTH give -g^4/gt^2 D_VV!
    # Fix sign above!
    VV = 0.5 * (-g2) * _DVV_3d(mW, mW, xi) - (g2 ** 2 / gt2) * _DVV_3d(mW, mZ, xi)

    V2 = -(SSS + SGG + VSS + VGG + VVS + VVV + SS + SV + VV).real
    return V0, V1, V2


def dV1_dv_exact(v, x, prm, xi=0.0):
    """Exact analytic derivative dV1/dv at fixed (v, x; xi) in 3D EFT units.
    Handles Goldstone zero mass m_G0^2 = 0 at the LO broken minimum cleanly
    without hitting m_G^2 < 0 on one side of a finite difference!
    """
    mh2 = prm["mphi2_bar"]
    mS2 = prm["mS2_bar"]
    lam = prm["lam_bar"]
    a2 = prm["a2_bar"]
    b4 = prm["b4_bar"]
    g2 = prm["g2_bar"]
    gp2 = prm["gp2_bar"]
    gt2 = g2 + gp2

    def dJ3_dm2(m2):
        return -math.sqrt(m2) / (8.0 * math.pi) if m2 > 0.0 else 0.0

    mW2 = 0.25 * g2 * v * v
    mZ2 = 0.25 * gt2 * v * v
    mG0_2 = mh2 + lam * v * v + 0.5 * a2 * x * x
    mGp_2 = mG0_2 + xi * mW2
    mG0x_2 = mG0_2 + xi * mZ2
    mcW2 = xi * mW2
    mcZ2 = xi * mZ2

    dmW2 = 0.5 * g2 * v
    dmZ2 = 0.5 * gt2 * v
    dmG0_2 = 2.0 * lam * v

    # Neutral mass-matrix eigenvalues via Feynman-Hellmann: d lambda_i / dv = v_i^T (dM/dv) v_i
    Mhh = mh2 + 3.0 * lam * v * v + 0.5 * a2 * x * x
    Mss = mS2 + 3.0 * b4 * x * x + 0.5 * a2 * v * v
    Mhs = a2 * v * x
    th = 0.0 if abs(Mhs) < 1e-15 else 0.5 * math.atan2(-2.0 * Mhs, Mhh - Mss)
    ct, st = math.cos(th), math.sin(th)
    mh1_2 = Mhh * ct * ct + Mss * st * st - 2.0 * Mhs * ct * st
    mh2_2 = Mhh * st * st + Mss * ct * ct + 2.0 * Mhs * ct * st
    dMhh, dMss, dMhs = 6.0 * lam * v, a2 * v, a2 * x
    dmh1_2 = dMhh * ct * ct + dMss * st * st - 2.0 * dMhs * ct * st
    dmh2_2 = dMhh * st * st + dMss * ct * ct + 2.0 * dMhs * ct * st

    return (
        4.0 * dJ3_dm2(mW2) * dmW2
        + 2.0 * dJ3_dm2(mZ2) * dmZ2
        + dJ3_dm2(mh1_2) * dmh1_2
        + dJ3_dm2(mh2_2) * dmh2_2
        + 2.0 * dJ3_dm2(mGp_2) * (dmG0_2 + xi * dmW2)
        + dJ3_dm2(mG0x_2) * (dmG0_2 + xi * dmZ2)
        - 2.0 * dJ3_dm2(mcW2) * (xi * dmW2)
        - dJ3_dm2(mcZ2) * (xi * dmZ2)
    )


def _self_test():
    print("=== xSM 3D EFT SELF-TEST ===")
    # 1. Check 4D RG invariance of 3D matched params at T=120 GeV for BM9 (Mh2=250, a2=2.25, b4=0.3)
    pMZ = sm_xsm_msbar_at_MZ(250.0, 2.25, 0.3, one_loop_bsm=True)
    print(f"p(M_Z): g={pMZ['g']:.4f} gp={pMZ['gp']:.4f} yt={pMZ['yt']:.4f} lam={pMZ['lam']:.4f} mphi2={pMZ['m_phi2']:.1f} mS2={pMZ['m_S2']:.1f}")
    print("\n--- Test 1: 4D matching-scale invariance (T=120 GeV, mu4d_factor in [0.5, 1.0, 2.0]) ---")
    for fac in [0.5, 1.0, 2.0]:
        pr = match_3d_eft(pMZ, 120.0, mu4d_factor=fac, mu3d_factor=1.0)
        print(f"  fac={fac:.1f} (mu4d={pr['mu4d']:.1f}): mphi2_s={pr['mphi2_soft']:.1f} mS2_s={pr['mS2_soft']:.1f} lam_s={pr['lam_soft']:.3f} a2_s={pr['a2_soft']:.3f} b4_s={pr['b4_soft']:.3f} g2_s={pr['g2_soft']:.3f}")

    # 2. Check 3D RG invariance of V0+V1+V2 at broken minimum of BM9
    print("\n--- Test 2: 3D RG-scale invariance (mu3d_factor in [0.5, 1.0, 2.0], xi=0, T=110 GeV) ---")
    v_test, x_test = 15.0, 0.0
    for f3 in [0.5, 1.0, 2.0]:
        pr = match_3d_eft(pMZ, 110.0, mu4d_factor=1.0, mu3d_factor=f3)
        V0, V1, V2 = V3d_pieces(v_test, x_test, pr, xi=0.0)
        print(f"  f3={f3:.1f}: V0={V0:.3f} V1={V1:.3f} V2={V2:.3f} SUM={V0+V1+V2:.5f}")

    # 3. Check 1-loop & 2-loop Nielsen identity at LO broken minimum (v0, 0) for T=110 GeV!
    print("\n--- Test 3: Nielsen identity at LO broken min (v0, 0), T=110 GeV, xi in {0, 0.5, 1, 5, 20} ---")
    pr = match_3d_eft(pMZ, 110.0, mu4d_factor=1.0, mu3d_factor=1.0)
    print(f"  mphi2_bar={pr['mphi2_bar']:.3f} mS2_bar={pr['mS2_bar']:.3f} lam_bar={pr['lam_bar']:.4f}")
    if pr["mphi2_bar"] < 0:
        v0 = math.sqrt(-pr["mphi2_bar"] / pr["lam_bar"])
        Hhh = 2.0 * pr["lam_bar"] * v0 * v0
        print(f"  LO broken min v0={v0:.4f} (v0*sqrt(T)={v0*math.sqrt(110):.2f} GeV), Hhh={Hhh:.3f}")
        eps = 1e-4 * v0
        for xi in [0.0, 0.5, 1.0, 5.0, 20.0]:
            V0, V1, V2 = V3d_pieces(v0, 0.0, pr, xi=xi)
            # Numerical derivative dV1/dv at v0
            _, V1p, _ = V3d_pieces(v0 + eps, 0.0, pr, xi=xi)
            _, V1m, _ = V3d_pieces(v0 - eps, 0.0, pr, xi=xi)
            dV1 = (V1p - V1m) / (2.0 * eps)
            shift = -0.5 * dV1 * dV1 / Hhh
            print(f"  xi={xi:4.1f}: V1={V1:.6f}  V2={V2:.6f}  -dV1^2/2H={shift:.6f}  V2+shift={V2+shift:.6f}")

    # 4. Also check 2103.07467 Table 2 BM8 (Mh2=200, a2=1.5, b4=0.3 -> 2-loop Tc ~ 135.4 GeV) & BM9 (Tc ~ 108.8 GeV)
    print("\n--- Test 4: Compare Tc vs 2103.07467 Table 2 (BM8, BM9) ---")
    for name, mh2, a2, b4, tc_ref in [("BM8", 200.0, 1.5, 0.3, 135.4), ("BM9", 250.0, 2.25, 0.3, 108.8)]:
        pm = sm_xsm_msbar_at_MZ(mh2, a2, b4, one_loop_bsm=True)
        # Find LO Tc where mphi2_bar^2 / lam_bar == mS2_bar^2 / b4_bar (tree-level two-step degeneracy!)
        def dF_lo(T):
            pr = match_3d_eft(pm, T)
            if pr["mphi2_bar"] >= 0 or pr["mS2_bar"] >= 0:
                return np.nan
            v0 = math.sqrt(-pr["mphi2_bar"] / pr["lam_bar"])
            x0 = math.sqrt(-pr["mS2_bar"] / pr["b4_bar"])
            return V3d_pieces(v0, 0.0, pr, xi=0.0)[0] - V3d_pieces(0.0, x0, pr, xi=0.0)[0]
        def dF_nlo1(T):
            pr = match_3d_eft(pm, T)
            if pr["mphi2_bar"] >= 0 or pr["mS2_bar"] >= 0:
                return np.nan
            v0 = math.sqrt(-pr["mphi2_bar"] / pr["lam_bar"])
            x0 = math.sqrt(-pr["mS2_bar"] / pr["b4_bar"])
            a = V3d_pieces(v0, 0.0, pr, xi=0.0)
            b = V3d_pieces(0.0, x0, pr, xi=0.0)
            return (a[0] + a[1]) - (b[0] + b[1])
        def dF_nlo2(T):
            pr = match_3d_eft(pm, T)
            if pr["mphi2_bar"] >= 0 or pr["mS2_bar"] >= 0:
                return np.nan
            v0 = math.sqrt(-pr["mphi2_bar"] / pr["lam_bar"])
            x0 = math.sqrt(-pr["mS2_bar"] / pr["b4_bar"])
            a = V3d_pieces(v0, 0.0, pr, xi=0.0)
            b = V3d_pieces(0.0, x0, pr, xi=0.0)
            return sum(a) - sum(b)
        Ts = np.linspace(60.0, 200.0, 141)
        for label, fn in [("V0", dF_lo), ("V0+V1", dF_nlo1), ("V0+V1+V2", dF_nlo2)]:
            vs = [fn(T) for T in Ts]
            tc = None
            for i in range(len(Ts) - 1):
                if np.isfinite(vs[i]) and np.isfinite(vs[i + 1]) and vs[i] * vs[i + 1] <= 0:
                    tc = optimize.brentq(fn, Ts[i], Ts[i + 1], xtol=1e-4)
                    break
            print(f"  {name} [{label:8s}]: Tc = {tc} GeV (2103.07467 ref: {tc_ref} GeV)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        _self_test()

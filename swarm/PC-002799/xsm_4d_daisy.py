#!/usr/bin/env python3
"""
Conventional 4D one-loop Arnold-Espinosa daisy-resummed effective potential
for the Z_2-symmetric xSM in general covariant R_xi gauge, with exact
unexpanded thermal integrals J_B, J_F (no high-T expansion).
Used for direct apples-to-apples gauge-dependence comparison against
the gauge-independent 3D EFT in xsm_3deft.py.
"""
import math
import numpy as np
from xsm_3deft import (
    G_STAR_XSM, M_W, M_Z, M_T, M_H1, N_C, jb_re, jf_re, sm_xsm_msbar_at_MZ
)


def _cw_term(m2, mu2, c_const):
    am2 = abs(m2)
    if am2 < 1e-24:
        return 0.0
    return m2 * m2 * (math.log(am2 / mu2) - c_const) / (64.0 * math.pi ** 2)


def _m32_re(m2):
    return (m2 ** 1.5) if m2 > 0.0 else 0.0


def xsm_4d_masses_sq(h, s, p, xi=0.0):
    """Field-dependent squared masses in R_xi gauge at mu = M_Z (Z2 xSM)."""
    g, gp, yt = p["g"], p["gp"], p["yt"]
    lam, a2, b4 = p["lam"], p["a2"], p["b4"]
    mphi2, mS2 = p["m_phi2"], p["m_S2"]
    g2, gp2 = g * g, gp * gp

    mW2 = 0.25 * g2 * h * h
    mZ2 = 0.25 * (g2 + gp2) * h * h
    mt2 = 0.5 * yt * yt * h * h

    mG0_base = mphi2 + lam * h * h + 0.5 * a2 * s * s
    mGp2 = mG0_base + xi * mW2
    mG02 = mG0_base + xi * mZ2
    mcW2 = xi * mW2
    mcZ2 = xi * mZ2

    Mhh = mphi2 + 3.0 * lam * h * h + 0.5 * a2 * s * s
    Mss = mS2 + 3.0 * b4 * s * s + 0.5 * a2 * h * h
    Mhs = a2 * h * s
    tr = Mhh + Mss
    diff = Mhh - Mss
    disc = math.sqrt(diff * diff + 4.0 * Mhs * Mhs)
    mh1_2 = 0.5 * (tr + disc)
    mh2_2 = 0.5 * (tr - disc)
    return {
        "h1": mh1_2, "h2": mh2_2, "Gp": mGp2, "G0": mG02,
        "W": mW2, "Z": mZ2, "cW": mcW2, "cZ": mcZ2, "t": mt2,
    }


def xsm_4d_debye(p, T):
    """Leading thermal screening masses squared for static bosonic modes."""
    g2, gp2, yt2 = p["g"] ** 2, p["gp"] ** 2, p["yt"] ** 2
    lam, a2, b4 = p["lam"], p["a2"], p["b4"]
    Pi_h = ((3.0 * g2 + gp2) / 16.0 + yt2 / 4.0 + lam / 2.0 + a2 / 24.0) * T * T
    Pi_s = (a2 / 6.0 + b4 / 4.0) * T * T
    Pi_WL = (11.0 / 6.0) * g2 * T * T
    Pi_BL = (11.0 / 6.0) * gp2 * T * T
    return Pi_h, Pi_s, Pi_WL, Pi_BL


def V4d_daisy(h, s, T, p, xi=0.0, mu=None, include_rad=False):
    """
    Conventional 4D Arnold-Espinosa one-loop effective potential in R_xi gauge.
    Note: for photon/Z longitudinal electric modes, diagonalize the 2x2 (W3_L, B_L) matrix!
    When include_rad=True, adds field-independent ideal-gas term for non-modeled light SM d.o.f.
    (total g_* = G_STAR_XSM = 107.75 in massless limit: modeled bosonic = 2(h,s)+3(G)+6(W)+3(Z) = 14,
     modeled fermionic = 12 (top), effective g_modeled = 14 + 7/8*12 = 24.5).
    """
    if mu is None:
        mu = M_Z
    mu2 = mu * mu
    lam, a2, b4 = p["lam"], p["a2"], p["b4"]
    mphi2, mS2 = p["m_phi2"], p["m_S2"]
    g2, gp2 = p["g"] ** 2, p["gp"] ** 2

    V0 = (
        0.5 * mphi2 * h * h + 0.5 * mS2 * s * s
        + 0.25 * lam * h ** 4 + 0.25 * b4 * s ** 4 + 0.25 * a2 * h * h * s * s
    )
    m = xsm_4d_masses_sq(h, s, p, xi=xi)

    # T=0 Coleman-Weinberg (MS-bar): W(6), Z(3), gf_W(2), gf_Z(1), ghosts(-4,-2), h1(1), h2(1), Gp(2), G0(1), top(-12)
    Vcw = (
        _cw_term(m["h1"], mu2, 1.5) + _cw_term(m["h2"], mu2, 1.5)
        + 2.0 * _cw_term(m["Gp"], mu2, 1.5) + _cw_term(m["G0"], mu2, 1.5)
        + 6.0 * _cw_term(m["W"], mu2, 5.0 / 6.0) + 3.0 * _cw_term(m["Z"], mu2, 5.0 / 6.0)
        + 2.0 * _cw_term(m["cW"], mu2, 1.5) + _cw_term(m["cZ"], mu2, 1.5)
        - 4.0 * _cw_term(m["cW"], mu2, 1.5) - 2.0 * _cw_term(m["cZ"], mu2, 1.5)
        - 12.0 * _cw_term(m["t"], mu2, 1.5)
    )
    if T <= 0.0:
        return V0 + Vcw

    T2 = T * T
    T4 = T2 * T2
    pf = T4 / (2.0 * math.pi ** 2)
    # Note: gauge-fixing + ghosts give 2*(J_B(cW) - 2*J_B(cW)) = -2 J_B(cW) and -1 J_B(cZ)
    Vt = pf * (
        jb_re(m["h1"] / T2) + jb_re(m["h2"] / T2)
        + 2.0 * jb_re(m["Gp"] / T2) + jb_re(m["G0"] / T2)
        + 6.0 * jb_re(m["W"] / T2) + 3.0 * jb_re(m["Z"] / T2)
        - 2.0 * jb_re(m["cW"] / T2) - jb_re(m["cZ"] / T2)
        - 12.0 * jf_re(m["t"] / T2)
    )

    # Arnold-Espinosa ring term (static Matsubara zero modes: scalars + longitudinal gauge)
    Pi_h, Pi_s, Pi_WL, Pi_BL = xsm_4d_debye(p, T)
    Mhh = mphi2 + Pi_h + 3.0 * lam * h * h + 0.5 * a2 * s * s
    Mss = mS2 + Pi_s + 3.0 * b4 * s * s + 0.5 * a2 * h * h
    Mhs = a2 * h * s
    disc = math.sqrt((Mhh - Mss) ** 2 + 4.0 * Mhs * Mhs)
    Mh1_2 = 0.5 * (Mhh + Mss + disc)
    Mh2_2 = 0.5 * (Mhh + Mss - disc)
    MGp_2 = m["Gp"] + Pi_h
    MG0_2 = m["G0"] + Pi_h

    MWL_2 = m["W"] + Pi_WL
    # Neutral (W3_L, B_L) 2x2 mass matrix
    a_ = 0.25 * g2 * h * h + Pi_WL
    b_ = 0.25 * gp2 * h * h + Pi_BL
    c_ = -0.25 * p["g"] * p["gp"] * h * h
    d_ = math.sqrt((a_ - b_) ** 2 + 4.0 * c_ * c_)
    MZL_2 = 0.5 * (a_ + b_ + d_)
    MAL_2 = 0.5 * (a_ + b_ - d_)

    Vring = -(T / (12.0 * math.pi)) * (
        (_m32_re(Mh1_2) - _m32_re(m["h1"]))
        + (_m32_re(Mh2_2) - _m32_re(m["h2"]))
        + 2.0 * (_m32_re(MGp_2) - _m32_re(m["Gp"]))
        + (_m32_re(MG0_2) - _m32_re(m["G0"]))
        + 2.0 * (_m32_re(MWL_2) - _m32_re(m["W"]))
        + (_m32_re(MZL_2) - _m32_re(m["Z"]))
        + _m32_re(MAL_2)
    )
    Vrad = -(math.pi ** 2 / 90.0) * (G_STAR_XSM - 24.5) * T4 if include_rad else 0.0
    return V0 + Vcw + Vt + Vring + Vrad


if __name__ == "__main__":
    # Quick gauge-dependence check of V4d_daisy at M_h2=125, a2=1.05, b4=1.0, T=105 GeV
    pMZ = sm_xsm_msbar_at_MZ(125.0, 1.05, 1.0, one_loop_bsm=True)
    for xi in [0.0, 1.0, 5.0, 20.0]:
        vh = V4d_daisy(150.0, 0.0, 105.0, pMZ, xi=xi)
        vs = V4d_daisy(0.0, 90.0, 105.0, pMZ, xi=xi)
        print(f"xi={xi:4.1f}: V(150,0)={vh:.3e}  V(0,90)={vs:.3e}  dV={vh-vs:+.4e}")

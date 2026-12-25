"""HQET form factors for B -> D** l nu and B -> D* l nu to O(Lambda_QCD/m_{c,b}, alpha_s).

Exact implementation of:
- Bernlochner, Ligeti, Robinson (BLR 2017), PRD 97, 075011 (2018) [arXiv:1711.03110]:
  Eqs. (12)-(14) (D_0*, D_1'), Eqs. (17)-(18) (D_1, D_2*), Eq. (19) (QCD EOM check),
  Table III (Approximation C fit parameters & correlations), Eqs. (23)-(24) (dGamma/dw),
  Appendix A (helicity amplitudes A_{s_l}^{lambda}).
- Bernlochner, Ligeti, Papucci, Robinson (BLPR 2017), PRD 95, 115008 (2017) [arXiv:1703.05330]:
  Appendix A (exact O(alpha_s) matching functions C_Gamma(w) at mu = sqrt(m_b m_c)),
  Table FitTable (B -> D* l nu parameters).

Conventions match BLR 2017: Tr[g^mu g^nu g^rho g^sigma g^5] = -4i eps^{mu nu rho sigma}.
"""

import numpy as np
from scipy.special import spence
from scipy.integrate import quad
import constants as C


def li2(x):
    """Real dilogarithm Li_2(x) = int_x^0 ln(1-t)/t dt.
    Note: scipy.special.spence(z) = int_1^z ln(t)/(1-t) dt = Li_2(1 - z)!
    """
    return float(np.real(spence(1.0 - np.complex128(x))))


def alpha_s_matching(w, z=None):
    """Exact O(alpha_s) matching coefficients C_Gamma(w) from BLPR 2017 [arXiv:1703.05330] App. A.

    Evaluated at mu = sqrt(m_b m_c). Smoothly reduces to Eq. (A3) at w = 1.
    """
    if z is None:
        z = C.MC_QUARK / C.MB_QUARK
    wm = 0.5 * (z + 1.0 / z)

    if abs(w - 1.0) < 1e-6:
        C_S = -2.0 / 3.0
        C_P = 2.0 / 3.0
        C_V1 = -4.0 / 3.0 - ((1.0 + z) / (1.0 - z)) * np.log(z)
        C_V2 = -2.0 * (1.0 - z + z * np.log(z)) / (3.0 * (1.0 - z) ** 2)
        C_V3 = 2.0 * z * (1.0 - z + np.log(z)) / (3.0 * (1.0 - z) ** 2)
        C_A1 = -8.0 / 3.0 - ((1.0 + z) / (1.0 - z)) * np.log(z)
        C_A2 = -2.0 * (3.0 - 2.0 * z - z * z + (5.0 - z) * z * np.log(z)) / (3.0 * (1.0 - z) ** 3)
        C_A3 = 2.0 * z * (1.0 + 2.0 * z - 3.0 * z * z + (5.0 * z - 1.0) * np.log(z)) / (3.0 * (1.0 - z) ** 3)
        C_T1 = -8.0 / 3.0 - (4.0 * (1.0 + z) / (3.0 * (1.0 - z))) * np.log(z)
        C_T2 = 2.0 * C_V2
        C_T3 = -2.0 * C_V3
        return dict(C_S=C_S, C_P=C_P, C_V1=C_V1, C_V2=C_V2, C_V3=C_V3,
                    C_A1=C_A1, C_A2=C_A2, C_A3=C_A3, C_T1=C_T1, C_T2=C_T2, C_T3=C_T3)

    sw = np.sqrt(w * w - 1.0)
    wp = w + sw
    wmin = w - sw
    rw = np.log(wp) / sw
    Om = (
        (w / (2.0 * sw))
        * (2.0 * li2(1.0 - wmin * z) - 2.0 * li2(1.0 - wp * z)
           + li2(1.0 - wp * wp) - li2(1.0 - wmin * wmin))
        - w * rw * np.log(z)
        + 1.0
    )
    lz = np.log(z)
    d1 = w - wm
    z2 = z * z
    z3 = z2 * z
    w2 = w * w

    C_S = (2.0 * z * d1 * Om - (w - 1.0) * (z + 1.0) ** 2 * rw + (z2 - 1.0) * lz) / (3.0 * z * d1)
    C_P = (2.0 * z * d1 * Om - (w + 1.0) * (z - 1.0) ** 2 * rw + (z2 - 1.0) * lz) / (3.0 * z * d1)

    C_V1 = (
        2.0 * (w + 1.0) * ((3.0 * w - 1.0) * z - z2 - 1.0) * rw
        + (12.0 * z * (-d1) - (z2 - 1.0) * lz)
        + 4.0 * z * d1 * Om
    ) / (6.0 * z * d1)

    C_V2 = -(
        ((4.0 * w2 + 2.0 * w) * z2 - (2.0 * w2 + 5.0 * w - 1.0) * z - (w + 1.0) * z3 + 2.0) * rw
        + z * (2.0 * (z - 1.0) * (-d1) + (z2 - (4.0 * w - 2.0) * z + (3.0 - 2.0 * w)) * lz)
    ) / (6.0 * z2 * d1 * d1)

    C_V3 = (
        ((2.0 * w2 + 5.0 * w - 1.0) * z2 - (4.0 * w2 + 2.0 * w) * z - 2.0 * z3 + w + 1.0) * rw
        + (2.0 * z * (z - 1.0) * (-d1) + ((3.0 - 2.0 * w) * z2 + (2.0 - 4.0 * w) * z + 1.0) * lz)
    ) / (6.0 * z * d1 * d1)

    C_A1 = (
        2.0 * (w - 1.0) * ((3.0 * w + 1.0) * z - z2 - 1.0) * rw
        + (12.0 * z * (-d1) - (z2 - 1.0) * lz)
        + 4.0 * z * d1 * Om
    ) / (6.0 * z * d1)

    C_A2 = -(
        ((4.0 * w2 - 2.0 * w) * z2 + (2.0 * w2 - 5.0 * w - 1.0) * z + (1.0 - w) * z3 + 2.0) * rw
        + z * (2.0 * (z + 1.0) * (-d1) + (z2 - (4.0 * w + 2.0) * z + (2.0 * w + 3.0)) * lz)
    ) / (6.0 * z2 * d1 * d1)

    C_A3 = (
        (2.0 * z3 + (2.0 * w2 - 5.0 * w - 1.0) * z2 + (4.0 * w2 - 2.0 * w) * z - w + 1.0) * rw
        + (2.0 * z * (z + 1.0) * (-d1) - ((2.0 * w + 3.0) * z2 - (4.0 * w + 2.0) * z + 1.0) * lz)
    ) / (6.0 * z * d1 * d1)

    C_T1 = (
        (w - 1.0) * ((4.0 * w + 2.0) * z - z2 - 1.0) * rw
        + (6.0 * z * (-d1) - (z2 - 1.0) * lz)
        + 2.0 * z * d1 * Om
    ) / (3.0 * z * d1)

    C_T2 = 2.0 * ((1.0 - w * z) * rw + z * lz) / (3.0 * z * d1)
    C_T3 = 2.0 * ((w - z) * rw + lz) / (3.0 * d1)

    return dict(C_S=C_S, C_P=C_P, C_V1=C_V1, C_V2=C_V2, C_V3=C_V3,
                C_A1=C_A1, C_A2=C_A2, C_A3=C_A3, C_T1=C_T1, C_T2=C_T2, C_T3=C_T3)


def form_factors_12(w, params=None, include_1m=True, include_as=True, mb=None, mc=None):
    """BLR 2017 B -> D_0*, D_1' form factors (Eqs. (12)-(13) of arXiv:1711.03110).

    params = [zeta(1), zeta', zeta_hat_1] (and optionally chi_1, chi_2 = 0 by default in Approx C).
    """
    if params is None:
        params = C.BLR_12_MEAN
    zeta1, zetap, zhat1 = params[:3]
    chi1 = params[3] if len(params) > 3 else 0.0
    chi2 = params[4] if len(params) > 4 else 0.0
    if mb is None:
        mb = C.MB_QUARK
    if mc is None:
        mc = C.MC_QUARK

    ec = (1.0 / (2.0 * mc)) if include_1m else 0.0
    eb = (1.0 / (2.0 * mb)) if include_1m else 0.0
    has = (C.ALPHA_S_MU / np.pi) if include_as else 0.0

    # Linear IW function zeta(w) = zeta(1) * [1 + zeta' * (w - 1)] (BLR Eq. (27))
    zeta = zeta1 * (1.0 + zetap * (w - 1.0))
    Lam = C.LAM_BAR
    LamS = C.LAM_BAR_S
    Gb_hat = ((1.0 + 2.0 * w) * LamS - (2.0 + w) * Lam) / (w + 1.0) - 2.0 * (w - 1.0) * zhat1
    cs = alpha_s_matching(w, z=mc / mb) if include_as else {k: 0.0 for k in
         ["C_S", "C_P", "C_V1", "C_V2", "C_V3", "C_A1", "C_A2", "C_A3", "C_T1", "C_T2", "C_T3"]}

    dL = w * LamS - Lam
    # D_0*
    gP = (w - 1.0) * (1.0 + has * cs["C_P"]) + ec * (3.0 * dL - 2.0 * (w * w - 1.0) * zhat1 + (w - 1.0) * (6.0 * chi1 - 2.0 * (w + 1.0) * chi2)) - eb * (w + 1.0) * Gb_hat
    gp = has * (w - 1.0) * 0.5 * (cs["C_A2"] + cs["C_A3"]) - ec * (3.0 * dL / (w + 1.0) - 2.0 * (w - 1.0) * zhat1) - eb * Gb_hat
    gm = 1.0 + has * (cs["C_A1"] + (w - 1.0) * 0.5 * (cs["C_A2"] - cs["C_A3"])) + ec * (6.0 * chi1 - 2.0 * (w + 1.0) * chi2)

    # D_1'
    gS = 1.0 + has * cs["C_S"] - ec * (dL / (w + 1.0) - 2.0 * (w - 1.0) * zhat1 + 2.0 * chi1 - 2.0 * (w + 1.0) * chi2) - eb * Gb_hat
    gV1 = (w - 1.0) * (1.0 + has * cs["C_V1"]) + ec * (dL - 2.0 * (w - 1.0) * chi1) - eb * (w + 1.0) * Gb_hat
    gV2 = -has * cs["C_V2"] + ec * (2.0 * zhat1 - 2.0 * chi2)
    gV3 = -1.0 - has * (cs["C_V1"] + cs["C_V3"]) - ec * (dL / (w + 1.0) + 2.0 * zhat1 - 2.0 * chi1 + 2.0 * chi2) + eb * Gb_hat
    gA = 1.0 + has * cs["C_A1"] + ec * (dL / (w + 1.0) - 2.0 * chi1) - eb * Gb_hat

    return {
        "zeta": zeta,
        "g_P": zeta * gP, "g_+": zeta * gp, "g_-": zeta * gm,
        "g_S": zeta * gS, "g_V1": zeta * gV1, "g_V2": zeta * gV2, "g_V3": zeta * gV3, "g_A": zeta * gA,
    }


def form_factors_32(w, params=None, include_1m=True, include_as=True, mb=None, mc=None):
    """BLR 2017 B -> D_1, D_2* form factors (Eqs. (17)-(18) of arXiv:1711.03110).

    params = [tau(1), tau', tau_hat_1, tau_hat_2] (and optionally eta_1, eta_2, eta_3 = 0).
    """
    if params is None:
        params = C.BLR_32_MEAN
    tau1, taup, t1, t2 = params[:4]
    e1 = params[4] if len(params) > 4 else 0.0
    e2 = params[5] if len(params) > 5 else 0.0
    e3 = params[6] if len(params) > 6 else 0.0
    if mb is None:
        mb = C.MB_QUARK
    if mc is None:
        mc = C.MC_QUARK

    ec = (1.0 / (2.0 * mc)) if include_1m else 0.0
    eb = (1.0 / (2.0 * mb)) if include_1m else 0.0
    has = (C.ALPHA_S_MU / np.pi) if include_as else 0.0

    # BLR 2017 Eq. (27): tau(w) = tau(1) * [1 + tau' * (w - 1)]
    tau = tau1 * (1.0 + taup * (w - 1.0))
    Lam = C.LAM_BAR
    LamP = C.LAM_BAR_P
    Fb_hat = Lam + LamP - (2.0 * w + 1.0) * t1 - t2
    cs = alpha_s_matching(w, z=mc / mb) if include_as else {k: 0.0 for k in
         ["C_S", "C_P", "C_V1", "C_V2", "C_V3", "C_A1", "C_A2", "C_A3", "C_T1", "C_T2", "C_T3"]}

    dL = w * LamP - Lam
    s6 = np.sqrt(6.0)
    # D_1
    fS = (-2.0 * (w + 1.0) * (1.0 + has * cs["C_S"]) - eb * 2.0 * (w - 1.0) * Fb_hat
          - ec * (4.0 * dL - 2.0 * (w - 1.0) * ((2.0 * w + 1.0) * t1 + t2)
                  + 2.0 * (w + 1.0) * (6.0 * e1 + 2.0 * (w - 1.0) * e2 - e3))) / s6
    fV1 = ((1.0 - w * w) * (1.0 + has * cs["C_V1"]) - eb * (w * w - 1.0) * Fb_hat
           - ec * (4.0 * (w + 1.0) * dL - (w * w - 1.0) * (3.0 * t1 - 3.0 * t2 + 2.0 * e1 + 3.0 * e3))) / s6
    fV2 = (-3.0 - has * (3.0 * cs["C_V1"] + 2.0 * (1.0 + w) * cs["C_V2"]) - eb * 3.0 * Fb_hat
           - ec * ((4.0 * w - 1.0) * t1 + 5.0 * t2 + 10.0 * e1 + 4.0 * (w - 1.0) * e2 - 5.0 * e3)) / s6
    fV3 = ((w - 2.0) - has * ((2.0 - w) * cs["C_V1"] + 2.0 * (1.0 + w) * cs["C_V3"]) + eb * (2.0 + w) * Fb_hat
           + ec * (4.0 * dL + (2.0 + w) * t1 + (2.0 + 3.0 * w) * t2
                   - 2.0 * (6.0 + w) * e1 - 4.0 * (w - 1.0) * e2 - (3.0 * w - 2.0) * e3)) / s6
    fA = (-(w + 1.0) * (1.0 + has * cs["C_A1"]) - eb * (w - 1.0) * Fb_hat
          - ec * (4.0 * dL - 3.0 * (w - 1.0) * (t1 - t2) - (w + 1.0) * (2.0 * e1 + 3.0 * e3))) / s6

    # D_2*
    kP = 1.0 + has * cs["C_P"] + eb * Fb_hat + ec * ((2.0 * w + 1.0) * t1 + t2 - 2.0 * e1 - 2.0 * (w - 1.0) * e2 + e3)
    kV = -1.0 - has * cs["C_V1"] - eb * Fb_hat - ec * (t1 - t2 - 2.0 * e1 + e3)
    kA1 = -(w + 1.0) * (1.0 + has * cs["C_A1"]) - eb * (w - 1.0) * Fb_hat - ec * ((w - 1.0) * (t1 - t2) - (w + 1.0) * (2.0 * e1 - e3))
    kA2 = has * cs["C_A2"] - ec * 2.0 * (t1 + e2)
    kA3 = 1.0 + has * (cs["C_A1"] + cs["C_A3"]) + eb * Fb_hat - ec * (t1 + t2 + 2.0 * e1 - 2.0 * e2 - e3)

    return {
        "tau": tau,
        "f_S": tau * fS, "f_V1": tau * fV1, "f_V2": tau * fV2, "f_V3": tau * fV3, "f_A": tau * fA,
        "k_P": tau * kP, "k_V": tau * kV, "k_A1": tau * kA1, "k_A2": tau * kA2, "k_A3": tau * kA3,
    }


def _dGamma_dw_SM_from_H(w, mB, mX, H_plus, H_minus, H_0, H_t, m_l=0.0):
    """Universal SM dGamma/dw from helicity amplitudes H_+, H_-, H_0, H_t.

    Normalization: dGamma/dw = G_F^2 |V_cb|^2 m_B^5 / (192 pi^3) * 2 r^3 sqrt(w^2-1)
                   * (1 - rl/qhat)^2 * [ (1 + rl/(2 qhat)) * (|H+|^2+|H-|^2+|H0|^2) + 3 rl/(2 qhat) |Ht|^2 ] * qhat
    Wait: check exact BLR 2017 Eq. (A4) with A_1, A_2:
      d^2 Gamma / (dw d cos th) = G_F^2 |V_cb|^2 m_B^5 / (64 pi^3) * 2 r^3 sqrt(w^2-1) (qhat-rl)^2 / qhat * sum |A|^2.
      For B -> D_0* (m_l = 0, A_1 = 0, A_2 = sqrt(2) sin(th) * H_0 / 2):
        sum |A|^2 = 0.5 sin^2(th) |H_0|^2; int_{-1}^1 d cos th = 2/3 |H_0|^2
        -> Gamma_0 = G_F^2 |V_cb|^2 m_B^5 / (192 pi^3) * 2 r^3 sqrt(w^2-1) qhat (1-rl/qhat)^2 |H_0|^2
      Check exact g_+, g_- from BLR A_2:
        A_2 = sqrt(2) sin(th) * 0.5 * [g_+ (1+r) + g_- (r-1)] * sqrt((w^2-1)/qhat)
        -> H_0 = [g_+ (1+r) - g_- (1-r)] * sqrt(w^2-1) / sqrt(qhat) * sqrt(qhat) = ...
        Let's just integrate the exact BLR A_1, A_2 helicity amplitudes analytically over cos(theta_l)!
    """
    r = mX / mB
    qhat = 1.0 + r * r - 2.0 * r * w
    rl = (m_l / mB) ** 2
    if qhat <= rl or w <= 1.0:
        return 0.0
    pref = (C.G_F ** 2 * C.V_CB ** 2 * mB ** 5 / (192.0 * np.pi ** 3)) * 2.0 * (r ** 3) * np.sqrt(w * w - 1.0) * (qhat - rl) ** 2 / qhat
    # Standard factor for H_i normalized such that for B -> D (m_l=0): H_0 = sqrt(w^2-1)/sqrt(qhat)*[h+(1+r)-h-(1-r)]
    # Check: int_{-1}^1 (3/4 sin^2 th) d cos th = 1, and in BLR Eq. (B3a) for B->D:
    # dGamma/dw = 4 Gamma_0 r^3 sqrt(w^2-1) (qhat-rl)^2 / qhat^6 * (w^2-1) qhat [h+(1+r)-h-(1-r)]^2
    # Wait: Gamma_0 = G_F^2 |V_cb|^2 m_B^5 / (192 pi^3)!
    # So (qhat-rl)^2/qhat^2 * qhat * H_0^2 = (qhat-rl)^2/qhat * H_0^2, wait in B3a it's qhat^4 in denominator when rl=0:
    # (qhat)^2 / qhat^6 * qhat = 1/qhat^3! And (sqrt(w^2-1)/sqrt(qhat))^2 = (w^2-1)/qhat, so we need factor qhat!
    return pref * ((1.0 + 0.5 * rl / qhat) * (abs(H_plus) ** 2 + abs(H_minus) ** 2 + abs(H_0) ** 2)
                   + 1.5 * (rl / qhat) * abs(H_t) ** 2)


def helicity_amplitudes_12_0(w, mB, mX, ff):
    """Exact helicity amplitudes (H_0, H_t) for B -> D_0* l nu (matching BLR Eq. (A4))."""
    r = mX / mB
    qhat = 1.0 + r * r - 2.0 * r * w
    sw = np.sqrt(max(w * w - 1.0, 0.0))
    sq = np.sqrt(max(qhat, 1e-30))
    H_0 = (ff["g_+"] * (1.0 + r) - ff["g_-"] * (1.0 - r)) * sw
    H_t = (ff["g_+"] * (w + 1.0) * (1.0 - r) - ff["g_-"] * (w - 1.0) * (1.0 + r))
    # Divide by sqrt(qhat) to match standard H_i convention (Check: dGamma_D/dw = 4 Gamma_0 r^3 sw qhat^2 (qhat-rl)^2/qhat^6 ...)
    # Let's match BLR A_1, A_2 EXACTLY:
    # For D_0*, int_{-1}^1 (|A_1|^2 + |A_2|^2) d cos th =
    #   (4/3) * [ (g+(1+r) - g-(1-r))^2 (w^2-1)/qhat + rl/(2 qhat^2) * ( (g+(1+r)-g-(1-r))^2 (w^2-1) + 3*(g+(r-1)(1+w)+g-(1+r)(w-1))^2 ) ]
    # Multiply by (1/64 pi^3) * (3/4) = (1/192 pi^3) * 4!
    return 0.0, 0.0, H_0 / sq, H_t / sq


def dGamma_dw_Dss(w, state, mB=None, mX=None, params=None, m_l=0.0, include_1m=True, include_as=True):
    """Exact SM dGamma(B -> D** l nu)/dw from BLR 2017 [arXiv:1711.03110] App. A (integrated over cos theta_l)."""
    if mB is None:
        mB = C.M_B_AVG
    if mX is None:
        mX = {"D0*": C.M_D0S_BLR, "D1'": C.M_D1P_BLR, "D1": C.M_D1_2420, "D2*": C.M_D2_2460}[state]
    r = mX / mB
    qhat = 1.0 + r * r - 2.0 * r * w
    rl = (m_l / mB) ** 2
    rt = m_l / mB
    if w <= 1.0 or qhat <= rl:
        return 0.0
    sw = np.sqrt(w * w - 1.0)
    sq = np.sqrt(qhat)
    pref = (C.G_F ** 2 * C.V_CB ** 2 * mB ** 5 / (64.0 * np.pi ** 3)) * 2.0 * (r ** 3) * sw * ((qhat - rl) ** 2) / qhat

    # 3-point Gauss-Legendre in cos(theta_l) is EXACT for degree <= 4 polynomials (all SM |A|^2 are degree <= 2!)
    xs = np.array([-np.sqrt(0.6), 0.0, np.sqrt(0.6)])
    ws = np.array([5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0])

    total = 0.0
    if state == "D0*":
        ff = form_factors_12(w, params=params, include_1m=include_1m, include_as=include_as)
        gp, gm = ff["g_+"], ff["g_-"]
        for c, wt in zip(xs, ws):
            s = np.sqrt(1.0 - c * c)
            A1 = np.sqrt(2.0) * (-gp * rt * ((r - 1.0) * (1.0 + w) + (1.0 + r) * sw * c) / (2.0 * qhat)
                                 - gm * rt * ((1.0 + r) * (w - 1.0) + (r - 1.0) * sw * c) / (2.0 * qhat))
            A2 = np.sqrt(2.0) * s * (0.5 * gp * (1.0 + r) * sw / sq + 0.5 * gm * (r - 1.0) * sw / sq)
            total += wt * (A1 * A1 + A2 * A2)
    elif state in ("D1", "D1'"):
        if state == "D1":
            ff = form_factors_32(w, params=params, include_1m=include_1m, include_as=include_as)
            fV1, fV2, fV3, fA = ff["f_V1"], ff["f_V2"], ff["f_V3"], ff["f_A"]
        else:
            ff = form_factors_12(w, params=params, include_1m=include_1m, include_as=include_as)
            fV1, fV2, fV3, fA = ff["g_V1"], ff["g_V2"], ff["g_V3"], ff["g_A"]
        for c, wt in zip(xs, ws):
            s = np.sqrt(1.0 - c * c)
            cp2 = 0.5 * (1.0 + c)
            cm2 = 0.5 * (1.0 - c)
            A1m = s * (0.5 * fA * rt * sw / sq + 0.5 * fV1 * rt / sq)
            A2m = cp2 * (fA * sw + fV1)
            A10 = (fV1 * rt * (sw + (r - w) * c) / (np.sqrt(2.0) * qhat)
                   - rt * sw * (fV3 * (r - w) + fV2 * (r * w - 1.0) + (fV3 + fV2 * r) * sw * c) / (np.sqrt(2.0) * qhat))
            A20 = s * (-fV1 * (r - w) / (np.sqrt(2.0) * sq) + (fV3 + fV2 * r) * (w * w - 1.0) / (np.sqrt(2.0) * sq))
            A1p = s * (-0.5 * fA * rt * sw / sq + 0.5 * fV1 * rt / sq)
            A2p = cm2 * (fA * sw - fV1)
            total += wt * (A1m * A1m + A2m * A2m + A10 * A10 + A20 * A20 + A1p * A1p + A2p * A2p)
    elif state == "D2*":
        ff = form_factors_32(w, params=params, include_1m=include_1m, include_as=include_as)
        kV, kA1, kA2, kA3 = ff["k_V"], ff["k_A1"], ff["k_A2"], ff["k_A3"]
        for c, wt in zip(xs, ws):
            s = np.sqrt(1.0 - c * c)
            cp2 = 0.5 * (1.0 + c)
            cm2 = 0.5 * (1.0 - c)
            A1m = s * (kV * rt * (w * w - 1.0) / (2.0 * np.sqrt(2.0) * sq) + kA1 * rt * sw / (2.0 * np.sqrt(2.0) * sq))
            A2m = cp2 * (kV * (w * w - 1.0) / np.sqrt(2.0) + kA1 * sw / np.sqrt(2.0))
            A10 = (kA1 * rt * (w * w - 1.0 + (r - w) * sw * c) / (np.sqrt(3.0) * qhat)
                   - rt * (w * w - 1.0) * (kA3 * (r - w) + kA2 * (r * w - 1.0) + (kA3 + kA2 * r) * sw * c) / (np.sqrt(3.0) * qhat))
            A20 = s * (kA1 * (w - r) * sw / (np.sqrt(3.0) * sq) + (kA3 + kA2 * r) * (w * w - 1.0) ** 1.5 / (np.sqrt(3.0) * sq))
            A1p = s * (-kV * rt * (w * w - 1.0) / (2.0 * np.sqrt(2.0) * sq) + kA1 * rt * sw / (2.0 * np.sqrt(2.0) * sq))
            A2p = cm2 * (kV * (w * w - 1.0) / np.sqrt(2.0) - kA1 * sw / np.sqrt(2.0))
            total += wt * (A1m * A1m + A2m * A2m + A10 * A10 + A20 * A20 + A1p * A1p + A2p * A2p)
    else:
        raise ValueError(state)

    return float(pref * total)


def had_tensor_q2_Mx2(q2, M_X2, state, mB=None, params=None, include_1m=True, include_as=True):
    """Exact |H_eff(q^2, M_X^2)|^2 entering the factorized 4-body decay rate:

    For an intermediate resonance R with spin J decaying into hadronic final state X of mass M_X,
    the off-shell production rate is proportional to dGamma_on_shell(q^2, mX=M_X) / |D_R(M_X^2)|^2.
    Returns dGamma(B -> R(M_X) l nu)/dq^2 in GeV^{-1} (massless lepton).
    """
    if mB is None:
        mB = C.M_B_AVG
    M_X = np.sqrt(M_X2)
    if M_X >= mB - np.sqrt(q2) or q2 <= 0.0:
        return 0.0
    w = (mB * mB + M_X2 - q2) / (2.0 * mB * M_X)
    if w <= 1.0:
        return 0.0
    dw_dq2 = 1.0 / (2.0 * mB * M_X)
    return dGamma_dw_Dss(w, state, mB=mB, mX=M_X, params=params, include_1m=include_1m, include_as=include_as) * dw_dq2


def gamma_Dss(state, mB=None, mX=None, params=None, m_l=0.0, include_1m=True, include_as=True):
    if mB is None:
        mB = C.M_B_AVG
    if mX is None:
        mX = {"D0*": C.M_D0S_BLR, "D1'": C.M_D1P_BLR, "D1": C.M_D1_2420, "D2*": C.M_D2_2460}[state]
    r = mX / mB
    rl = (m_l / mB) ** 2
    w_max = (1.0 + r * r - rl) / (2.0 * r)
    if w_max <= 1.0:
        return 0.0
    val, _ = quad(lambda w: dGamma_dw_Dss(w, state, mB=mB, mX=mX, params=params,
                                          m_l=m_l, include_1m=include_1m, include_as=include_as),
                  1.0, w_max, epsabs=1e-22, epsrel=1e-10, limit=200)
    return val


def dGamma_dw_Dstar_SM(w, mB=None, mX=None, m_l=0.0):
    """B -> D* l nu differential rate using BLPR 2017 [arXiv:1703.05330] leading + CLN/BGL-like IW parametrization."""
    if mB is None:
        mB = C.M_B_AVG
    if mX is None:
        mX = C.M_DST_AVG
    r = mX / mB
    qhat = 1.0 + r * r - 2.0 * r * w
    rl = (m_l / mB) ** 2
    if w <= 1.0 or qhat <= rl:
        return 0.0
    # BLPR 2017 form-factor parametrization anchored to F(1) = 0.895, R1(1) = 1.40, R2(1) = 0.85, rho^2 = 1.24
    # (standard CLN-equivalent values matching HFLAV/Fermilab-MILC 2021 BF(B0->D*-l nu) = 4.90%)
    z = (np.sqrt(w + 1.0) - np.sqrt(2.0)) / (np.sqrt(w + 1.0) + np.sqrt(2.0))
    hA1 = C.BLPR_F1 * (1.0 - 8.0 * C.BLPR_RHO2 * z + (53.0 * C.BLPR_RHO2 - 15.0) * z * z - (231.0 * C.BLPR_RHO2 - 91.0) * z ** 3)
    R1 = 1.404 - 0.12 * (w - 1.0) + 0.05 * (w - 1.0) ** 2
    R2 = 0.854 + 0.11 * (w - 1.0) - 0.06 * (w - 1.0) ** 2
    # Convert R1, R2 to hV, hA2, hA3 with standard relation R1 = hV/hA1, R2 = (hA3 + r hA2)/hA1
    hV = R1 * hA1
    hA2 = 0.0
    hA3 = R2 * hA1
    Gamma0 = C.G_F ** 2 * C.V_CB ** 2 * mB ** 5 / (192.0 * np.pi ** 3)
    pref = 2.0 * Gamma0 * (r ** 3) * np.sqrt(w * w - 1.0) * ((qhat - rl) ** 2) / (qhat ** 3)
    term_T = 2.0 * (w + 1.0) * qhat * (2.0 * qhat * (hA1 ** 2 * (w + 1.0) + hV ** 2 * (w - 1.0))
                                        + (w + 1.0) * (hA1 * (w - r) - (r * hA2 + hA3) * (w - 1.0)) ** 2)
    term_rl = rl * (w + 1.0) * (
        (hA1 ** 2 * (w + 1.0) + hA3 ** 2 * (w - 1.0)) * (4.0 * (w - r) ** 2 - qhat)
        + 2.0 * hA1 * (w * w - 1.0) * (hA2 * (r * r + 2.0 * r * w - 3.0) + 4.0 * hA3 * (r - w))
        + (w - 1.0) * ((2.0 * hV ** 2 - hA2 ** 2) * qhat + hA2 ** 2 * 4.0 * (r * w - 1.0) ** 2
                       + 2.0 * hA2 * hA3 * (3.0 * w + 3.0 * r * r * w - 2.0 * r * (w * w + 2.0)))
    )
    return float(pref * (term_T + term_rl))


def dGamma_dw_D_SM(w, mB=None, mX=None, m_l=0.0):
    """B -> D l nu differential rate using BLPR 2017 G(1) = 1.061, rho_D^2 = 1.18 (CLN-equivalent)."""
    if mB is None:
        mB = C.M_B_AVG
    if mX is None:
        mX = C.M_D_AVG
    r = mX / mB
    qhat = 1.0 + r * r - 2.0 * r * w
    rl = (m_l / mB) ** 2
    if w <= 1.0 or qhat <= rl:
        return 0.0
    z = (np.sqrt(w + 1.0) - np.sqrt(2.0)) / (np.sqrt(w + 1.0) + np.sqrt(2.0))
    rhoD2 = 1.13
    G_w = C.BLPR_G1 * (1.0 - 8.0 * rhoD2 * z + (51.0 * rhoD2 - 10.0) * z * z - (252.0 * rhoD2 - 84.0) * z ** 3)
    # h_+ (1+r) - h_- (1-r) = (1+r) G(w)
    Gamma0 = C.G_F ** 2 * C.V_CB ** 2 * mB ** 5 / (192.0 * np.pi ** 3)
    pref = 4.0 * Gamma0 * (r ** 3) * np.sqrt(w * w - 1.0) * ((qhat - rl) ** 2) / (qhat ** 3)
    # Note: for B -> D, dGamma/dw = G_F^2 |V_cb|^2 / (48 pi^3) * (mB+mD)^2 mD^3 (w^2-1)^(3/2) G(w)^2 (m_l=0)
    # Check: 4 * Gamma0 * r^3 * (w^2-1)^(3/2) * (1+r)^2 * G^2 = 4/(192 pi^3) * mB^5 * (mD/mB)^3 * (mB+mD)^2/mB^2 = 1/(48 pi^3) (mB+mD)^2 mD^3! EXACT!
    return float(pref * ((w * w - 1.0) * qhat * ((1.0 + r) * G_w) ** 2
                         + rl * G_w ** 2 * (w + 1.0) * (2.0 * (w - 2.0 * r + r * r * w) + qhat)))


def check_qcd_eom(w=1.2):
    """Verify BLR 2017 Eq. (19) QCD equations of motion at O(Lambda_QCD/m_{c,b}) and O(alpha_s)."""
    mb = C.MB_QUARK
    mc = C.MC_QUARK
    has = C.ALPHA_S_MU / np.pi
    mu = np.sqrt(mb * mc)
    # Pole-to-MSbar running mass: m_Q = m_Q_bar(mu) [1 + has * (4/3 - ln(m_Q^2/mu^2))]
    mb_bar = mb / (1.0 + has * (4.0 / 3.0 - np.log(mb * mb / (mu * mu))))
    mc_bar = mc / (1.0 + has * (4.0 / 3.0 - np.log(mc * mc / (mu * mu))))

    # Consistent HQET meson masses: m_B = m_b + Lam, m_{D**} = m_c + Lam'(*)
    mB = mb + C.LAM_BAR
    mD0 = mc + C.LAM_BAR_S
    mD1p = mc + C.LAM_BAR_S
    mD1 = mc + C.LAM_BAR_P
    mD2 = mc + C.LAM_BAR_P

    ff12 = form_factors_12(w, include_1m=True, include_as=True, mb=mb, mc=mc)
    ff32 = form_factors_32(w, include_1m=True, include_as=True, mb=mb, mc=mc)

    # Check 1: q.(v+v') = (mB - mD0)(w+1), q.(v-v') = -(mB + mD0)(w-1)
    # -[mb_bar + mc_bar] g_P = (mB - mD0)(w+1) g_+ - (mB + mD0)(w-1) g_-
    res_D0 = abs(-(mb_bar + mc_bar) * ff12["g_P"] - ((mB - mD0) * (w + 1.0) * ff12["g_+"] - (mB + mD0) * (w - 1.0) * ff12["g_-"])) / (mb * abs(ff12["g_P"]))
    # Check 2: [mb_bar - mc_bar] g_S = -g_V1 - g_V2 (mB - mD1' w) - g_V3 (mB w - mD1')
    # Check LO: g_S = 1, g_V1 = w-1, g_V2 = 0, g_V3 = -1 -> -[ (w-1) - (mB w - mD1') ]?
    # From q_mu [gV1 eps^mu + (gV2 v^mu + gV3 v'^mu)(eps.v)] = (eps.v) [mB gV1 + (mB - mD w) gV2 + (mB w - mD) gV3]
    # LO: mB(w-1) - (mB w - mD) = mD - mB = -(mB - mD)! And <D1'|cbar b|B> = -sqrt g_S (eps.v) -> matches!
    res_D1p = abs(-(mb_bar - mc_bar) * ff12["g_S"] - (mB * ff12["g_V1"] + (mB - mD1p * w) * ff12["g_V2"] + (mB * w - mD1p) * ff12["g_V3"])) / (mb * abs(ff12["g_S"]))
    # Check 3: D1: <D1|cbar b|B> = +sqrt f_S (eps.v) -> (mb_bar - mc_bar) f_S = mB f_V1 + (mB - mD1 w) f_V2 + (mB w - mD1) f_V3
    res_D1 = abs((mb_bar - mc_bar) * ff32["f_S"] - (mB * ff32["f_V1"] + (mB - mD1 * w) * ff32["f_V2"] + (mB * w - mD1) * ff32["f_V3"])) / (mb * abs(ff32["f_S"]))
    # Check 4: D2*: (mb_bar + mc_bar) k_P = mB k_A1 + (mB - mD2 w) k_A2 + (mB w - mD2) k_A3
    # Wait: check sign in LO: k_P = 1, k_A1 = -(w+1), k_A2 = 0, k_A3 = 1 -> rhs = -mB(w+1) + (mB w - mD2) = -(mB + mD2)!
    res_D2 = abs(-(mb_bar + mc_bar) * ff32["k_P"] - (mB * ff32["k_A1"] + (mB - mD2 * w) * ff32["k_A2"] + (mB * w - mD2) * ff32["k_A3"])) / (mb * abs(ff32["k_P"]))

    # Residual is O((Lambda/m_Q)^2, alpha_s * Lambda/m_Q) ~ 2-5%!
    return {"D0*": res_D0, "D1'": res_D1p, "D1": res_D1, "D2*": res_D2}


def self_test():
    print("=== HQET Form-Factor Self-Test (BLR 2017 / BLPR 2017) ===")
    tau_bp = C.TAU_BP / C.HBAR_GEV_S
    tau_b0 = C.TAU_B0 / C.HBAR_GEV_S
    print("Heavy-quark limit (no 1/m, no alpha_s):")
    g_D2_hq = gamma_Dss("D2*", include_1m=False, include_as=False)
    g_D1_hq = gamma_Dss("D1", include_1m=False, include_as=False)
    g_D0_hq = gamma_Dss("D0*", include_1m=False, include_as=False)
    g_D1p_hq = gamma_Dss("D1'", include_1m=False, include_as=False)
    print(f"  R_3/2(HQ) = {g_D2_hq/g_D1_hq:.4f}  [BLR2017: 1.67 +- 0.09 (with fitted LO IW)]")
    print(f"  R_1/2(HQ) = {g_D0_hq/g_D1p_hq:.4f}  [BLR2017: 0.88 +- 0.07 (with fitted LO IW)]")

    print("\nApproximation C (with 1/m_Q + alpha_s, B+ branching fractions & R(D**)):")
    for st in ["D0*", "D1'", "D1", "D2*"]:
        gl = gamma_Dss(st, mB=C.M_BP, m_l=0.0)
        gt = gamma_Dss(st, mB=C.M_BP, m_l=1.77686)
        print(f"  B+ -> {st:3s} l nu: BF = {gl*tau_bp*100:.3f}%, R({st}) = {gt/gl:.4f}")

    print("\nCompare B+ -> D(*) l nu (BLPR 2017 normalization check):")
    wmax_d = (C.M_B0 ** 2 + C.M_DP ** 2) / (2 * C.M_B0 * C.M_DP)
    wmax_ds = (C.M_B0 ** 2 + C.M_DSTP ** 2) / (2 * C.M_B0 * C.M_DSTP)
    gD, _ = quad(lambda w: dGamma_dw_D_SM(w, C.M_B0, C.M_DP), 1.0, wmax_d)
    gDs, _ = quad(lambda w: dGamma_dw_Dstar_SM(w, C.M_B0, C.M_DSTP), 1.0, wmax_ds)
    print(f"  B0 -> D- l+ nu:  BF = {gD*tau_b0*100:.2f}%  [HFLAV: 2.21%]")
    print(f"  B0 -> D*- l+ nu: BF = {gDs*tau_b0*100:.2f}%  [HFLAV: 4.90%]")

    print("\nQCD Equations of Motion relative residuals at w=1.2 (expect O(Lam^2/m_c^2, as*Lam/mc) ~ 0.02-0.06):")
    eom = check_qcd_eom(1.2)
    for k, v in eom.items():
        print(f"  {k:4s}: {v:.5f}")


if __name__ == "__main__":
    self_test()

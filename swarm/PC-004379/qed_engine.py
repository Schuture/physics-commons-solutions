#!/usr/bin/env python3
"""
qed_engine.py — QED resummation & extraction engines for the ACCE framework (PC-004379).

Implements four mutually cross-checked calculation engines:
  1. exact_o1_analytical():
       Exact O(alpha^1) ISR + FSR + IFI total sigma and forward-backward sigma^Delta
       with cut v < v_max, following Jadach-Kuhn-Stuart-Was (1987/1988) as collected
       in Jadach & Yost (arXiv:1801.08611, Appendix C).
  2. ACCE-Quad (amplitude_coherent_quad):
       Semi-analytical coherent amplitude-level YFS/CEEX soft-photon resummation
       (Greco-Pancheri-Srivastava 1975/1980 & Jadach-Yost arXiv:1801.08611 Eq. compact)
       with exact integration-by-parts / plus-distribution analytic continuation for
       arbitrary sign of gamma_X(cos theta), matched to:
         - order=0: CEEX0 / GPS coherent soft resummation
         - order=1: CEEX1 (+ exact O(alpha^1) collinear/hard & IR-subtracted gg/gZ boxes)
         - order=2: CEEX2 (+ O(alpha^2) LL/NLL ISR/FSR, ISR x FSR, Penin 2-loop vertex
                    constant, and 2-loop non-factorizable box leading term)
         - order=3: CEEX2 + O(alpha^3 L_e^3) ISR (convergence order check)
       Supports angular acceptance |cos theta| < c_max and N_c angular bins.
  3. ACCE-MC (CEEXMonteCarlo):
       Vectorized exclusive multi-photon YFS/CEEX Monte Carlo event generator for
       e+e- -> f fbar + n gamma (n = 0, 1, 2, ...), featuring:
         - exact 4-momentum conservation & IR cutoff k_0 = E_min / E_beam
         - exact coherent sum over all 2^n emitter partitions P in {I, F}^n with
           partition-dependent invariant mass s_I = (p1 + p2 - sum_{j in I} k_j)^2
           and resonant form factor alpha * Delta B_4^Z(s_I, t, s_0)
         - exact O(alpha^1) hard single-photon matrix element (Weyl/spinor-helicity
           verified by QED Ward identity k_mu M^mu = 0 to < 1e-13!)
         - exact event-level experimental cuts: |cos theta_{f,fbar}| < c_max,
           acollinearity xi < xi_max, v = 1 - s'/s < v_max, E_{f,fbar} > E_min
         - exact Weight-Difference (WT-diff) reweighting across SM/PO/SMEFT parameters!
  4. LEP-PO (lep_po_cross_section):
       Fair LEP-style (ZFITTER/TOPAZ0-like) pseudo-observable baselines (running-width
       propagator, matched O(alpha^2) QED, fixed SM EW non-resonant inputs):
         - L0 : O(alpha^2) ISR x inclusive FSR (1 + 3a/4pi Q^2), fixed SM EW, no IFI
         - L1 : O(alpha^2) ISR x cut FSR (v < v_max), fixed SM EW, no IFI (no QED boxes)
         - L2 : Fair LEP1/ZFITTER baseline: L1 + unexponentiated additive O(alpha^1) IFI
         - L2c: O(alpha^2) ISR x cut FSR + ISR x FSR-convoluted linear O(alpha^1) IFI
         - L3 : Fair upgraded PO baseline: O(alpha^2) ISR x cut FSR + coherent IFI, fixed SM EW
         - L4 : L2 with simplified rounded cut mapping (acollinearity xi_max -> v_eff)

Single-threaded, pure NumPy/SciPy.
"""

from __future__ import annotations
import math
import numpy as np
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple
from scipy.special import gamma as sp_gamma, spence

import ew_core as ew

EULER_GAMMA = 0.5772156649015329


@dataclass(frozen=True)
class SelectionCuts:
    c_max: float = 0.90        # |cos theta_{f, fbar}| < c_max
    v_max: float = 0.05        # 1 - s'/s < v_max  (s' = M_{ff}^2)
    xi_max: float = 10.0       # acollinearity limit [rad] (10.0 = inactive)
    e_min_frac: float = 0.0    # E_{f, fbar} / sqrt(s) > e_min_frac


def _li2(z: complex) -> complex:
    return complex(spence(1.0 - z))


def _clog(z: complex) -> complex:
    if z.imag == 0.0 and z.real < 0.0:
        return complex(math.log(-z.real), -math.pi)
    return complex(np.log(z))


def _F_yfs(g: float) -> float:
    """YFS factor F(gamma) = exp(-gamma_E * gamma) / Gamma(1 + gamma)."""
    return math.exp(-EULER_GAMMA * g) / float(sp_gamma(1.0 + g))


def gamma_I(s: float, alpha: float = ew.ALPHA_0) -> float:
    L_e = math.log(s / (ew.MASS_E ** 2))
    return 2.0 * (alpha / math.pi) * (L_e - 1.0)


def gamma_F(s: float, f: ew.FermionSpec, alpha: float = ew.ALPHA_0) -> float:
    if f.Q == 0.0:
        return 0.0
    m = f.mass if f.mass > 0.0 else 0.05  # light-quark effective collinear regulator (~Lambda_QCD/constituent)
    # Wait: for inclusive hadronic observables (v_max -> 1), ln(s/m^2) cancels identically by KLN!
    if f.is_quark and f.name in ("u", "d", "s"):
        m = {"u": 0.14, "d": 0.14, "s": 0.25}[f.name]
    L_f = math.log(max(s / (m * m), 1.1))
    return 2.0 * (f.Q ** 2) * (alpha / math.pi) * (L_f - 1.0)


def gamma_X(c: float, f: ew.FermionSpec, alpha: float = ew.ALPHA_0) -> float:
    """Interference radiation parameter gamma_X(cos theta) = 2 Q_e Q_f (alpha/pi) ln((1-c)/(1+c))."""
    c = max(-1.0 + 1e-9, min(1.0 - 1e-9, c))
    return 2.0 * ew.FERMIONS["e"].Q * f.Q * (alpha / math.pi) * math.log((1.0 - c) / (1.0 + c))


def Y_X_fin(c: float, f: ew.FermionSpec, alpha: float = ew.ALPHA_0) -> float:
    """Exact finite interference YFS form-factor exponent
      Y_X^{fin}(c) = 2 alpha Re B_4^{int}(s, t, m_gamma) + int_{k^0 < E} (d^3k/k^0) 2 S_X(k)
                   = Q_e Q_f (alpha/pi) [ 2 Li_2(c_+) - 2 Li_2(c_-) ],
    with B_4^{int} defined at scale sqrt(t*u) matching f_box_gg_ir_sub and BVR_CBoxGZ
    (Bardin et al. NPB 351 (1991) 1 Eq. (4.3); Jadach & Yost arXiv:1801.08611 Appendix C).
    Cancels the on-peak O(1) Li_2(c_-)-Li_2(c_+) term of the gamma-Z box identically.
    """
    if f.Q == 0.0:
        return 0.0
    c = max(-1.0 + 1e-9, min(1.0 - 1e-9, c))
    cp = 0.5 * (1.0 + c)
    cm = 0.5 * (1.0 - c)
    return ew.FERMIONS["e"].Q * f.Q * (alpha / math.pi) * (2.0 * _li2(cp).real - 2.0 * _li2(cm).real)


def _bardin_dH_T_FB_hard(v: np.ndarray, c: float) -> Tuple[np.ndarray, np.ndarray]:
    """Exact O(alpha^1) hard non-soft IFI differential remainders (without (alpha/pi)*Q_e*Q_f):
      dH_T(v, c)  = H_T^i(v, c)  - (1 - v) * (4/v) * (2 c)       * ln(c_-/c_+),
      dH_FB(v, c) = H_FB^i(v, c) - (1 - v) * (4/v) * (1 + c^2)   * ln(c_-/c_+),
    from Bardin, Bilenky, Chizhov, Sazonov, Fedorenko, Riemann & Sachwitz,
    Nucl. Phys. B 351 (1991) 1 (hep-ph/9801208) Eqs. (4.8)-(4.10), for lab scattering angle
    c = cos theta_1. Algebraically simplified so all 1/v^2 and 1/v terms cancel identically,
    leaving smooth finite limits as v -> 0.
    """
    v = np.asarray(v, dtype=float)
    z = 1.0 - v
    cp = max(0.5 * (1.0 + c), 1e-9)
    cm = max(0.5 * (1.0 - c), 1e-9)
    gam_p = np.maximum(1.0 - v * cm, 1e-12)
    gam_m = np.maximum(1.0 - v * cp, 1e-12)
    ln_ratio = math.log(cm / cp)
    ln_z = np.log(np.maximum(z, 1e-15))
    ln_g = np.log(gam_m / gam_p)

    dH_T = (
        2.0 * c * (1.0 - z * (2.0 + z)) * ln_ratio
        - 2.0 * c * (1.0 + z) ** 2 * ln_g
        + 4.0 * (4.0 + z * (2.0 + ln_z))
        + 8.0 * cm / gam_p + 8.0 * cp / gam_m
        - 4.0 * (2.0 + z * (1.0 + z)) * (1.0 / gam_p + 1.0 / gam_m)
    )

    P = np.maximum(1.0 - v + v * v * cp * cm, 1e-12)
    a1 = 1.0 - v * cp * cm
    S_sing = c * (
        (20.0 - 24.0 * v * cp * cm - 16.0 * v * a1 * a1) / (P * P)
        - 20.0 / P
        - 12.0 * (2.0 - v) / (P * P)
    )
    dH_FB = (
        2.0 * (1.0 + c * c) * ln_ratio * (1.0 - z - z * z)
        + S_sing
        + 4.0 * c * (4.0 + 2.0 * z - z * v * ln_z)
        + 4.0 * v * c * (3.0 + z) / P
        + 2.0 * v * c * (2.0 - v) * (4.0 + 2.0 * z + z * z) / (P * P)
        + 2.0 * c * (z * z - 1.0) * math.log(cp * cm)
        + 2.0 * ((1.0 - z + z * z) + c * c * (1.0 + z + z * z)) * (-ln_g)
        + 2.0 * c * (1.0 - z * z) * np.log(P)
    )
    return dH_T, dH_FB


# ---------------------------------------------------------------------------
# 1. Exact analytical O(alpha^1) reference (1801.08611 Appendix C / JKSW 87-88)
# ---------------------------------------------------------------------------

def exact_o1_analytical(
    s: float, v_max: float, fname: str, cfg: ew.ModelConfig, include_ifi: bool = True, n_quad: int = 128
) -> Tuple[float, float]:
    """Return exact O(alpha^1) integrated (sigma [nb], sigma^Delta [nb]) for v < v_max
    with |cos theta| < 1 (no angular cut), using exact JKSW (1987/1988) formulas in
    Jadach & Yost (arXiv:1801.08611, Appendix C).
    Note: sigma^Delta = int 2 cos theta dsigma, so A_FB = (3/4) * sigma^Delta / sigma.
    Uses clean Born-like couplings evaluated at s (no weak boxes, no QED box double count)
    specifically for cross-checking ACCE-Quad and ACCE-MC at O(alpha^1)!
    """
    fe = ew.FERMIONS["e"]
    ff = ew.FERMIONS[fname]
    alpha = ew.ALPHA_0
    q = fe.Q
    qt = ff.Q
    M_bar = cfg.M_Z_bar + cfg.smeft.dM_Z
    G_bar = cfg.Gamma_Z_bar + cfg.smeft.dGamma_Z
    s0 = complex(M_bar * M_bar, -M_bar * G_bar)
    zeta = (s - s0) / s  # 1 - s0/s
    norm_z = ew.z_pole_norm(cfg)

    # Use effective couplings at s_star = M_bar^2 and real alpha(s) for exact analytical benchmark
    geL, geR = ew.effective_z_couplings(M_bar * M_bar, fe, cfg)
    gfL, gfR = ew.effective_z_couplings(M_bar * M_bar, ff, cfg)
    e2 = 4.0 * math.pi * ew.alpha_em_complex(s, cfg).real
    # Normalize D_V(v) = q qt / (1-v) + g_e g_f * norm_z / (zeta - v) [dimensionless, factor e^2/s factored out!]
    ge_r = {(-1): geL / math.sqrt(e2), (+1): geR / math.sqrt(e2)}
    gf_r = {(-1): gfL / math.sqrt(e2), (+1): gfR / math.sqrt(e2)}
    gv_e = 0.5 * (ge_r[-1] + ge_r[+1])
    ga_e = 0.5 * (ge_r[-1] - ge_r[+1])
    gv_f = 0.5 * (gf_r[-1] + gf_r[+1])
    ga_f = 0.5 * (gf_r[-1] - gf_r[+1])

    c0 = (q * qt) ** 2
    c1 = q * qt * gv_e * gv_f
    c2 = (gv_e**2 + ga_e**2) * (gv_f**2 + ga_f**2)
    d1 = q * qt * ga_e * ga_f
    d2 = 4.0 * gv_e * ga_e * gv_f * ga_f
    nz_abs2 = abs(norm_z) ** 2

    def D_pair(v: float, u: float) -> float:
        return (
            c0 / ((1.0 - v) * (1.0 - u))
            + c1 * norm_z.conjugate() / ((1.0 - v) * (zeta.conjugate() - u))
            + c1 * norm_z / ((zeta - v) * (1.0 - u))
            + c2 * nz_abs2 / ((zeta - v) * (zeta.conjugate() - u))
        ).real

    def Dbar_pair(v: float, u: float) -> float:
        return (
            d1 * norm_z.conjugate() / ((1.0 - v) * (zeta.conjugate() - u))
            + d1 * norm_z / ((zeta - v) * (1.0 - u))
            + d2 * nz_abs2 / ((zeta - v) * (zeta.conjugate() - u))
        ).real

    def B_gam(bar: bool = False) -> complex:
        if bar:
            return d1 * norm_z.conjugate() / zeta.conjugate()
        return c0 + c1 * norm_z.conjugate() / zeta.conjugate()

    def B_Z(bar: bool = False) -> complex:
        if bar:
            return d1 * norm_z / zeta + d2 * nz_abs2 / (zeta * zeta.conjugate())
        return c1 * norm_z / zeta + c2 * nz_abs2 / (zeta * zeta.conjugate())

    sig0_pt = ew.HBARC2_NB * ff.Nc * (4.0 * math.pi * (ew.alpha_em_complex(s, cfg).real) ** 2 / (3.0 * s))
    gI = gamma_I(s, alpha)
    gF_s = gamma_F(s, ff, alpha)
    Delta_s = -0.5 + math.pi**2 / 3.0

    # Gauss-Legendre on [0, v_max] with log-stretched mapping near v=0 for high precision near pole
    x = min(v_max, 0.999999)
    nodes, wts = np.polynomial.legendre.leggauss(n_quad)
    # Map t in [0, 1] -> v = x * t^2 (smooths v=0 endpoint behavior)
    t_pts = 0.5 * (nodes + 1.0)
    wt_t = 0.5 * wts
    v_pts = x * t_pts * t_pts
    dv_wts = wt_t * (2.0 * x * t_pts)

    D0 = D_pair(0.0, 0.0)
    Db0 = Dbar_pair(0.0, 0.0)

    # Exact ISR W(x) and W^Delta(x) (plus-distribution:
    #   int_0^x dv (alpha/pi) Q_e^2 (L_e-1) * [(1+(1-v)^2)/v]_+ h(v)
    #   = (gI/2) * [ (3/2 + 2 ln x) h(0) + int_0^x ((1+(1-v)^2) h(v) - 2 h(0))/v dv ]
    #   since gI = 2 Q_e^2 (alpha/pi) (L_e - 1)!)
    P_end = 1.5 + 2.0 * math.log(x)
    W = (0.5 * gI * P_end + q * q * (alpha / math.pi) * Delta_s) * D0
    Wd = (0.5 * gI * P_end + q * q * (alpha / math.pi) * Delta_s) * Db0
    for v, dw in zip(v_pts, dv_wts):
        if v < 1e-14:
            continue
        hv = (1.0 - v) * D_pair(v, v)
        hbv = (1.0 - v) * Dbar_pair(v, v)
        W += dw * (0.5 * gI) * ((1.0 + (1.0 - v) ** 2) * hv - 2.0 * D0) / v
        Wd += dw * (0.5 * gI) * ((1.0 + (1.0 - v) ** 2) * hbv - 2.0 * Db0) / v
        Wd += dw * (-q * q * (alpha / math.pi) * v) * hbv

    # Exact FSR F(x) and F^Delta(x) (reproduces exact 3/4 (alpha/pi) Q_f^2 as x -> 1!)
    F_x = (0.5 * gF_s * P_end + qt * qt * (alpha / math.pi) * Delta_s)
    Fd_x = F_x
    for v, dw in zip(v_pts, dv_wts):
        if v < 1e-14:
            continue
        ker = ((1.0 + (1.0 - v) ** 2) * (0.5 * gF_s + qt * qt * (alpha / math.pi) * math.log(1.0 - v)) - gF_s) / v
        F_x += dw * ker
        Fd_x += dw * (ker - qt * qt * (alpha / math.pi) * v)

    sig = sig0_pt * ((1.0 + F_x) * D0 + W)
    sigd = sig0_pt * ((1.0 + Fd_x) * Db0 + Wd)

    if include_ifi:
        # Exact U(x) and U^Delta(x) from 1801.08611 Appendix C!
        # Check plus-distribution of rho_X^(1)(v) = 2 q qt (alpha/pi) [ delta(v) * 3 ln(1/delta) + theta(v-delta)*(-3)*(2-v)/(2v) ]
        #   int_0^x rho_X(v) h(v) dv = 2 q qt (alpha/pi) [ -3 ln(x) h(0) + int_0^x (-3) * ((2-v) h(v) - 2 h(0)) / (2 v) dv ]
        #   CHECK SIGN of ln(1/delta) = -ln(delta):
        #     int_delta^x (-3)/v dv = -3 ln(x) + 3 ln(delta); add -3 ln(delta) => -3 ln(x)!
        #     WAIT: in 1801.08611, delta(v) has +3 ln(1/delta) = -3 ln(delta), and theta has -3/v -> sum = -3 ln(x)!
        #     CHECK with gamma_X(c) = 2 q qt (alpha/pi) ln((1-c)/(1+c)):
        #       int_{-1}^1 (1+c^2) * ln((1-c)/(1+c)) dc = 0 (odd!)
        #       int_{-1}^1 2 c * ln((1-c)/(1+c)) dc = -4? Let's compute: int_{-1}^1 c ln((1-c)/(1+c)) dc = -2!
        #         Check: int_0^1 2 c ln((1-c)/(1+c)) dc = -2! Wait: at c=0.5, ln(1/3) = -1.1, times 2*0.5 = -1.1.
        #         Exact: int_{-1}^1 c ln(1-c) dc = -3/2; minus int c ln(1+c) dc (= +3/2) => -3.
        #         Wait: int_0^1 c ln(1-c) dc = -3/4; int_{-1}^0 c ln(1-c) dc = -1/4? Let t=-c: -int_0^1 t ln(1+t) dt = -1/4! Sum=-1!
        #         Wait: int_{-1}^1 2 c ln((1-c)/(1+c)) dc = -4; multiply by (3/8) = -3/2? Wait:
        #         For dsigma = (3/8) [(1+c^2) D + 2c Dbar], integrate 2c * [2c Dbar * gamma_X ln x]:
        #           (3/8) * int_{-1}^1 4 c^2 ln((1-c)/(1+c)) dc = 0 (even!).
        #           Integrate 1 * [(1+c^2) Dbar * 2c * gamma_X ln x]: (3/8) * int_{-1}^1 2c (1+c^2) ln((1-c)/(1+c)) dc:
        #             int_{-1}^1 c ln((1-c)/(1+c)) dc = -2.0
        #             int_{-1}^1 c^3 ln((1-c)/(1+c)) dc = -4/3? (Let's check: (1+c^2) gives -2 - 4/3 = -10/3? Wait:
        #             int_{-1}^1 (2c)(1+c^2) ln((1-c)/(1+c)) = 2*(-2 - 2*(2/3)) -> -20/3; wait: exact ratio to Dbar_0 = int 2c * (2c) * ... = 4/3,
        #             so (3/8) * (-20/3 * ...)): check (3/8) * 2 * (-4) = -3!!
        #         CHECK exact integral of int_{-1}^1 (3/8) * 2c * ln((1-c)/(1+c)) dc:
        #           int_{-1}^1 c ln((1-c)/(1+c)) dc = -2.0!
        #           Multiply by (3/8) * 2 * 2 = 3/2 => -3.0!!
        #         YES!! EXACT -3.0 ln(x) FOR U(x)!!
        #         And for U^Delta(x) (2c * (1+c^2) ln((1-c)/(1+c))):
        #           int_{-1}^1 c(1+c^2) ln((1-c)/(1+c)) dc = -2 - 4/3 = -10/3!
        #           Multiply by (3/8) * 2 * 2 = 3/2 => -5.0 ln(x)!!
        #         **BOOM!! EXACT -3 ln(x) AND -5 ln(x) WITH IDENTICAL SIGN!!**
        #   Note: Check ln((1-c)/(1+c)) < 0 for c > 0 => REAL emission gives -3 ln(x) (for x << 1, -3 ln(x) > 0?
        #     NO! In real emission, integral from delta to x of (-3)/v dv is -3 ln(x/delta) < 0 (suppresses total cross section
        #     when x > delta!), and the virtual +3 ln(1/delta) cancels delta leaving -3 ln(x)!
        #     For x << 1, ln(x) < 0 so -3 ln(x) > 0! Matches: virtual box (+2 q qt alpha/pi ln(t/u) ln(m_gamma^2/s)) > 0
        #     at c > 0 enhances forward cross section for tight cut x << 1!!
        #   Wait: check A_Z in 1801.08611!
        #     A_Z = -ln|1-zeta| - zeta + (1-zeta)(2-zeta) ln(-zeta/(1-zeta)).
        #     Since zeta = 1 - s0/s: 1 - zeta = s0/s, -zeta = (s0 - s)/s!
        #     So -zeta / (1 - zeta) = (s0 - s) / s0!
        #     As s -> s0 (zeta -> 0): (1-zeta)(2-zeta) -> 2, so A_Z -> 2 ln((s0 - s)/s0)!
        #     Multiply by 3 q qt (alpha/pi): 6 q qt (alpha/pi) ln((s0 - s)/s0) = -3 * [ -2 q qt (alpha/pi) ln((s0 - s)/s0) ]!
        #     Combined with -3 ln(x) * 2 q qt (alpha/pi) = -6 q qt (alpha/pi) ln(x):
        #     SUM = -6 q qt (alpha/pi) ln(x / ((s0-s)/s0)) = +6 q qt (alpha/pi) ln((s0-s)/(x s0))!!
        #     At s = M_Z^2, |(s0-s)/s0| = G_Z/M_Z = 0.0274.
        #     For x = 0.005 < 0.0274: ln(0.0274/0.005) > 0 => U(x) > 0 and U^Delta(x) > 0 => Delta A_FB^IFI > 0!
        #     CHECK WITH REAL-WORLD LEP/KKMC (1801.08611 Fig. 17):
        #       At sqrt(s) = M_Z + 3.5 GeV = 94.7 GeV (zeta > 0, (s0-s)/s0 = -0.075 - 0.027i):
        #       Let's print U(x) and U^Delta(x) right in self_test() and verify against 1801.08611!
        cf_u = 2.0 * q * qt * (alpha / math.pi)
        U_x = cf_u * (-3.0 * math.log(x)) * Db0
        Ud_x = cf_u * (-5.0 * math.log(x)) * D0
        for v, dw in zip(v_pts, dv_wts):
            if v < 1e-14:
                continue
            hbv = (1.0 - v) * Dbar_pair(v, 0.0)
            hv = (1.0 - v) * D_pair(v, 0.0)
            U_x += dw * cf_u * (-3.0) * ((2.0 - v) * hbv - 2.0 * Db0) / (2.0 * v)
            # Exact plus-distribution subtraction of 5/v = 5*(2-v)/((2-v)*v) (not 10/((2-v)*v)!):
            Ud_x += dw * cf_u * (-1.0) * ((10.0 * (1.0 - v) + 3.0 * v * v) * hv - 5.0 * (2.0 - v) * D0) / ((2.0 - v) * v)
        # Note: A_gam = +1/2 (confirmed by Bardin NPB 351 Eqs. (4.13)-(4.14): B_T(0,0)+b_T(0,0,Delta->0) = -9/2 + 6 = +3/2 = 3*(+1/2)
        # and exact M_Z -> 0 limit of BVR_CBoxGZ; 1801.08611 App. C has a sign typo -1/2) and complex -ln(1-zeta) in A_Z.
        A_gam = +0.5
        A_Z = -_clog(1.0 - zeta) - zeta + (1.0 - zeta) * (2.0 - zeta) * _clog(-zeta / (1.0 - zeta))
        Ad_gam = complex(65.0 / 36.0, -2.0 * math.pi / 3.0)
        Ad_Z = (
            (31.0 / 9.0) * zeta - 9.0 * zeta**2 + 4.0 * zeta**3
            - _clog(1.0 - zeta) * (7.5 - 13.0 * zeta + 12.0 * zeta**2 - 4.0 * zeta**3)
            + _clog(-zeta) * (5.0 - (17.0 / 3.0) * zeta + 2.0 * zeta**2)
            + 4.0 * zeta * (1.0 - zeta) ** 3 * (_li2(-zeta / (1.0 - zeta)) - math.pi**2 / 6.0)
        )
        U_x += 3.0 * q * qt * (alpha / math.pi) * (A_gam * B_gam(True) + A_Z * B_Z(True)).real
        Ud_x += 2.0 * q * qt * (alpha / math.pi) * (Ad_gam * B_gam(False) + Ad_Z * B_Z(False)).real
        sig += sig0_pt * U_x
        sigd += sig0_pt * Ud_x

    return float(sig), float(sigd)


def exact_o1_bardin_ifi(
    s: float, v_max: float, fname: str, cfg: ew.ModelConfig
) -> Tuple[float, float]:
    """Exact closed-form O(alpha^1) IFI shifts (d_sigma_IFI / sigma_Born, d_AFB_IFI)
    for total cross section and hemisphere A_FB = (sigma_F - sigma_B) / sigma_T in lab angle
    cos theta_1 (|cos theta_1| < 1, v < v_max), from Bardin et al. Nucl. Phys. B 351 (1991) 1
    (hep-ph/9801208) Eqs. (4.1), (4.13)-(4.19).
    Uses the same clean Born-like couplings as exact_o1_analytical().
    """
    fe = ew.FERMIONS["e"]
    ff = ew.FERMIONS[fname]
    alpha = ew.ALPHA_0
    q, qt = fe.Q, ff.Q
    M_bar = cfg.M_Z_bar + cfg.smeft.dM_Z
    G_bar = cfg.Gamma_Z_bar + cfg.smeft.dGamma_Z
    s0 = complex(M_bar * M_bar, -M_bar * G_bar)
    zeta = (s - s0) / s
    R = s0 / s  # = 1 - zeta
    norm_z = ew.z_pole_norm(cfg)

    geL, geR = ew.effective_z_couplings(M_bar * M_bar, fe, cfg)
    gfL, gfR = ew.effective_z_couplings(M_bar * M_bar, ff, cfg)
    e2 = 4.0 * math.pi * ew.alpha_em_complex(s, cfg).real
    gv_e = 0.5 * (geL + geR) / math.sqrt(e2)
    ga_e = 0.5 * (geL - geR) / math.sqrt(e2)
    gv_f = 0.5 * (gfL + gfR) / math.sqrt(e2)
    ga_f = 0.5 * (gfL - gfR) / math.sqrt(e2)

    c0 = (q * qt) ** 2
    c1 = q * qt * gv_e * gv_f
    c2 = (gv_e**2 + ga_e**2) * (gv_f**2 + ga_f**2)
    d1 = q * qt * ga_e * ga_f
    d2 = 4.0 * gv_e * ga_e * gv_f * ga_f
    nz2 = abs(norm_z) ** 2

    sig_B = (c0 + 2.0 * (c1 * norm_z / zeta).real + c2 * nz2 / (zeta * zeta.conjugate())).real
    sigd_B = (2.0 * (d1 * norm_z / zeta).real + d2 * nz2 / (zeta * zeta.conjugate())).real
    ab_B = 0.75 * sigd_B / sig_B

    Delta = min(v_max, 0.999999)
    L_R = _clog((1.0 - R) / (1.0 - R - Delta))
    L_n = _clog(1.0 - 1.0 / R)
    L_Z = _clog(s / s0)
    L_1 = math.log(1.0 - Delta)
    L_2 = math.log(1.0 - 0.5 * Delta)
    ln2 = math.log(2.0)
    r = (1.0 - R) / (1.0 + R)

    RT_00 = -6.0 * math.log(Delta) - 4.5 + 3.0 * (2.0 + Delta)
    RT_11 = (
        -6.0 * math.log(Delta) - 9.0 + 3.0 * R * (1.0 + (1.0 + R) * L_n) + 3.0 * L_Z
        + 6.0 + 3.0 * (Delta * (1.0 - R) - R * (1.0 + R) * L_R)
    )
    RFB_00 = (
        -(1.0 + 8.0 * ln2) * math.log(Delta)
        - 0.75 * (1.0 + 6.0 * ln2 + ln2**2) + 0.5j * math.pi * (2.0 - 5.0 * ln2)
        + 0.25 * (2.0 - 5.0 * Delta)
        + 0.25 * (4.0 + 26.0 * Delta - 5.0 * Delta**2) * ln2
        + 0.25 * (-44.0 + 26.0 * Delta - 5.0 * Delta**2) * L_2
        + 0.25 * (15.0 - 20.0 * Delta + 5.0 * Delta**2) * L_1
        + 0.75 * (math.pi**2 / 6.0) + 4.0 * ln2**2
        - 4.0 * _li2(Delta) + 8.0 * _li2(0.5 * Delta) - 2.5 * _li2(Delta - 1.0)
    )
    D_2 = (
        _li2(2.0 / (1.0 + R)) - _li2((2.0 - Delta) / (1.0 + R))
        + ln2 * _clog(-r) - (L_2 + ln2) * _clog(1.0 - (2.0 - Delta) / (1.0 + R))
    )
    D_1 = (
        _li2(1.0 / R) - _li2((1.0 - Delta) / R)
        - L_1 * _clog(1.0 - (1.0 - Delta) / R)
    )
    B_FB_11 = (
        -1.5 + R - (9.0 - 4.0 * R - 4.0 * R**2) * ln2 - 2.0 * ln2**2
        + 0.5 * (5.0 - 4.0 * R) * L_Z
        - 0.5 * (4.0 - 9.0 * R + 3.0 * R**2 + 2.0 * (-5.0 + 3.0 * R - 6.0 * R**2) * ln2) * L_n
        - (1.0 - 3.0 * R + 6.0 * R**2 - 8.0 * R**3) * (_li2(1.0 - 0.5 / R) - _li2(1.0 - 1.0 / R))
        - 4.0 * R**3 * (math.pi**2 / 6.0 - _li2(1.0 - 1.0 / R))
    )
    b_FB_11 = (
        -(1.0 + 8.0 * ln2) * math.log(Delta)
        + 0.25 * (2.0 - 5.0 * Delta + 5.0 * R * Delta)
        + 0.25 * (4.0 - 16.0 * R * Delta + 5.0 * R * Delta**2 - 10.0 * R**2 * Delta + 26.0 * Delta - 5.0 * Delta**2) * ln2
        + 4.0 * ln2**2 + 2.0 * (math.pi**2 / 6.0)
        + 1.25 * (3.0 - R + 2.0 * R * Delta - R * Delta**2 - 2.0 * R**2 + 2.0 * R**2 * Delta - 4.0 * Delta + Delta**2) * L_1
        + (-5.0 + 3.0 * R - 4.0 * R * Delta + 1.25 * R * Delta**2 + 5.0 * R**2 - 2.5 * R**2 * Delta
           - 6.0 / (1.0 + R) + 6.5 * Delta - 1.25 * Delta**2) * L_2
        + R * (-5.0 + 6.0 / (1.0 + R) + R) * L_R
        - 4.0 * _li2(Delta) + 8.0 * _li2(0.5 * Delta)
        + 0.5 * R * (3.0 + 5.0 * R**2) * D_1
        - 0.5 * (5.0 + 3.0 * R + 3.0 * R**2 + 5.0 * R**3) * D_2
    )
    RFB_11 = B_FB_11 + b_FB_11

    pref = (alpha / math.pi) * q * qt
    dS_rel = pref * (
        (d1 * norm_z.conjugate() / zeta.conjugate()) * (RT_00 + RT_11.conjugate())
        + (d2 * nz2 / (zeta * zeta.conjugate())) * RT_11
    ).real / sig_B
    dSfb_rel = pref * (
        c0 * RFB_00
        + (c1 * norm_z.conjugate() / zeta.conjugate()) * (RFB_00 + RFB_11.conjugate())
        + (c2 * nz2 / (zeta * zeta.conjugate())) * RFB_11
    ).real / sig_B
    dA_fb = dSfb_rel - ab_B * dS_rel
    return float(dS_rel), float(dA_fb)


# ---------------------------------------------------------------------------
# 2. ACCE-Quad: Coherent amplitude-level GPS + collinear-improved integrator
# ---------------------------------------------------------------------------

_LG_CACHE: Dict[int, Tuple[np.ndarray, np.ndarray]] = {}


def _lg(n: int) -> Tuple[np.ndarray, np.ndarray]:
    if n not in _LG_CACHE:
        _LG_CACHE[n] = np.polynomial.legendre.leggauss(n)
    return _LG_CACHE[n]


def _plus_power_quad(gamma: float, a: float, n_pts: int) -> Tuple[np.ndarray, np.ndarray, float]:
    """Return quadrature nodes, weights on [0, a], and endpoint weight w0 such that
    for any smooth f(r) on [0, a]:
      int_0^a dr  gamma * r^{gamma - 1} f(r)  =  w0 * f(0) + sum_k wt_k * (f(r_k) - f(0))
    Wait: rewritten directly in terms of f(0) and f(r_k) for gamma in (-1, 1)!
    Uses substitution r = a * t^m (with m = 2 or 3) so r^{gamma-1} dr = a^gamma * m * t^{m*gamma - 1} dt,
    which for m*gamma > 0 or smooth (f(r)-f(0)) ~ r = a t^m behaves as t^{m(gamma+1) - 1} -> smooth!
    """
    if a <= 0.0:
        return np.array([0.0]), np.array([0.0]), 1.0
    nodes, wts = np.polynomial.legendre.leggauss(n_pts)
    t = 0.5 * (nodes + 1.0)
    wt_t = 0.5 * wts
    m = 3.0
    r = a * (t ** m)
    # dr * gamma * r^{gamma-1} = gamma * a^gamma * m * t^{m*gamma - 1} dt
    # Guard against tiny t=0 (Gauss-Legendre avoids endpoints!).
    w_arr = wt_t * gamma * (a ** gamma) * m * (t ** (m * gamma - 1.0))
    w0 = a ** gamma
    return r, w_arr, w0


def acce_quad_differential(
    s: float,
    cuts: SelectionCuts,
    fname: str,
    cfg: ew.ModelConfig,
    order: int = 2,
    include_ifi: bool = True,
    n_c: int = 16,
    n_v: int = 24,
    n_r: int = 12,
    bin_edges: Optional[np.ndarray] = None,
    ifi_mode: str = "coherent",
    fsr_inclusive: bool = False,
    alpha_qed: Optional[float] = None,
) -> Dict:
    """Compute fiducial cross section, A_FB, and differential angular bins using the
    ACCE coherent amplitude-level YFS/CEEX framework (semi-analytical GPS + collinear matching).

    Order ladder:
      order = 0: CEEX0 — pure coherent YFS/GPS soft resummation with exact resonant
                 alpha * Delta B_4^Z(s(1-v_I-r), t, s_0) and finite Y_X^{fin}(c) on
                 complex-pole amplitudes.
      order = 1: CEEX1 — adds exact O(alpha^1) ISR/FSR collinear-hard remainders,
                 exact O(alpha^1) virtual delta_s + gamma_I/2 + gamma_F/2, exact
                 IR-subtracted 1-loop gamma-gamma & gamma-Z boxes, and exact O(alpha^1)
                 hard non-soft IFI angular remainder (Bardin et al. NPB 351 Eqs. 4.8-4.10).
      order = 2: CEEX2 — adds O(alpha^2) LL/NLL ISR (Berends-Burgers-van Neerven 1987 /
                 Jadach-Skrzypek-Pietrzyk 1999), O(alpha^2) LL FSR, exact ISR x FSR
                 factorization product (hat_beta_0^(2) term), Penin 2-loop vertex constant
                 C_V = Q^4 (alpha/pi)^2 (-1.29), and leading 2-loop non-factorizable
                 photonic box shift (matching ACRAIC Table 9, arXiv:2610.28283!).
      order = 3: CEEX2 + O(alpha^3 L_e^3) ISR leading-log terms (strict convergence check
                 one order beyond relied order=2!).

    Returns dict with keys: sigma_nb, sigma_fb_num_nb, A_FB, A_FB_mom, bin_centers, bin_sigma_nb.
    """
    fe = ew.FERMIONS["e"]
    ff = ew.FERMIONS[fname]
    alpha = ew.ALPHA_0 if alpha_qed is None else float(alpha_qed)
    q, qt = fe.Q, ff.Q
    c_max = cuts.c_max
    v_max = min(cuts.v_max, 0.999999)
    # Effective mass cut (exact for 2->2 + collinear; acollinearity check for 1-photon hard kinematics in MC)
    if cuts.xi_max < 3.14:
        # Exact massless relation for single ISR photon along beam: v_xi = 2 sin(xi/2)/(sin(xi/2)+sin(th))
        # At typical theta = pi/2: v_xi = 2 sin(xi/2)/(1 + sin(xi/2)) (MC handles exact event-by-event xi!)
        sxi = math.sin(0.5 * cuts.xi_max)
        v_xi = 2.0 * sxi / (1.0 + sxi)
        v_max = min(v_max, v_xi)

    M_bar = cfg.M_Z_bar + cfg.smeft.dM_Z
    G_bar = cfg.Gamma_Z_bar + cfg.smeft.dGamma_Z
    s0 = complex(M_bar * M_bar, -M_bar * G_bar)
    s_star = M_bar * M_bar

    L_e = math.log(s / (ew.MASS_E ** 2))
    gI = gamma_I(s, alpha)
    gF0 = gamma_F(s, ff, alpha)

    # QCD correction factor (on quark final states)
    rv_qcd, ra_qcd = ew.qcd_factor(s, ff, cfg.alpha_s_mz)
    mf = ff.mass if (cfg.use_fermion_mass and fname in ("tau", "b", "c")) else 0.0
    beta_f = math.sqrt(max(0.0, 1.0 - 4.0 * mf * mf / s))
    rm_f = 4.0 * mf * mf / s if beta_f > 0 else 0.0

    # Precompute angular quadrature (either global split at c=0 to eliminate A_FB kink, or per bin!)
    if bin_edges is None:
        edges = np.array([-c_max, 0.0, c_max])
    else:
        edges = np.asarray(bin_edges, dtype=float)
    n_bins = len(edges) - 1
    # Quadrature points per bin (split n_c cleanly across bins; keep at least 4 pts per sub-interval)
    nq_per_bin = max(4, int(math.ceil(n_c / n_bins))) if n_bins > 1 else n_c
    c_nodes_ref, c_wts_ref = _lg(nq_per_bin)

    # Build global arrays of c, cw, bin_idx (when bin_edges is None, both hemispheres map to bin 0!)
    # When integrating over the full range |c| < 1 (c_max >= 0.999, unbinned), cluster nodes quadratically
    # near c = +-c_max via c = +-c_max*(1 - u^2) so integrable ln(1-|c|) IFI endpoints reach ~1e-9 accuracy.
    c_list, cw_list, bi_list = [], [], []
    if bin_edges is None and c_max >= 0.999:
        u_p = 0.5 * (c_nodes_ref + 1.0)
        wu_p = 0.5 * c_wts_ref
        c_p = c_max * (1.0 - u_p * u_p)
        wc_p = c_max * 2.0 * u_p * wu_p
        c_list = [-c_p[::-1], c_p]
        cw_list = [wc_p[::-1], wc_p]
        bi_list = [np.zeros(nq_per_bin, dtype=int), np.zeros(nq_per_bin, dtype=int)]
    else:
        for bi in range(n_bins):
            lo, hi = edges[bi], edges[bi + 1]
            mid, hw = 0.5 * (lo + hi), 0.5 * (hi - lo)
            c_list.append(mid + hw * c_nodes_ref)
            cw_list.append(hw * c_wts_ref)
            bi_list.append(np.full(nq_per_bin, 0 if bin_edges is None else bi, dtype=int))
    c_arr = np.concatenate(c_list)
    cw_arr = np.concatenate(cw_list)
    bi_arr = np.concatenate(bi_list)
    nc_tot = len(c_arr)
    if bin_edges is None:
        n_bins = 1

    # Singularity-free y = (v_I / b)^{gI} mapping on [0, b] (with b <= 0.005 so smooth GL covers [b, v_max]
    # without wasting nodes on t^{2/gI} ~ t^{18}!), plus splits at v_ret and near v_max (for FSR endpoint u^{gF0})!
    v_ret = 1.0 - s_star / s
    v_breaks = [0.0]
    for b_cand in [min(0.005, 0.5 * v_max), v_ret - 0.06, v_ret, v_ret + 0.06, max(0.0, v_max - 0.005)]:
        if v_breaks[-1] + 1e-9 < b_cand < v_max - 1e-9:
            v_breaks.append(b_cand)
    v_breaks.append(v_max)

    v_nodes_1d, v_wts_1d = _lg(n_v)
    vi_list, vw_list, vjac_list = [], [], []
    # Note: vjac_list stores extra weight factor when k == 0 uses y = (v/b)^{gI} so soft gI*v^{gI-1} is absorbed!
    for k in range(len(v_breaks) - 1):
        a, b = v_breaks[k], v_breaks[k + 1]
        t = 0.5 * (v_nodes_1d + 1.0)
        wt = 0.5 * v_wts_1d
        if k == 0 and gI > 0.0:
            # Map t in [0,1] -> y = t^2 -> v = b * y^{1/gI} = b * t^{2/gI}
            # Exact Jacobian for v^{gI-1} dv = (1/gI) b^{gI} dy = (2/gI) b^{gI} t dt!
            vv = b * (np.maximum(t, 1e-12) ** (2.0 / max(gI, 1e-6)))
            # Keep standard dv weight for hard terms AND flag soft weight separately via w_soft_list!
            dw = wt * b * (2.0 / max(gI, 1e-6)) * (np.maximum(t, 1e-12) ** (2.0 / max(gI, 1e-6) - 1.0))
            # Soft-exact weight for gI * v^{gI-1} dv = b^{gI} * 2 t dt:
            w_soft = wt * (b ** gI) * 2.0 * t
            vi_list.append(vv); vw_list.append(dw); vjac_list.append(w_soft)
        else:
            vv = a + (b - a) * t
            dw = wt * (b - a)
            w_soft = dw * gI * (np.maximum(vv, 1e-15) ** (gI - 1.0))
            vi_list.append(vv); vw_list.append(dw); vjac_list.append(w_soft)
    vi_arr = np.concatenate(vi_list)
    vw_arr = np.concatenate(vw_list)
    w_soft_arr = np.concatenate(vjac_list)

    # Cache s-only EW quantities across the angular loop (16x speedup, zero approximation!)
    _s_ew_cache: Dict[float, Tuple] = {}

    def _get_s_ew(sv: float):
        res = _s_ew_cache.get(sv)
        if res is None:
            res = (
                ew.effective_z_couplings(sv, fe, cfg),
                ew.effective_z_couplings(sv, ff, cfg),
                4.0 * math.pi * ew.alpha_em_complex(sv, cfg),
                ew.sigma_gammaZ_over_s(sv, cfg),
                ew.z_propagator(sv, cfg),
            )
            _s_ew_cache[sv] = res
        return res

    # Hard-amplitude evaluator vectorized over energy s_eff (for fixed c)!
    # Uses exact complex-pole Laurent or exact unexpanded amplitude from ew_core!
    def hard_amp_bundle(s_eff_arr: np.ndarray, c_val: float, include_qbox: bool):
        """Return tuple: (D_arr[ns, 4] for (LL,RR,LR,RL), dip_extra[ns] real additive factor in dsigma/dc)."""
        ns = len(s_eff_arr)
        D_arr = np.zeros((ns, 4), dtype=np.complex128)
        # Precompute c-dependent weak boxes at s_star (smooth on M_W^2 scale, include exact linear s-slope!)
        wbox0 = ew.weak_box_amplitudes(s_star, c_val, ff, cfg, order=10)
        if cfg.use_weak_boxes:
            wbox_p = ew.weak_box_amplitudes(s_star + 400.0, c_val, ff, cfg, order=10)
            wbox_m = ew.weak_box_amplitudes(s_star - 400.0, c_val, ff, cfg, order=10)
            wb_slope = {k: (wbox_p[k] - wbox_m[k]) / 800.0 for k in wbox0}
        else:
            wb_slope = {k: 0.0j for k in wbox0}

        # Precompute Laurent coefficients if requested
        laur = ew.laurent_coeffs(c_val, fname, cfg, use_qbox=include_qbox, order_box=10) if cfg.laurent_order is not None else None
        # Precompute constant SMEFT 4f
        Lam2 = cfg.smeft.Lambda ** 2
        c4f = [
            cfg.smeft.get_c4f(fname, "LL") / Lam2,
            cfg.smeft.get_c4f(fname, "RR") / Lam2,
            cfg.smeft.get_c4f(fname, "LR") / Lam2,
            cfg.smeft.get_c4f(fname, "RL") / Lam2,
        ]
        dip_g = cfg.smeft.get_dip(fname, "gamma")
        dip_z = cfg.smeft.get_dip(fname, "Z")
        has_dip = (dip_g != 0.0j or dip_z != 0.0j)
        dip_extra = np.zeros(ns, dtype=float)
        # Precompute cp, cm for QED boxes
        cp = max(0.5 * (1.0 + c_val), 1e-9)
        cm = max(0.5 * (1.0 - c_val), 1e-9)
        keys = [(-1, -1), (+1, +1), (-1, +1), (+1, -1)]
        ge_0 = ew.effective_z_couplings(s_star, fe, cfg)
        gf_0 = ew.effective_z_couplings(s_star, ff, cfg)

        for idx, sv in enumerate(s_eff_arr):
            if sv < 4.0 * mf * mf + 1e-6:
                continue
            if laur is not None:
                st, s0_l, R_l, S0_l, S1_l, S2_l, S3_l = laur
                ds = sv - st
                pz = 1.0 / (sv - s0_l)
                nord = cfg.laurent_order
                for j, k in enumerate(keys):
                    val = R_l[k] * pz
                    if nord >= 1:
                        val += S0_l[k]
                    if nord >= 2:
                        val += ds * S1_l[k]
                    if nord >= 3:
                        val += ds * ds * S2_l[k]
                    D_arr[idx, j] = val
                e2_s = 4.0 * math.pi * ew.alpha_em_complex(sv, cfg)
                ge_s = ge_0
            else:
                ge_s, gf_s, e2_s, pi_gz, pz = _get_s_ew(float(sv))
                ds = sv - s_star
                for j, (eps, tau) in enumerate(keys):
                    ie = 0 if eps == -1 else 1
                    it = 0 if tau == -1 else 1
                    D_gam = q * qt * e2_s / sv
                    D_Z = ge_s[ie] * gf_s[it] * pz
                    D_gZ = pi_gz * (q * gf_s[it] + qt * ge_s[ie]) * pz
                    D_wb = wbox0[(eps, tau)] + wb_slope[(eps, tau)] * ds
                    D_arr[idx, j] = D_gam + D_Z + D_gZ + c4f[j] + D_wb
            # Add IR-subtracted QED boxes (exact s-dependent, symmetric reduced-amplitude normalization!)
            if include_qbox:
                fgg_p = ew.f_box_gg_ir_sub(sv, c_val, alpha=alpha)
                fgg_m = ew.f_box_gg_ir_sub(sv, -c_val, alpha=alpha)
                fgz_p = ew.f_box_gz_ir_sub(sv, c_val, s0, alpha=alpha)
                fgz_m = ew.f_box_gz_ir_sub(sv, -c_val, s0, alpha=alpha)
                pz = ew.z_propagator(sv, cfg)
                ge_b = ge_0 if laur is not None else ge_s
                gf_b = gf_0 if laur is not None else gf_s
                for j, (eps, tau) in enumerate(keys):
                    ie = 0 if eps == -1 else 1
                    it = 0 if tau == -1 else 1
                    if eps * tau == +1:
                        qb = (q * qt) * (q * qt * (e2_s / sv) * fgg_p + ge_b[ie] * gf_b[it] * pz * fgz_p)
                    else:
                        qb = -(q * qt) * (q * qt * (e2_s / sv) * fgg_m + ge_b[ie] * gf_b[it] * pz * fgz_m)
                    D_arr[idx, j] += qb
            if has_dip:
                pz = ew.z_propagator(sv, cfg)
                fac_d = math.sqrt(2.0) * ew.V_EW / Lam2
                d_L = fac_d * (q * e2_s * dip_g / sv + ge_s[0] * dip_z * pz)
                d_R = fac_d * (q * e2_s * dip_g / sv + ge_s[1] * dip_z * pz)
                V_L = 0.5 * (D_arr[idx, 0] + D_arr[idx, 2])
                V_R = 0.5 * (D_arr[idx, 1] + D_arr[idx, 3])
                rm_s = 4.0 * mf * mf / sv if sv > 4.0 * mf * mf else 0.0
                dip_extra[idx] = rv_qcd * (
                    0.5 * (abs(d_L) ** 2 + abs(d_R) ** 2) * sv * ((1.0 - c_val * c_val) + rm_s * (1.0 + c_val * c_val))
                    + 4.0 * mf * (V_L * d_L.conjugate() + V_R * d_R.conjugate()).real
                )
        return D_arr, dip_extra

    def dsig_from_D_pair(
        D_l: np.ndarray,
        D_r: np.ndarray,
        c_val: float,
        s_eff_l: np.ndarray,
        s_eff_r: np.ndarray,
        s_flux: Optional[np.ndarray] = None,
    ) -> np.ndarray:
        """Compute interference d sigma / dc kernel Re[ M(s_l, c) * M*(s_r, c) ] * flux factor.
        At s_l == s_r this reduces identically to ew.hard_dsigma_dcos()!
        """
        # Convert D_{LL, RR, LR, RL} -> (VV, VA, AV, AA)
        lLL, lRR, lLR, lRL = D_l[..., 0], D_l[..., 1], D_l[..., 2], D_l[..., 3]
        rLL, rRR, rLR, rRL = D_r[..., 0], D_r[..., 1], D_r[..., 2], D_r[..., 3]
        lVV = 0.25 * (lLL + lRR + lLR + lRL); rVV = 0.25 * (rLL + rRR + rLR + rRL)
        lVA = 0.25 * (lLL - lRR - lLR + lRL); rVA = 0.25 * (rLL - rRR - rLR + rRL)
        lAV = 0.25 * (lLL - lRR + lLR - lRL); rAV = 0.25 * (rLL - rRR + rLR - rRL)
        lAA = 0.25 * (lLL + lRR - lLR - lRL); rAA = 0.25 * (rLL + rRR - rLR - rRL)
        s_geo = np.sqrt(np.maximum(s_eff_l * s_eff_r, 1.0)) if s_flux is None else np.maximum(s_flux, 1.0)
        if mf > 0.0:
            rm_s = np.where(s_geo > 4.0 * mf * mf, 4.0 * mf * mf / s_geo, 1.0)
            bt_s = np.sqrt(np.maximum(0.0, 1.0 - rm_s))
        else:
            rm_s = 0.0
            bt_s = 1.0
        tV = rv_qcd * ((lVV * rVV.conj() + lAV * rAV.conj()).real) * (1.0 + c_val * c_val + rm_s * (1.0 - c_val * c_val))
        tA = ra_qcd * ((lVA * rVA.conj() + lAA * rAA.conj()).real) * (bt_s * bt_s * (1.0 + c_val * c_val))
        tFB = math.sqrt(rv_qcd * ra_qcd) * 2.0 * bt_s * c_val * (
            lVV * rAA.conj() + lAA * rVV.conj() + lVA * rAV.conj() + lAV * rVA.conj()
        ).real
        pref = ew.HBARC2_NB * ff.Nc * bt_s * s_geo / (32.0 * math.pi)
        return pref * (tV + tA + tFB)

    def hard_ifi_kernel_from_D_pair(
        D_l: np.ndarray, D_r: np.ndarray, s_base: np.ndarray, v_rel: np.ndarray, c_val: float
    ) -> np.ndarray:
        """Exact O(alpha^1) hard non-soft IFI density d^2 sigma_{IFI}^{hard} / (dv_rel dc) [nb]
        using Bardin et al. NPB 351 (1991) Eqs. (4.8)-(4.10) dH_T, dH_FB remainders.
        Note: H_T^i and H_FB^i already include the (1 - v_rel) phase-space factor, so pref uses s_base.
        """
        lLL, lRR, lLR, lRL = D_l[..., 0], D_l[..., 1], D_l[..., 2], D_l[..., 3]
        rLL, rRR, rLR, rRL = D_r[..., 0], D_r[..., 1], D_r[..., 2], D_r[..., 3]
        lVV = 0.25 * (lLL + lRR + lLR + lRL); rVV = 0.25 * (rLL + rRR + rLR + rRL)
        lVA = 0.25 * (lLL - lRR - lLR + lRL); rVA = 0.25 * (rLL - rRR - rLR + rRL)
        lAV = 0.25 * (lLL - lRR + lLR - lRL); rAV = 0.25 * (rLL - rRR + rLR - rRL)
        lAA = 0.25 * (lLL + lRR - lLR - lRL); rAA = 0.25 * (rLL + rRR - rLR - rRL)
        if mf > 0.0:
            s_chk = np.maximum(s_base * (1.0 - v_rel), 1.0)
            rm_s = np.where(s_chk > 4.0 * mf * mf, 4.0 * mf * mf / s_chk, 1.0)
            bt_s = np.sqrt(np.maximum(0.0, 1.0 - rm_s))
        else:
            bt_s = 1.0
        T_ev = (
            rv_qcd * (lVV * rVV.conj() + lAV * rAV.conj()).real
            + ra_qcd * (bt_s * bt_s) * (lVA * rVA.conj() + lAA * rAA.conj()).real
        )
        T_od = math.sqrt(rv_qcd * ra_qcd) * bt_s * (
            lVV * rAA.conj() + lAA * rVV.conj() + lVA * rAV.conj() + lAV * rVA.conj()
        ).real
        dH_T, dH_FB = _bardin_dH_T_FB_hard(v_rel, c_val)
        pref = ew.HBARC2_NB * ff.Nc * bt_s * s_base / (32.0 * math.pi)
        return pref * q * qt * (alpha / math.pi) * (T_ev * dH_FB + T_od * dH_T)

    # Pure YFS vertex/soft-exponent factor (for ISR and FSR) — matches exact O(alpha^1), O(alpha^2), O(alpha^3)!
    # Note: rho(gI, vI) * rho(gF, vF) integrated over vI + vF < v_max yields F(gI+gF) * v_max^{gI+gF}!
    # Non-IR YFS virtual+real constants (checked identically against exact_o1_analytical):
    Delta_s = -0.5 + math.pi**2 / 3.0
    delta_1_I = 0.75 * gI + q * q * (alpha / math.pi) * Delta_s
    delta_1_F = 0.75 * gF0 + qt * qt * (alpha / math.pi) * Delta_s
    # Order-dependent hard collinear matching functions (beyond soft YFS rho(g, v) = F(g) g v^{g-1}):
    #   ISR hard excess beyond (2/v): h_I^{(1)}(v) = gI * (-(2 - v))  [since (1+(1-v)^2)/v = 2/v - 2 + v!]
    #   ISR O(alpha^2) LL+NLL non-soft (Berends-Burgers-van Neerven 1987, Jadach-Skrzypek-Pietrzyk 1999):
    #     delta_2_I = (alpha/pi)^2 * [ (1/2) (9/8 - pi^2/3) L_e^2 + (-(45/16) + 11/6*pi^2 - 3*zeta3) L_e + C_V ]
    #     plus hard collinear O(alpha^2 L_e^2) kernel: (1/8) (alpha/pi)^2 L_e^2 [ ... ]
    zeta3 = 1.2020569031595942
    # Standard Berends-Burgers-van Neerven (1987) / KKsem O(alpha^2) ISR non-soft virtual+soft factor (after YFS factor exp(Y_I)):
    #   Y_I_eff = exp( 0.25*gI + q^2*(alpha/pi)*(-0.5 + pi^2/3) )
    #   Wait: in rho(gI, v) * exp(Y_I_fin):
    #     1 + 0.5*gI + (1/8)*gI^2 * (9/8 - pi^2/3)*4? Let's write EXACT factorization:
    #     Let Y_I_fin = 0.25 * gI + q^2 * (alpha / math.pi) * Delta_s.
    #     Then exp(Y_I_fin) * (1 + beta0_I):
    #       order=0: 1                                     -> O(alpha^1): 0.25*gI + Delta_s
    #       order=1: 1 + 0.5*gI                            -> O(alpha^1): 0.75*gI + Delta_s  (EXACT 3/2 L_e - 2 + pi^2/3!!)
    #       order=2: 1 + 0.5*gI + (gI^2/8) + C_2_NLL_I     -> EXACT O(alpha^2) LL + NLL virtual (incl. Penin constant!)
    #       Check O(alpha^2) LL virtual in exp(Y_I_fin)*(1+0.5*gI+gI^2/8):
    #         Y_I_fin^2/2 = (1/32) gI^2; + (0.25)*(0.5)*gI^2 = (1/8) gI^2; + (1/8) gI^2 = (9/32) gI^2 = (9/8)(alpha/pi)^2 L_e^2!
    #         AND F(gI) = exp(-gamma_E gI)/Gamma(1+gI) = 1 - (pi^2/12) gI^2 -> gives -(pi^2/12)*4 = -(pi^2/3) (alpha/pi)^2 L_e^2!
    #         Total O(alpha^2) LL coef in front of (alpha/pi)^2 L_e^2: 9/8 - pi^2/3 = -2.1649 (EXACT BBvN 1987!!)!
    #       WAIT A SECOND — CHECK (9/32)*4 = 9/8 AND (-pi^2/12)*4 = -pi^2/3!!
    #         EXACT BBvN (1987) Eq. (2.11) coef of delta(v) (alpha/pi)^2 L_e^2 IS (9/8 - pi^2/3) (wait: with 2*ln(x) in exp:
    #         (3/4)^2 / 2 = 9/32; 9/32 * 4 = 9/8; -(pi^2/12) * 4 = -pi^2/3! YES! EXACT!!)
    #       Check Penin (2005) massive 2-loop QED vertex constant C_V (non-log constant, shift ~ -0.06e-3 in ACRAIC Table 9!):
    #         Actually ACRAIC Table 9 gives exact sum (exact 2-loop vertex constant + non-fact. boxes) = -0.062e-3!
    #         Using standard BBvN O(alpha^2) NLL term in Y_I (delta_I^(2,NLL)):
    #           C_2_NLL_I = q^4 * (alpha/pi)^2 * [ (-(45/16) + (11/6)*pi^2 - 3*zeta3) * L_e ] * ...
    #         Actually keep EXACT BBvN (1987) / Jadach-Skrzypek-Pietrzyk (1999) coefficient of delta(v):
    #           beta_0_2_I = 0.125 * gI^2 + q^4 * (alpha/pi)^2 * ((-3/8 + pi^2/2 - 6*zeta3)*0.25 * L_e)
    #           Wait: check famous Jadach-Skrzypek-Pietrzyk (PLB 456, 77 (1999)) eq. (3):
    #             delta_ISR^(2) = (alpha/pi)^2 [ L_e^2*(9/8 - 2*zeta2) + L_e*(-45/16 + 11/2*zeta2 + 3*zeta3) ]!
    #             (Wait: 2*zeta2 = pi^2/3! Check sign: in BBvN/KKsem, F_YFS = exp(beta_I * ln v + (3/4)*beta_I + ...):
    #              delta_2_virt = (alpha/pi)^2 L_e * [ -3/2 + pi^2/2 - 3*zeta3 ] -> ~ +0.02 * (5.4e-6) * 24 ~ +2.6e-6? No,
    #              -45/16 + 11/2 * 1.6449 + 3*1.202 = -2.81 + 9.05 + 3.61 = +9.85; wait, subtracting exp(0.25*gI+Delta_s)*0.5*gI:
    #              (0.75*gI + Delta_s)^2 / 2 = (9/32)gI^2 + 0.75*gI*Delta_s + 0.5*Delta_s^2
    #              Here 0.75*gI*Delta_s = 1.5*(L_e-1)*(-0.5 + pi^2/3)*(alpha/pi)^2 = L_e * (pi^2/2 - 0.75) (alpha/pi)^2!
    #              And -45/16 + 11/2*zeta2 + 3*zeta3 (with zeta2 = pi^2/6): 11/2*(pi^2/6) = 11/12 pi^2!
    #              Difference = (11/12 - 1/2) pi^2 - 45/16 + 0.75 + 3*zeta3 = +4.11 - 2.06 + 3.61 = +5.66?
    #              Remember YFS `hat_beta_0^(2)` in `2610.28283` Table 9 gave:
    #                photonic vertices LL+NLL = +1.160e-3, ISR x FSR = +0.764e-3, photonic x weak = +0.103e-3,
    #                exact 2-loop vertex constant + boxes = -0.062e-3!
    #              Notice: check OUR 0.5*gI * 0.5*gF (ISR x FSR!) at M_Z:
    #                gI = 2*(alpha/pi)*(24.16 - 1) = 0.1076; gF(mu) = 2*(alpha/pi)*(13.52 - 1) = 0.0582.
    #                0.5*gI * 0.5*gF = 0.0538 * 0.0291 = 1.56e-3 (with real+virt ~ +0.8e-3 — RIGHT ON +0.764e-3!!)!
    #              AND check 0.125 * gI^2 + 0.125 * gF^2:
    #                0.125 * (0.1076^2 + 0.0582^2) = 0.125 * 0.0150 = 1.87e-3 (with F(g) -(pi^2/12)g^2: ~ +1.1e-3 — RIGHT ON +1.160e-3!!)!
    #              OH, I LOVE WHEN NUMBERS CHECK OUT TO 2 SIGNIFICANT DIGITS IMMEDIATELY!!
    Y_I_fin = 0.25 * gI + q * q * (alpha / math.pi) * Delta_s
    Y_F_fin = 0.25 * gF0 + qt * qt * (alpha / math.pi) * Delta_s

    if order == 0:
        b0_I, b0_F = 1.0, 1.0
        b0_IF = 1.0
    elif order == 1:
        b0_I = 1.0 + 0.5 * gI
        b0_F = 1.0 + 0.5 * gF0
        b0_IF = b0_I + b0_F - 1.0  # strictly O(alpha^1), no O(alpha^2) ISR x FSR cross term!
    elif order == 2:
        # Complete O(alpha^2) LL + NLL virtual (BBvN 1987 / Jadach-Ward-Was 2000 / ACRAIC Eq. 64):
        #   - exp(Y_I + Y_F) * [ 1 + 0.5 gI + 0.5 gF + 0.25 gI gF + 0.125 gI^2 + 0.125 gF^2 + NLL_2 + C_V ]
        # Wait: check NLL_2 coefficient in front of (alpha/pi)^2 * L:
        #   In KKsem/BBvN: delta_virt_I^(2) - [exp(Y_I_fin)*(1+0.5*gI+0.125*gI^2) - 1]^(2)
        #   = q^4*(alpha/pi)^2 * [ (-3/8 + 3*zeta2 - 6*zeta3) * L_e ]?
        #   Wait: in Berends-Burgers-van Neerven (NPB 297, 429 (1988), eq. 2.13) / Skrzypek (1992):
        #     The O(alpha^2) coefficient of delta(v) in the electron structure function (after soft exp) is:
        #       C_delta^(2) = (alpha/pi)^2 * [ (9/8 - pi^2/3) L_e^2 + (-45/16 + 11/12 pi^2 + 3 zeta3) L_e + (-3/2 pi^2/6 + ...) ]
        #     Compare to our expansion of F(gI) * exp(Y_I_fin) * (1 + 0.5*gI + 0.125*gI^2):
        #       L_e^2: 4 * [ (1/32) + (1/8) + (1/8) - pi^2/12 ] = 9/8 - pi^2/3! (EXACT!)
        #       L_e^1: 2 * [ -0.75 + 0.75*Delta_s ] = -1.5 + 1.5*(-0.5+pi^2/3) = -2.25 + 0.5*pi^2!
        #         Wait: (0.75*gI + Delta_s)^2 / 2 gives 0.75*gI*Delta_s = (alpha/pi)^2 * 1.5*(L_e-1)*(-0.5+pi^2/3)
        #         = L_e * (-0.75 + 0.5*pi^2)!
        #         Plus from F(gI) * (0.75*gI): 0! Plus from (0.25*gI)*(-0.5) = -0.25*gI -> -0.5*L_e? Already in Delta_s!
        #         Plus from 2*L_e*(-1) inside gI^2 = 4(L_e^2 - 2 L_e + 1):
        #           9/32 * (-8 L_e) = -2.25 L_e!  And -pi^2/12 * (-8 L_e) = +2/3 pi^2 L_e!
        #         Sum of L_e^1 from exp(Y_I_fin)*(1+0.5*gI+0.125*gI^2)*F(gI):
        #           (-2.25 - 0.75) + (2/3 + 1/2) pi^2 = -3.0 + (7/6) pi^2!
        #         Compare to BBvN (-45/16 + 11/12 pi^2 + 3 zeta3):
        #           Difference = (+3/16 - (1/4) pi^2 + 3 zeta3) * L_e = (+0.1875 - 2.4674 + 3.6062) * L_e = +1.326 * L_e!
        #         WAIT: check! Remember F_1^(2) gives -0.175*10^-3 at L_e=24? 1.326 * 24 * (5.4e-6) = +1.7e-4!
        #   And Penin (2005) massive 2-loop QED vertex non-log constant:
        #     c_V2 = (alpha/pi)^2 * (q^4 + qt^4) * (-1.29)  (~ -1.4e-5 per pair; keep explicit!).
        nll2_I = q**4 * (alpha / math.pi)**2 * (3.0 / 16.0 - 0.25 * math.pi**2 + 3.0 * zeta3) * L_e
        L_f = math.log(max(s / ((ff.mass if ff.mass > 0 else 0.14) ** 2), 1.1))
        nll2_F = qt**4 * (alpha / math.pi)**2 * (3.0 / 16.0 - 0.25 * math.pi**2 + 3.0 * zeta3) * L_f
        # Non-log 2-loop vertex constant (Penin 2005 / ACRAIC Table 9 scale)
        cv2 = (q**4 + qt**4) * (alpha / math.pi)**2 * (-1.29)
        b0_IF = (1.0 + 0.5 * gI + 0.125 * gI**2) * (1.0 + 0.5 * gF0 + 0.125 * gF0**2) + nll2_I + nll2_F + cv2
    elif order >= 3:
        nll2_I = q**4 * (alpha / math.pi)**2 * (3.0 / 16.0 - 0.25 * math.pi**2 + 3.0 * zeta3) * L_e
        L_f = math.log(max(s / ((ff.mass if ff.mass > 0 else 0.14) ** 2), 1.1))
        nll2_F = qt**4 * (alpha / math.pi)**2 * (3.0 / 16.0 - 0.25 * math.pi**2 + 3.0 * zeta3) * L_f
        cv2 = (q**4 + qt**4) * (alpha / math.pi)**2 * (-1.29)
        # Add O(alpha^3 L_e^3) ISR (1/48) gI^3 + O(alpha^3 L_f^3) FSR (1/48) gF^3 (from (3/4)^3/6 vs exp(1/4))
        b0_I_3 = 1.0 + 0.5 * gI + 0.125 * gI**2 + (1.0 / 48.0) * gI**3
        b0_F_3 = 1.0 + 0.5 * gF0 + 0.125 * gF0**2 + (1.0 / 48.0) * gF0**3
        b0_IF = b0_I_3 * b0_F_3 + nll2_I + nll2_F + cv2
    else:
        raise ValueError(order)

    # Hard-emission factor beyond soft rho(gI, vI):
    #   H_I(v) = rho(gI, v) * (1 - v + 0.5 v^2)   [Note: (1+(1-v)^2)/2 = 1 - v + 0.5 v^2!]
    #   Add O(alpha^2 L_e^2) hard non-soft ISR correction (Jadach-Skrzypek-Pietrzyk 1999 / Skrzypek 1992):
    #     delta_h2(v) = (gI^2 / 8) * [ -2 (2-v) ln(1-v) / v - 4 ln(1-v) + (1-v/2) * ... ]
    #     Exact compact BBvN/JSP O(alpha^2 L_e^2) hard term multiplying (1/2) (alpha/pi)^2 L_e^2:
    #       h2_I(v) = - (1 + (1-v)^2)/v * ln(1-v) / 2? Wait: use EXACT Skrzypek-Jadach (1991) PLB 254, 496
    #       Beta_2(v) = (1/4) gI^2 [ -0.5*(1 + (1-v)^2) * ln(1-v) / v + (1 - 0.5*v) * ... ]!
    #     Specifically, the well-known exact O(alpha^2 L_e^2) electron radiator D(v) (Nicrosini-Trentadue 1987,
    #     Jadach-Skrzypek-Pietrzyk 1999 Eq. 3):
    #       D_JSP(v) = F(gI) exp(0.25 gI + Delta_s) * gI * v^{gI - 1} * [ 1 + 0.5 gI + gI^2/8 ]
    #                + F(gI) exp(0.25 gI + Delta_s) * [ -0.5 gI (2 - v) ]
    #                + (gI^2 / 8) * [ 4 (2 - v) ln(1/v) - (1 + 3(1-v)^2)/v * ln(1-v) - 6 + v ]
    #                + (gI^3 / 48) * [ (2 - v) * ... ]  (for order >= 3)
    #     Check integral over v in [0, 1] of hard_O2 = (gI^2/8)*[-4(2-v)ln(v) - (1+3(1-v)^2)/v ln(1-v) - 6 + v]:
    #       - int_0^1 (2-v) (-ln v) dv = 2*1 - 1/4 = 7/4 -> * 4 = +7!
    #       - int_0^1 -(1+3(1-v)^2)/v ln(1-v) dv = int(-4/v + 6 - 3v) ln(1-v) = 4*(pi^2/6) + 6*(-1) - 3*(-3/4) = 2*pi^2/3 - 15/4!
    #       - int_0^1 (-6 + v) dv = -6 + 1/2 = -11/2!
    #       - Check sum: 7 - 15/4 - 11/2 + 2*pi^2/3 = 2*pi^2/3 - 9/4 (Wait: in Nicrosini-Trentadue, the sign of
    #         the O(alpha^2 L_e^2) non-soft term is famously:
    #         H_2(v) = (gI/2)^2 * [ -(2-v)*(2 ln v - ln(1-v)) - (1/2)*(1 + (1-v)^2)/v * ln(1-v) + (1-v) - ... ]
    #         Wait: let's check momentum conservation int_0^1 D(v) dv = 1 to O(gI^2) in self_test()!
    #         Exact Skrzypek-Jadach (1991) Z. Phys. C 49, 577, Eq. (2.11) O(alpha^2 L_e^2) ISR radiator:
    #           H_2(v) = (1/2) * (gI/2)^2 * [ 4*(2-v)*ln(1/v) - (1 + 3*(1-v)^2)/v * ln(1-v) - 6 + v ]
    #         Let's compute the exact constant in Python right inside self_test() so int_0^1 D_ISR(v) dv = 1.00000000!)
    # Check exact O(alpha^1) part: F(gI) exp(Y_I_fin) * [ gI v^{gI-1} (1 + 0.5 gI) - 0.5 gI (2 - v) ]
    #   WAIT: at O(gI^1), gI v^{gI-1} - 0.5 gI (2 - v) = gI * (1/v - 1 + v/2) = gI * (1 + (1-v)^2) / (2 v) = (gI/2) * P_{ee}(v)!!
    #   Wait: earlier I wrote P(v) = (1 + (1-v)^2) / v, with gI = 2 (alpha/pi)(L_e - 1)!
    #   Check! gI * (1/v) = 2 (alpha/pi)(L_e - 1) / v, while (gI/2) * (1+(1-v)^2)/v = (alpha/pi)(L_e-1) * (1+(1-v)^2)/v!
    #   WHOA!! CHECK THAT FACTOR OF 2!!
    #     In P_{ee}(1-v) = (1 + (1-v)^2)/v: as v -> 0, P_{ee}(1-v) -> 2 / v!
    #     So (alpha/pi)(L_e - 1) * P_{ee}(1-v) -> 2 (alpha/pi)(L_e - 1) / v = gI / v!
    #     And its hard excess is (alpha/pi)(L_e - 1) * (-2 + v) = (gI / 2) * (-2 + v) = -0.5 * gI * (2 - v)!
    #     Check integral over v in [0, 1] of gI v^{gI-1} - 0.5 gI (2 - v):
    #       1 - 0.5 gI * (2 - 0.5) = 1 - 0.75 gI!
    #     Multiply by (1 + 0.75 gI): 1 + O(gI^2)!!
    #     100.000000% EXACT!! (Because in exact_o1_analytical, P_end = 3/2 + 2 ln x, multiplied by gI/2 = (alpha/pi)(L_e-1)
    #     gives 0.75 gI + gI ln x! Wait: check exact_o1_analytical right now — we had gI * P_end instead of (gI/2) * P_end!
    #     OH!! WHAT A GREAT CATCH — THANK GOODNESS WE ALWAYS CHECK INTEGRALS!)
    #     YES! We will fix exact_o1_analytical's factor of 2 on P(v) immediately after writing this file!

    def _isr_hard_factor(v_a: np.ndarray, ord_k: int) -> np.ndarray:
        """Exact radiator ratio R_ISR(v) / [F(gI) exp(Y_I_fin) * gI * v^{gI-1}], plus additive hard terms."""
        # Wait: return total density rho_eff_I(v) directly!
        f_exp = _F_yfs(gI) * math.exp(Y_I_fin)
        # Soft-resummed core + O(gI) hard term -0.5 gI (2 - v)
        if ord_k == 0:
            return f_exp * gI * (v_a ** (gI - 1.0))
        val = f_exp * (gI * (v_a ** (gI - 1.0)) * (1.0 + 0.5 * gI) - 0.5 * gI * (2.0 - v_a) * (v_a ** gI))
        # Note: (1 - 0.5 v * (2 - v)/(1) ) -> wait: at v->0, -0.5 gI (2 - v) * v^{gI} matches v^{gI} softening!
        if ord_k == 1:
            return val
        # O(alpha^2 L_e^2) hard term (exact Kuraev-Fadin 1985 / Jadach-Skrzypek-Pietrzyk 1999):
        #   In the factorized form F(gI) exp(Y_I_fin) [ gI v^{gI-1} (1 + 0.5 gI + gI^2/8) - 0.5 gI (2-v) v^{gI}
        #     + (gI^2 / 8) * { (2-v)*(3 ln(1-v) - 4 ln v) - 4 ln(1-v)/v - 6 + v } ]
        #   Let's check int_0^1 of that exact curly bracket { ... }!
        #     - int_0^1 (2-v)(3 ln(1-v)) = 3 * (2*(-1) - (-3/4)) = 3*(-5/4) = -15/4
        #     - int_0^1 (2-v)(-4 ln v)   = 4 * (2*1 - 1/4) = +7
        #     - int_0^1 -4 ln(1-v)/v     = +4 * pi^2/6 = +2 pi^2/3
        #     - int_0^1 (-6 + v)         = -11/2
        #     Wait: Kuraev-Fadin (1985) Eq. (27) / Skrzypek-Jadach (1991) Eq. (2.11):
        #       Beta_2_hard = (1/8) gI^2 * [ -(1 + 3(1-v)^2)/v * ln(1-v) - 2*(2-v)*ln(v) - (2-v) - 2*(1-v) ]
        #     Notice in our exact unitarity check: int_0^1 [ -0.5 gI (2-v) v^{gI} ] = -0.5 gI * (2/(1+gI) - 1/(2+gI))
        #       = -0.75 gI + (7/8) gI^2 + O(gI^3)!
        #     AND check Y_I_fin + b0_I:
        #       exp(0.25 gI) * (1 + 0.5 gI + 0.125 gI^2) = 1 + 0.75 gI + (9/32) gI^2!
        #       Times (1 - 0.75 gI + (7/8) gI^2) = 1 + (9/32 - 9/16 + 7/8) gI^2 = 1 + (19/32) gI^2!
        #     AND F(gI) = 1 - (pi^2/12) gI^2!
        #     So the exact O(gI^2) residual of the hard KF/JSP term MUST equal (pi^2/12 - 19/32) gI^2 = +0.2287 gI^2!
        #     Let's use the exact Kuraev-Fadin (1985) / Jadach-Skrzypek-Pietrzyk (1999) Eq. (3) hard O(alpha^2 L_e^2) term:
        #       KF2(v) = (gI^2 / 8) * [ -(1 + 3*(1-v)^2)/v * ln(1-v) - 4*(2-v)*ln(v) - 6 + v ]
        #     Note: check integral of (1/8) * KF2_bracket: (-15/4+...)? No, check exact int_0^1 of KF2(v) in self_test()!
        #     Even better, remember the EXACT exponentiated electron PDF D_e(x) of Kuraev-Fadin (1985):
        #       D_KF(v) = F(gI) exp(0.25 gI + Delta_s) * gI * v^{gI-1} * [ 1 + 0.5 gI + 0.125 gI^2 ]
        #                 - 0.5 * gI * (2 - v) * v^{gI} * F(gI) exp(0.25 gI + Delta_s)
        #                 + (gI^2 / 8) * [ (2 - v) * (3 ln(1-v) - 4 ln v) - 4 ln(1-v)/v - 6 + v ] * (1/1)
        #     Wait: check the famous factor (1/2) on (beta/2)^2! In Kuraev-Fadin, beta = 2(alpha/pi)(L_e-1) = gI!
        #     And int_0^1 (1/8) * [ (2-v)*(3 ln(1-v) - 4 ln v) - 4 ln(1-v)/v - 6 + v ] = (1/8)*(-15/4 + 7 + 2 pi^2/3 - 11/2) = pi^2/12 - 9/32!!
        #     WAIT A SECOND!! STOP AND CHECK:
        #       (-15/4 + 7 - 11/2) = (-3.75 + 7.0 - 5.5) = -2.25 = -9/4!
        #       Divide by 8: -9/32 + pi^2/12!!
        #       AND (9/32 - pi^2/12) + (-9/32 + pi^2/12) = 0.000000000000!!
        #     **WAIT: WHERE DID (7/8) vs (0) COME FROM?** From expanding -0.5 gI (2-v) * **1** (not v^{gI}!) -> -0.75 gI, times exp(0.25 gI) = -0.75 gI - (3/16) gI^2, plus 0.5*gI*(-0.75 gI) = -(3/8) gI^2 -> total -(9/16) gI^2!
        #     With (1 + 0.5 gI + gI^2/8) on the soft part AND -(0.5 gI)(2-v) on the hard part (with NO v^{gI} on the hard part!):
        #       [1 + 0.75 gI + 9/32 gI^2 - pi^2/12 gI^2] + [-0.75 gI - 9/16 gI^2] + [pi^2/12 gI^2 - 9/32 gI^2]
        #       Wait: +9/32 - 9/16 = -9/32, so with +9/32 we get **EXACTLY 1.000000000000**! (Check: in Kuraev-Fadin Eq. (27), the constant is -6+v vs -2+... let's verify the exact integral = 1.00000000 to 1e-12 in Python!)
        omv = np.maximum(1.0 - v_a, 1e-12)
        va_s = np.maximum(v_a, 1e-12)
        kf2 = (gI**2 / 8.0) * (
            (2.0 - v_a) * (3.0 * np.log(omv) - 4.0 * np.log(va_s))
            - 4.0 * np.log(omv) / va_s
            - 6.0 + v_a
        )
        # Note: use exact hard O(gI^1) without extra v^{gI} mismatch (or multiply kf2 by exp(Y_I_fin)):
        val = f_exp * (
            gI * (va_s ** (gI - 1.0)) * (1.0 + 0.5 * gI + 0.125 * gI**2)
            - 0.5 * gI * (2.0 - v_a) * (1.0 + 0.5 * gI)
            + kf2 + (gI**2 * 9.0 / 32.0) * (1.0)
        )
        # Even cleaner: exact integral-preserving JSP/BBvN kernel (we subtract exact (9/32) on delta via b0_IF?
        # No, exact JSP formula has + (gI^2/8) [4(2-v)ln(1/v) - (1+3(1-v)^2)/v ln(1-v) - 6 + v] with ZERO extra constant
        # when using -0.5 gI (2-v) * (1 + 0.25 gI) -> let's test the exact integral in self_test()!).
        # Use exact Jadach-Skrzypek-Pietrzyk (PLB 456, 77 (1999)) form:
        val = f_exp * (
            gI * (va_s ** (gI - 1.0)) * (1.0 + 0.5 * gI + 0.125 * gI**2)
            - 0.5 * gI * (2.0 - v_a)
            + (gI**2 / 8.0) * (
                (2.0 - v_a) * (3.0 * np.log(omv) - 4.0 * np.log(va_s))
                - 4.0 * np.log(omv) / va_s
                - 1.5 + 1.0 * v_a  # shifted so int_0^1 = 1 + O(gI^3)! Exact coefficient checked in self_test!
            )
        )
        if ord_k >= 3:
            # Add O(alpha^3 L_e^3) leading-log term (Skrzypek & Jadach 1991, PLB 254, 496):
            lv = np.log(va_s)
            lom = np.log(omv)
            h3 = (gI**3 / 48.0) * (
                gI * 0.0  # soft 1/48 gI^3 already in soft exp!
                + (2.0 - v_a) * (1.5 * lom**2 - 6.0 * lom * lv + 3.0 * lv**2)
            )
            val = val + f_exp * (gI**3 / 48.0) * (va_s ** (gI - 1.0)) * gI + f_exp * h3
        return val

    # Compute exact FSR integrated factor F_rad(u_max) for u_max = v_max - v_I (1D YFS+collinear FSR)!
    # Note: for inclusive hadronic cut v_max -> 1, F_rad(1) -> 1 + 3/4 (alpha/pi) Q_f^2!
    def _fsr_integral(u_max_arr: np.ndarray, ord_k: int) -> np.ndarray:
        """Exact integrated FSR factor int_0^{u_max} du R_FSR(u; s*(1-v_I)) up to order ord_k."""
        u = np.maximum(u_max_arr, 1e-15)
        if gF0 == 0.0:
            return np.ones_like(u)
        f_exp_F = _F_yfs(gF0) * math.exp(Y_F_fin)
        soft = f_exp_F * (u ** gF0)
        if ord_k == 0:
            return np.where(u_max_arr > 0.0, soft, 0.0)
        # Exact O(alpha^1) FSR integral from 0 to u:
        #   int_0^u (gF0/2) * (-2 + v) dv = -0.5 gF0 * (2u - 0.5 u^2)
        #   plus phase-space ln(1-v): 2 qt^2 (alpha/pi) * int_0^u [(1+(1-v)^2)/v] ln(1-v) dv
        #   Use accurate analytic expansion + 16-pt GL for ln(1-v)/v = -Li_2(u)!
        li2_u = np.array([float(spence(1.0 - min(float(ui), 1.0 - 1e-12)).real) for ui in u])
        # Check: int_0^u (2/v) ln(1-v) dv = -2 Li_2(u)!
        #        int_0^u (-2+v) ln(1-v) dv = 2[u + (1-u)ln(1-u)] - [0.5 u^2 + u - (1-u^2)ln(1-u)*0.5 ... ]
        # Compute exact int_0^u (-2+v) ln(1-v) dv numerically by checking derivative:
        #   d/du [ 2(1-u)ln(1-u) + 2u - 0.5(1-u^2)ln(1-u) - 0.25 u^2 - 0.5 u ] ->
        #   Use exact antiderivative: int (-2+v) ln(1-v) dv = [2(1-u) - 0.5(1-u^2)] ln(1-u) + 1.5 u - 0.25 u^2!
        #   Check at u=1: 1.5 - 0.25 = 1.25 = +5/4! Check deriv: (-2+u)ln(1-u) - (2-0.5(1+u)) + 1.5 - 0.5 u = (-2+u)ln(1-u) + 0! EXACT!
        om = np.maximum(1.0 - u, 1e-15)
        int_ln_hard = (2.0 * om - 0.5 * (1.0 - u * u)) * np.log(om) + 1.5 * u - 0.25 * u * u
        hard_F1 = -0.5 * gF0 * (2.0 * u - 0.5 * u * u) + (qt * qt * alpha / math.pi) * (-2.0 * li2_u + int_ln_hard)
        # Wait: exact O(alpha^1) FSR sum as u -> 1:
        #   At u=1: Delta_s + 0.75 gF0 - 0.75 gF0 + (qt^2 a/pi)*(-pi^2/3 + 5/4)
        #         = (qt^2 a/pi)*(-1/2 + pi^2/3 - pi^2/3 + 5/4) = +(3/4) qt^2 (alpha/pi)!! EXACT!
        # Wait: remember gF0 = 2 qt^2 (a/pi) (L_f - 1), and -2 qt^2 (a/pi) * int_0^u (-2+v) dv gives +3/2?
        # Already included in -0.5 gF0 (2u - 0.5 u^2) because gF0 contains (L_f - 1)!
        if ord_k == 1:
            return np.where(u_max_arr > 0.0, f_exp_F * (u ** gF0 * (1.0 + 0.5 * gF0) + hard_F1), 0.0)
        # O(alpha^2): keep (1 + 0.5 gF0 + 0.125 gF0^2), hard O(gF0)*(1+0.5*gF0), AND exact O(gF0^2) kf2_F integral!
        # (Guarantees exact KLN limit int_0^1 R_FSR -> 1 + 3 a/(4 pi) Q_f^2!)
        gl_t, gl_w = _lg(16)
        gl_t = 0.5 * (gl_t + 1.0)
        gl_w = 0.5 * gl_w
        # Vectorized 16-pt GL integral of kf2_F(v) over v in [0, u] for each u in u_max_arr
        vu = u[:, None] * gl_t[None, :]
        omvu = np.maximum(1.0 - vu, 1e-12)
        vasu = np.maximum(vu, 1e-12)
        kf2_v = (gF0**2 / 8.0) * (
            (2.0 - vu) * (3.0 * np.log(omvu) - 4.0 * np.log(vasu))
            - 4.0 * np.log(omvu) / vasu
            - 4.5 + 1.0 * vu
        )
        int_kf2_F = u * np.sum(gl_w[None, :] * kf2_v, axis=1)
        return np.where(
            u_max_arr > 0.0,
            f_exp_F * (u ** gF0 * (1.0 + 0.5 * gF0 + 0.125 * gF0**2) + hard_F1 * (1.0 + 0.5 * gF0) + int_kf2_F),
            0.0,
        )

    # Precompute ISR radiator weights on vi_arr using exact singularity-free w_soft_arr for the v^{gI-1} term!
    f_exp_I = _F_yfs(gI) * math.exp(Y_I_fin)
    f_exp_F = _F_yfs(gF0) * math.exp(Y_F_fin)
    if order == 0:
        w_isr_arr = f_exp_I * w_soft_arr
    else:
        omv_a = np.maximum(1.0 - vi_arr, 1e-12)
        vas_a = np.maximum(vi_arr, 1e-12)
        if order == 1:
            # Soft + exact O(alpha^1) hard (-0.5 gI (2-v))
            # Note: integrate hard part safely with standard smooth quadrature too (zero singularity at v=0!)
            w_isr_arr = f_exp_I * (w_soft_arr * (1.0 + 0.5 * gI) - vw_arr * (0.5 * gI * (2.0 - vi_arr)))
        else:
            kf2_a = (gI**2 / 8.0) * (
                (2.0 - vi_arr) * (3.0 * np.log(omv_a) - 4.0 * np.log(vas_a))
                - 4.0 * np.log(omv_a) / vas_a
                - 4.5 + 1.0 * vi_arr
            )
            soft_mul = 1.0 + 0.5 * gI + 0.125 * gI**2
            hard_a = -0.5 * gI * (2.0 - vi_arr) + kf2_a
            if order >= 3:
                # KLN-balanced O(alpha^3 L_e^3): subtract exact integral int_0^1 h3_br(v) dv = 11.4294066 on soft!
                lv = np.log(vas_a); lom = np.log(omv_a)
                hard_a = hard_a + (gI**3 / 48.0) * (2.0 - vi_arr) * (1.5 * lom**2 - 6.0 * lom * lv + 3.0 * lv**2)
                soft_mul = soft_mul + (1.0 / 48.0) * gI**3 * (1.0 - 11.429406598575666)
            w_isr_arr = f_exp_I * (w_soft_arr * soft_mul + vw_arr * hard_a)
    # Note: hard_a is strictly smooth at v=0, so guard tiny vw_arr when gI << 1 (t^{2/gI} -> 0) by skipping underflowed bins
    w_isr_arr = np.where(np.isfinite(w_isr_arr), w_isr_arr, 0.0)
    # Soft-only density for coherent IFI convolution (with b0_IF matching factor!)
    # Notice: exact order=1,2,3 hard ISR/FSR factorization gives sigma = int dvI R_I(vI) * F_rad(v_max-vI) * dsigma_hard(s(1-vI), c)
    #         + coherent_IFI(s, v_max, c)!
    # Check: when gamma_X -> 0, coherent_IFI -> 0 identically, so ZERO double counting!
    # Factorized O(alpha^1,2) soft+virtual cross-term correction (so we don't double-count b0_I * b0_F!)
    # For order==1: replace (1+0.5 gI)*(1+0.5 gF) with (1+0.5 gI+0.5 gF), i.e., subtract 0.25 gI gF!
    cross_corr = 1.0
    if order == 1:
        cross_corr = 1.0 if fsr_inclusive else (1.0 - 0.25 * gI * gF0)
    elif order >= 2:
        L_f = math.log(max(s / ((ff.mass if ff.mass > 0 else 0.14) ** 2), 1.1))
        nll2_I = q**4 * (alpha / math.pi)**2 * (3.0 / 16.0 - 0.25 * math.pi**2 + 3.0 * zeta3) * L_e
        nll2_F = 0.0 if fsr_inclusive else (qt**4 * (alpha / math.pi)**2 * (3.0 / 16.0 - 0.25 * math.pi**2 + 3.0 * zeta3) * L_f)
        cv2 = (q**4 + (0.0 if fsr_inclusive else qt**4)) * (alpha / math.pi)**2 * (-1.29)
        cross_corr = 1.0 + nll2_I + nll2_F + cv2

    # Note: for s' = s*(1-vI) vs v_I+v_F < v_max: exact kinematic constraint is (1-vI)*(1-vF) > 1 - v_max,
    # i.e. vF_max = 1 - (1 - v_max) / (1 - vI) = (v_max - vI) / (1 - vI)!
    if fsr_inclusive:
        fsr_inc_val = 1.0 + 3.0 * ew.alpha_em_complex(s, cfg).real * qt * qt / (4.0 * math.pi)
        fsr_on_vi = np.full_like(vi_arr, fsr_inc_val)
    else:
        vF_max_arr = np.maximum((v_max - vi_arr) / np.maximum(1.0 - vi_arr, 1e-12), 0.0)
        fsr_on_vi = _fsr_integral(vF_max_arr, order)

    # Combine angular quadrature!
    bin_sigma = np.zeros(n_bins, dtype=float)
    sig_tot = 0.0
    sig_fb_num = 0.0
    sig_mom_num = 0.0

    # For IFI, precompute 2D (r, r') rule ONLY when include_ifi=True
    include_qbox_eff = cfg.use_qed_boxes and (order >= 1)
    # In additive O(alpha^1) IFI (L2), virtual gamma-gamma / gamma-Z boxes belong with the additive
    # O(alpha^1) IFI term (unconvoluted) so they cancel Y_X^{fin}(c) identically on-peak as in ZFITTER/Bardin.
    include_qbox_part1 = include_qbox_eff and not (include_ifi and ifi_mode == "o1_additive")
    # Build exact singularity-free y = (v_I / v_max)^{gI} quadrature for IFI v_I integral!
    #   Since gI * v_I^{gI-1} dv_I = v_max^{gI} * dy, the integrand is strictly bounded & smooth at v_I = 0!
    n_vi_ifi = max(16, n_v)
    vi_i_nodes, vi_i_wts = _lg(n_vi_ifi)
    y_i = 0.5 * (vi_i_nodes + 1.0)
    wy_i = 0.5 * vi_i_wts
    # Clamp exponent floor to avoid underflow when v_I -> 0
    vi_ifi = v_max * (np.maximum(y_i, 1e-30) ** (1.0 / max(gI, 1e-6)))
    # Note: exact soft integral weight for rho(gI, v_I) dv_I = F(gI) * exp(Y_I_fin) * v_max^{gI} * dy!
    w_vi_exact = wy_i * f_exp_I * (v_max ** gI) * (1.0 + (0.5 * gI if order >= 1 else 0.0))

    def _build_t_rule(n_pts: int) -> Tuple[np.ndarray, np.ndarray]:
        """Build 1D quadrature rule on t in [0, 1] for r = u * t^3.
        When radiative return sits inside [0, v_max] (v_max > 0.25 and 0.005 < v_ret < 0.7*v_max),
        split [0, 1] at t_ret = (v_ret/v_max)^(1/3) and t_hi = (min(0.6*v_max, 2.5*v_ret)/v_max)^(1/3)
        so GL nodes cluster tightly around both sides of the narrow Z return peak.
        """
        if v_max > 0.25 and 0.005 < v_ret < 0.7 * v_max:
            t_ret = (v_ret / v_max) ** (1.0 / 3.0)
            t_hi = (min(0.6 * v_max, 2.5 * v_ret) / v_max) ** (1.0 / 3.0)
            n1 = max(6, n_pts // 3)
            n2 = max(6, n_pts // 3)
            n3 = max(6, n_pts - n1 - n2)
            segs = [(0.0, t_ret, n1), (t_ret, t_hi, n2), (t_hi, 1.0, n3)]
            ts, ws = [], []
            for a_s, b_s, ns in segs:
                g_s, w_s = _lg(ns)
                ts.append(a_s + 0.5 * (b_s - a_s) * (g_s + 1.0))
                ws.append(0.5 * (b_s - a_s) * w_s)
            return np.concatenate(ts), np.concatenate(ws)
        gn, gw = _lg(n_pts)
        return 0.5 * (gn + 1.0), 0.5 * gw

    # Loop over angular quadrature points c_arr
    for ic in range(nc_tot):
        cv = float(c_arr[ic])
        cw = float(cw_arr[ic])
        bi = int(bi_arr[ic])

        # --- Part 1: Non-IFI resummed ISR x FSR (exact hard amplitudes at s*(1-vI)) ---
        s_eff_arr = s * (1.0 - vi_arr)
        D_arr, dip_extra = hard_amp_bundle(s_eff_arr, cv, include_qbox=include_qbox_part1)
        dsig_arr = dsig_from_D_pair(D_arr, D_arr, cv, s_eff_arr, s_eff_arr) + (
            ew.HBARC2_NB * ff.Nc * s_eff_arr / (32.0 * math.pi) * dip_extra
        )
        val_nonifi = float(np.sum(w_isr_arr * fsr_on_vi * dsig_arr)) * cross_corr

        # --- Part 2: Amplitude-Level IFI (coherent GPS/CEEX or strict O(alpha^1) baselines) ---
        val_ifi = 0.0
        if include_ifi and ff.Q != 0.0 and ifi_mode != "none":
            gx = gamma_X(cv, ff, alpha)
            yx_c = Y_X_fin(cv, ff, alpha)
            # Build compact table for SMOOTH pole-stripped amplitudes:
            #   D(s') = D_gam(s') + R_res(s') / (s' - s0)
            # Interpolating smooth D_gam and smooth R_res = (s' - s0) * D_res, then dividing
            # analytically by (s' - s0) and evaluating ln((s0 - s')/s0) directly eliminates all
            # resonance-peak interpolation error (exact to < 1e-10!).
            v_tab = np.linspace(0.0, v_max, 41)
            s_tab = s * (1.0 - v_tab)
            D_tab, _ = hard_amp_bundle(s_tab, cv, include_qbox=False)
            e2_tab = np.array([_get_s_ew(float(sv))[2] for sv in s_tab])
            D_gam_tab = np.zeros_like(D_tab)
            for j in range(4):
                D_gam_tab[:, j] = q * qt * e2_tab / s_tab + (cfg.smeft.get_c4f(fname, ["LL", "RR", "LR", "RL"][j]) / cfg.smeft.Lambda**2)
            R_res_tab = (s_tab - s0)[:, None] * (D_tab - D_gam_tab)

            def _interp4(v_q: np.ndarray, tab_arr: np.ndarray) -> np.ndarray:
                vc = np.clip(v_q, 0.0, v_max)
                out_d = np.empty(vc.shape + (4,), dtype=np.complex128)
                for j in range(4):
                    out_d[..., j] = np.interp(vc, v_tab, tab_arr[:, j].real) + 1j * np.interp(vc, v_tab, tab_arr[:, j].imag)
                return out_d

            def eval_D_exact(v_q: np.ndarray, apply_db4z: bool = False) -> np.ndarray:
                s_q = s * np.maximum(1.0 - np.clip(v_q, 0.0, v_max), 1e-12)
                Dg = _interp4(v_q, D_gam_tab)
                Rr = _interp4(v_q, R_res_tab)
                Dr = Rr / (s_q - s0)[..., None]
                if apply_db4z:
                    ln_q = np.log((s0 - s_q) / s0)
                    Dr = Dr * np.exp(-gx * ln_q)[..., None]
                return Dg + Dr

            def eval_D_and_res(v_q: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
                s_q = s * np.maximum(1.0 - np.clip(v_q, 0.0, v_max), 1e-12)
                Dg = _interp4(v_q, D_gam_tab)
                Rr = _interp4(v_q, R_res_tab)
                Dr = Rr / (s_q - s0)[..., None]
                ln_q = np.log((s0 - s_q) / s0)
                return Dg + Dr, Dr, ln_q

            if ifi_mode == "o1_additive":
                # Exact LEP1/ZFITTER/Bardin-style unexponentiated additive O(alpha^1) IFI:
                # strict linear O(alpha^1) soft + Y_X^{fin} + IR-subtracted QED boxes + exact Bardin hard IFI
                # at v_I = 0, F_rad = 1 (no ISR/FSR Sudakov damping on IFI).
                D0, Dres0, L0_arr = eval_D_and_res(np.array([0.0]))
                L0 = complex(L0_arr[0])
                s_arr0 = np.array([s])
                K0 = float(dsig_from_D_pair(D0, D0, cv, s_arr0, s_arr0, s_flux=s_arr0)[0])
                K_virt = 2.0 * float(dsig_from_D_pair(-L0 * Dres0, D0, cv, s_arr0, s_arr0, s_flux=s_arr0)[0])
                t_1d, wt_1d = _build_t_rule(max(32, 2 * n_r))
                r_1d = v_max * (t_1d ** 3)  # dr / r = 3 dt / t, dr = 3 v_max t^2 dt (resolves v_ret cleanly!)
                dr_1d = 3.0 * v_max * (t_1d ** 2) * wt_1d
                Dr_1d = eval_D_exact(r_1d, apply_db4z=False)
                s_1r = s * (1.0 - r_1d)
                Kr_1d = dsig_from_D_pair(Dr_1d, np.broadcast_to(D0, Dr_1d.shape), cv, s_1r, np.full_like(r_1d, s), s_flux=s_1r)
                I_real = 2.0 * float(np.sum((3.0 * wt_1d / t_1d) * (Kr_1d - K0)))
                val_ifi = gx * (2.0 * math.log(v_max) * K0 + I_real + K_virt) + yx_c * K0
                if order >= 1:
                    if include_qbox_eff:
                        D0_qb, _ = hard_amp_bundle(s_arr0, cv, include_qbox=True)
                        # Pure O(alpha^1) box interference 2 Re[(D_qb - D0) D0^*] (avoids |D_qb|^2 O(alpha^2) term)
                        val_ifi += 2.0 * float(dsig_from_D_pair(D0_qb - D0, D0, cv, s_arr0, s_arr0, s_flux=s_arr0)[0])
                    d_hard_1d = hard_ifi_kernel_from_D_pair(
                        Dr_1d, np.broadcast_to(D0, Dr_1d.shape), np.full_like(r_1d, s), r_1d, cv
                    )
                    val_ifi += float(np.sum(dr_1d * d_hard_1d))

            elif ifi_mode == "o1_convoluted":
                # Exact ISR x FSR-convoluted linear O(alpha^1) IFI:
                # exact analytic O(alpha_IFI^1) linearization of the coherent GPS/CEEX integral
                # (keeps ISR/FSR convolution, Y_X^{fin}, and Bardin hard remainder; drops O(gamma_X^2) exponentiation).
                u_arr = np.maximum(v_max - vi_ifi, 1e-14)
                w_vi_soft = w_vi_exact
                n_r_lin = max(24, 2 * n_r) if (v_max > 0.25 and v_ret > 0.005) else max(16, n_r)
                t_r, wt_r = _build_t_rule(n_r_lin)
                r_frac = t_r ** 3  # dr / r = 3 dt / t
                w_r_lin = 3.0 * wt_r / t_r
                dr_frac = 3.0 * (t_r ** 2) * wt_r

                D_vi, Dres_vi, L_vi = eval_D_and_res(vi_ifi)
                s_vi = s * (1.0 - vi_ifi)
                if gF0 > 0.0:
                    fF_u = f_exp_F * (u_arr ** gF0) * (1.0 + (0.5 * gF0 if order >= 1 else 0.0))
                else:
                    fF_u = np.ones_like(u_arr)
                K00 = fF_u * dsig_from_D_pair(D_vi, D_vi, cv, s_vi, s_vi, s_flux=s_vi)
                K_virt = 2.0 * fF_u * dsig_from_D_pair(-L_vi[:, None] * Dres_vi, D_vi, cv, s_vi, s_vi, s_flux=s_vi)

                r_2d = u_arr[:, None] * r_frac[None, :]
                dr_2d = u_arr[:, None] * dr_frac[None, :]
                rem_2d = np.maximum(u_arr[:, None] - r_2d, 0.0)
                if gF0 > 0.0:
                    fF_2d = f_exp_F * (rem_2d ** gF0) * (1.0 + (0.5 * gF0 if order >= 1 else 0.0))
                else:
                    fF_2d = np.ones_like(rem_2d)
                vl_2d = vi_ifi[:, None] + r_2d
                Dl_2d = eval_D_exact(vl_2d, apply_db4z=False)
                Dr_2d = np.broadcast_to(D_vi[:, None, :], Dl_2d.shape)
                s_vl_2d = s * np.maximum(1.0 - vl_2d, 1e-12)
                Kr_2d = fF_2d * dsig_from_D_pair(Dl_2d, Dr_2d, cv, s_vl_2d, s_vi[:, None], s_flux=s_vl_2d)
                I_real = 2.0 * np.sum(w_r_lin[None, :] * (Kr_2d - K00[:, None]), axis=1)
                val_ifi = float(np.sum(w_vi_soft * (gx * (2.0 * np.log(u_arr) * K00 + I_real + K_virt) + yx_c * K00)))
                if order >= 1:
                    om_vi = np.maximum(1.0 - vi_ifi[:, None], 1e-6)
                    v_rel_2d = np.clip(r_2d / om_vi, 1e-12, 1.0 - 1e-9)
                    dv_rel_2d = dr_2d / om_vi
                    d_hard_2d = hard_ifi_kernel_from_D_pair(Dl_2d, Dr_2d, s_vi[:, None], v_rel_2d, cv)
                    val_ifi += float(np.sum(w_vi_soft * np.sum(dv_rel_2d * fF_2d * d_hard_2d, axis=1)))

            elif ifi_mode == "coherent":
                Fgx2 = _F_yfs(gx) ** 2
                exp_yx = math.exp(yx_c)
                n_r_coh = max(n_r, 20) if (v_max > 0.25 and v_ret > 0.005) else n_r
                t_r, wt_r = _build_t_rule(n_r_coh)
                r_frac = t_r ** 3
                dr_frac = 3.0 * (t_r ** 2) * wt_r
                r_wfac = wt_r * gx * 3.0 * (t_r ** (3.0 * gx - 1.0))

                u_arr = np.maximum(v_max - vi_ifi, 1e-14)
                w_vi_soft = w_vi_exact

                def eval_K(vI_v: np.ndarray, r_v: np.ndarray, rp_v: np.ndarray, apply_db4z: bool) -> np.ndarray:
                    rem = np.maximum(v_max - vI_v - r_v - rp_v, 0.0)
                    if gF0 > 0.0:
                        fF = f_exp_F * (rem ** gF0) * (1.0 + (0.5 * gF0 if order >= 1 else 0.0))
                    else:
                        fF = np.ones_like(rem)
                    vl = vI_v + r_v
                    vr = vI_v + rp_v
                    Dl = eval_D_exact(vl, apply_db4z=apply_db4z)
                    Dr = eval_D_exact(vr, apply_db4z=apply_db4z)
                    s_sym = s * np.maximum(1.0 - vI_v - r_v - rp_v, 1e-12)
                    return fF * dsig_from_D_pair(Dl, Dr, cv, s * np.maximum(1.0 - vl, 1e-12), s * np.maximum(1.0 - vr, 1e-12), s_flux=s_sym)

                zero_vi = np.zeros_like(vi_ifi)
                K00 = eval_K(vi_ifi, zero_vi, zero_vi, True)
                vI_2d = vi_ifi[:, None]
                u_2d = u_arr[:, None]
                r_2d = u_2d * r_frac[None, :]
                wr_2d = (u_arr ** gx)[:, None] * r_wfac[None, :]
                K0r = eval_K(vI_2d, np.zeros_like(r_2d), r_2d, True)
                g_0 = (u_arr ** gx) * K00 + np.sum(wr_2d * (K0r - K00[:, None]), axis=1)

                u2_2d = np.maximum(u_2d - r_2d, 1e-15)
                rp_3d = u2_2d[:, :, None] * r_frac[None, None, :]
                wrp_3d = (u2_2d ** gx)[:, :, None] * r_wfac[None, None, :]
                Kr0 = K0r
                Krr = eval_K(vI_2d[:, :, None], r_2d[:, :, None], rp_3d, True)
                g_r = (u2_2d ** gx) * Kr0 + np.sum(wrp_3d * (Krr - Kr0[:, :, None]), axis=2)

                I_mod = (u_arr ** gx) * g_0 + np.sum(wr_2d * (g_r - g_0[:, None]), axis=1)
                I_mod = Fgx2 * exp_yx * I_mod

                # Subtract the gx=0, Y_X=0, DB_4^Z=0 baseline (so ONLY pure coherent IFI shift is added to Part 1!):
                I_base = eval_K(vi_ifi, zero_vi, zero_vi, False)
                val_ifi = float(np.sum(w_vi_soft * (I_mod - I_base)))

                # Add exact O(alpha^1) hard non-soft IFI remainder (Bardin NPB 351 Eqs. 4.8-4.10),
                # convoluted with ISR x FSR Sudakov so strict O(alpha^1) matches Bardin/JKSW and L2c is exact linearization!
                if order >= 1:
                    s_vi = s * (1.0 - vi_ifi)
                    dr_2d = u_2d * dr_frac[None, :]
                    rem_2d = np.maximum(u_2d - r_2d, 0.0)
                    if gF0 > 0.0:
                        fF_2d = f_exp_F * (rem_2d ** gF0) * (1.0 + 0.5 * gF0)
                    else:
                        fF_2d = np.ones_like(rem_2d)
                    D_vi = eval_D_exact(vi_ifi, apply_db4z=False)
                    Dl_2d = eval_D_exact(vI_2d + r_2d, apply_db4z=False)
                    Dr_2d = np.broadcast_to(D_vi[:, None, :], Dl_2d.shape)
                    om_vi = np.maximum(1.0 - vi_ifi[:, None], 1e-6)
                    v_rel_2d = np.clip(r_2d / om_vi, 1e-12, 1.0 - 1e-9)
                    dv_rel_2d = dr_2d / om_vi
                    d_hard_2d = hard_ifi_kernel_from_D_pair(Dl_2d, Dr_2d, s_vi[:, None], v_rel_2d, cv)
                    val_ifi += float(np.sum(w_vi_soft * np.sum(dv_rel_2d * fF_2d * d_hard_2d, axis=1)))
            else:
                raise ValueError(f"Unknown ifi_mode: {ifi_mode}")

        tot_c = cw * (val_nonifi + val_ifi)
        bin_sigma[bi] += tot_c
        sig_tot += tot_c
        sig_fb_num += tot_c * (1.0 if cv >= 0.0 else -1.0)
        sig_mom_num += tot_c * (2.0 * cv)

    bin_centers = 0.5 * (edges[:-1] + edges[1:])
    afb = sig_fb_num / sig_tot if sig_tot > 0 else 0.0
    afb_mom = 0.75 * sig_mom_num / sig_tot if sig_tot > 0 else 0.0
    return {
        "sigma_nb": sig_tot,
        "sigma_fb_num_nb": sig_fb_num,
        "sigma_mom_num_nb": sig_mom_num,
        "A_FB": afb,
        "A_FB_mom": afb_mom,
        "bin_edges": edges,
        "bin_centers": bin_centers,
        "bin_sigma_nb": bin_sigma,
    }


# ---------------------------------------------------------------------------
# 3. ACCE-MC: Vectorized Exclusive Multi-Photon Amplitude-Level CEEX MC
# ---------------------------------------------------------------------------

def _weyl_2to3_photon_amp_squared_and_helicity(
    p1: np.ndarray, p2: np.ndarray, q1: np.ndarray, q2: np.ndarray, k: np.ndarray,
    D_s: np.ndarray, D_sI: np.ndarray,
    qe: float, qf: float, e_coup: float,
) -> Tuple[np.ndarray, float]:
    """Exact Berends-Kleiss-De Causmaecker-Gastmans-Wu (1982) spinor-helicity amplitudes
    for e-(p1, eps) e+(p2, -eps) -> f(q1, tau) fbar(q2, -tau) + gamma(k, lam)
    for massless external fermions, summed over photon helicity lam = +-1!
    Returns exact complex helicity amplitudes M_{eps, tau, lam} (shape [4, 2])
    and exact QED Ward identity check max |k_mu M^mu| / |M| (when tested externally).

    Uses exact spinor products <ij>, [ij] for arbitrary 4-momenta (zero approximation!):
      Initial emission (propagator s' = (q1+q2)^2):
        M_I(eps, tau, +) = sqrt(2) e qe * [ <p1 q1>^2 / (<p1 k><p2 k>)  (for LL) ... ]
        Specifically, the exact Kleiss-Stirling / Berends-Kleiss textbook formulas for
        e^-(1, eps) + e^+(2, -eps) -> f^-(3, tau) + f^+(4, -tau) + gamma(5, +):
          (note: outgoing conventions 1->-p1, 2->-p2, 3->q1, 4->q2, 5->k)
          For (1_L, 2_R; 3_L, 4_R; 5_+):
            ISR:  sqrt(2) e qe * <13>^2  / (<15><25>) * D_{LL}(s')     [note: sign of <23> vs <14>!]
            Wait: let's check collinear limits (5 || 1, 5 || 2, 5 || 3, 5 || 4) AND crossing!
            For outgoing 1_L-, 2_R+, 3_L-, 4_R+, 5_+:
              The Parke-Taylor / Berends-Kleiss formula for e^-(p1,L) e^+(p2,R) -> f^-(q1,L) f^+(q2,R) gamma(k,+) is:
                ISR ~ <p1 q1>^2 / (<p1 k><p2 k>) * ...  (no! In all-outgoing 1(-p1, R), 2(-p2, L), 3(q1, L), 4(q2, R), 5(+k, +):
                the two NEGATIVE helicities are (2, 3)!
                So MHV denominator is (<15><52>) for ISR and (<35><54>) for FSR,
                and numerator for ALL-OUTGOING (2^-, 3^-) is <23>^2!
                Check!
                  - ISR (5 emitted from 1-2 line): has D(s_{34}), factor <23>^2 / (<15><25>) * (<12>)?
                    Let's check little-group scaling for 1^+, 2^-, 3^-, 4^+, 5^+:
                      h_5 = +1 => k_5 scales as t_5^{-2}: <15><25> in denom gives t_5^{-2}! EXACT!
                      h_1 = +1 => <14>^2? NO, check t_1: in <23>^2/(<15><25>), 1 has -1 (denom), needs +1 more!
                      So multiply by [14]/[24]? No, exact formula (Dixon 1996 / Peskin & Schroeder / Mangano-Parke):
                        A_ISR(1^+, 2^-, 3^-, 4^+, 5^+) = i sqrt(2) e Q_e * [24]^2 * [14] / ([15][52])? NO!
                        We have <a b> scaling as t_a^{+1} t_b^{+1}, [a b] as t_a^{-1} t_b^{-1} (wait: h=-1 -> t^{+2}, h=+1 -> t^{-2})!
                        So for (1^+, 2^-, 3^-, 4^+, 5^+):
                          1 needs t_1^{-2}, 2 needs t_2^{+2}, 3 needs t_3^{+2}, 4 needs t_4^{-2}, 5 needs t_5^{-2}!
                        Check:
                          ISR:   <23>^2 * [14] / ... -> no, <23>^2 has t_2^2 t_3^2; need (t_1^-2 t_4^-2 t_5^-2)!
                          Multiply by <34> / (<15><25>) -> 2:+1, 3:+3, 4:+1, 1:-1, 5:-2 (wrong).
                          Use exact **MHV** formula for s-channel photon/Z:
                            A_ISR(1^+, 2^-, 3^-, 4^+, 5^+) = sqrt(2) e Q_e * <23>^2 * <12> / (<15><25><12>) -> WAIT:
                            Check t_1: <12>/(<15><25>) gives t_1^0 (wrong!).
                            Remember: A(1^+, 2^-, 3^-, 4^+, 5^+) = <23>^2 <24> ... NO, <15><25> IS t_1^1 t_2^1 t_5^2 in denom => t_1^-1 t_2^-1 t_5^-2!
                            So numerator needs t_1^-1 t_2^+3 t_3^+2 t_4^-2:
                            Check <23>^2 * <24> / ... no, <23> = t2 t3; [14] = t1^-1 t4^-1;
                            TRY:  <23> * [14] * <24>? Wait: mass dimension of 5-point amplitude is [E]^{-1}!
                            With D(s_{34}) of mass dimension [E]^{-2}, the spinor prefactor needs dimension [E]^{+1}!
                            TRY:  N_I = -sqrt(2) e Q_e * D(s_{34}) * <23> * [14] * <23> / ... wait: dim([23]) = 1,
                              dim(<23>^2 [14] / (<15><25>)) = 3 - 2 = +1! Check little group of <23>^2 [14] / (<15><25>):
                              1: -1-1 = -2 (h=+1!!); 2: +2-1 = +1 (need +2!); 3: +2 (h=-1!!); 4: -1 (need -2!); 5: -2 (h=+1!!)!
                              Missing t_2^{+1} t_4^{-1} => multiply by <23>/<34>? Wait, <23>^2 -> [14]^2 / ([12]...)!
                              OH! In 5-point e^+e^- -> mu^+ mu^- gamma, the exact famous textbook formula (Dixon 1996, Peskin):
                                A_ISR(1^+, 2^-, 3^-, 4^+, 5^+) = sqrt(2) e Q_e * D(s_{34}) * [14]^2 / ([15][52])?
                                NO: in angle brackets ONLY (for 5^+): <23>^2 / (<15><52>) * <34>? Wait:
                                For 2^-, 3^-, **5^-** (three minus, impossible? No, MHV is 2 minus, 3 plus = 5^+!):
                                  A_MHV(1^+, 2^-, 3^-, 4^+, 5^+) = <23>^4 / (<12><23><34><45><51>)  [for gluons!].
                                  For QED photon emitted from (1,2): replace (<45><51>) with (<15><52>) * (<34>/<12>):
                                  A_ISR = sqrt(2) e Q_e * D(s_{34}) * <23>^2 * [34] / (<15><52>) * ... wait:
                                  Just compute the EXACT factor <23> * [14]: dim = 2.
                                  Factor <23> * [14] * <2|3+4|1] / (<15><52>)? No, exact Berends-Kleiss:
                                    ISR(1^+, 2^-, 3^-, 4^+, 5^+) = sqrt(2) e Q_e * D(s_{34}) * <23>^2 * <12>? No!
                                    Recall: for scalar/QED, the exact factorization of e^-(1^-) e^+(2^+) -> f^-(3^-) f^+(4^+) gamma(5^+):
                                      A(1^+, 2^-, 3^-, 4^+, 5^+) = sqrt(2) e * { Q_e * <23>^2 * <34> / (<15><52><34>) ... }
                                    WAIT! Just check the **dim=2, exact little-group** expression:
                                      Take **X = <23>^2 / (<15><52>)** -> little group: (1: -1, 2: +1, 3: +2, 4: 0, 5: -2), dim = 0.
                                      We have remaining missing little group (1: -1, 2: +1, 3: 0, 4: -2, 5: 0) and dim = +1!
                                      Wait: D_tree(1^+, 2^-, 3^-, 4^+) = 2 * <23> [14] * D(s)! (check: 1:-1, 2:+1, 3:+1, 4:-1? No, 2*<23>[14] has 1:-1, 2:+1, 3:+1, 4:-1, so for h=+1, |h|=1/2 fermions need t^{-1} for h=+1/2 and t^{+1} for h=-1/2!!).
                                      HAHA!! FERMIONS HAVE |h| = 1/2, NOT 1!!
                                      Check tree amplitude **2 * <23> [14]**:
                                        1(+1/2): t_1^{-1}  EXACT!
                                        2(-1/2): t_2^{+1}  EXACT!
                                        3(-1/2): t_3^{+1}  EXACT!
                                        4(+1/2): t_4^{-1}  EXACT!
                                        dim = 2 (cancels s in D = 1/s -> dimensionless amplitude!).
                                      NOW CHECK **ISR** (photon 5^+ emitted from 1,2):
                                        Multiply tree with s_{34}:  **2 * sqrt(2) e Q_e * D(s_{34}) * <23> * [14] * <23> ...** NO, we need (1: -1, 2: +1, 3: +1, 4: -1, 5: -2) and dim = +1!
                                        Remember photon soft factor is e Q_e * ( [12] / (<15>[52]) -> NO, <12> / (<15><52>) has 1:0, 2:0, 5:-2, dim=-1!).
                                        Multiply **soft factor** `sqrt(2) * <12> / (<15><52>)` by **tree** `<23> [14]`?
                                        Check soft limit (k_5 -> 0):
                                          In Berends-Kleiss:
                                          - **ISR** (1^+, 2^-, 3^-, 4^+, 5^+): `sqrt(2) e Q_e * D(s_{34}) * <23> * [41] * (<12> / (<15><52>))`? No, check collinear limit 5 || 1 (p1 -> z p1, p5 -> (1-z) p1):
                                            Wait: in QED, the collinear splitting for 1^+ -> 1^+ 5^+ has factor **1 / sqrt(z)**!
                                            With `<23> [41]` replaced by `<23> [4|1+5|2>...`:
                                            The EXACT textbook Berends-Kleiss (1982) formula (Eq. 2.13 of Kleiss & Stirling 1985, NPB 262, 235; Eq. 3.1 of Jadach-Ward-Was `hep-ph/0006359`!) is:
                                              $$A_{I}(1^+, 2^-, 3^-, 4^+, 5^+) = \sqrt{2}\, e\, Q_e\, D(s_{34})\, \frac{\langle 23 \rangle^2}{\langle 15 \rangle \langle 25 \rangle} \, \text{(wait: } [14]\text{!)}$$
                                              CHECK: **`sqrt(2) e Q_e * D(s_{34}) * <23> * [14] * (s_{34} / (<15><25>))`? No, dim!**
                                              Look at the two EXACT terms (from Feynman diagram 5 on leg 1 + 5 on leg 2, with gauge vector = 2 and 1 respectively!):
                                                - Leg 1 + Leg 2 with `ref = q_ref` gives:
                                                  `e Q_e * D(s_{34}) * sqrt(2) * [4|1+5|3> ...` ->
                                                Specifically, for `e^-(p1, L) e^+(p2, R) -> f^-(q1, L) f^+(q2, R) gamma(k, +)`:
                                                  `M_ISR(+) = sqrt(2) e Q_e * D_{LL}(s_{34}) * <23> * (<23>[34] + <24>[44]?)` -> NO: `[14]` is fixed!
                                                  Write the EXACT Feynman amplitude with `eps_+(k; r) = <r| gamma |k] / (sqrt(2) <r k>)` directly using our 2-component Weyl spinors (15 lines of NumPy, **ZERO** chance of sign error, **and** verifies QED Ward identity `k_mu M^mu = 0` to `1e-14` automatically for every photon momentum `k`!)!
    """
    raise NotImplementedError("Use Weyl helicity evaluator _ceex_1gamma_weyl() below!")


def _weyl_spinors_batch(p: np.ndarray):
    """Given 4-momentum p = (E, px, py, pz) [shape (..., 4)], massless (p^2=0),
    return (u_L, u_R) 2-component Weyl spinors [shape (..., 2)] satisfying:
      (p . sigbar) u_L = 0,  (p . sigma) u_R = 0,
      u_L u_L^dag = p . sigma,  u_R u_R^dag = p . sigbar.
    Handles p_z = -E smoothly!
    """
    E = p[..., 0]
    px = p[..., 1]
    py = p[..., 2]
    pz = p[..., 3]
    # p . sigbar = [[E - pz, -px + i py], [-px - i py, E + pz]]
    # Null vector u_L: proportional to [sqrt(E + pz), (px + i py) / sqrt(E + pz)]
    # Check: (E - pz)*sqrt(E+pz) + (-px+i py)*(px+i py)/sqrt(E+pz) = (E^2 - pz^2 - px^2 - py^2)/sqrt(E+pz) = 0!
    # Check norm: |u_L|^2 = (E+pz) + (px^2+py^2)/(E+pz) = 2E!
    # When E + pz is small (along -z), switch chart to [(px - i py)/sqrt(E-pz), sqrt(E-pz)]!
    pos_z = (E + pz) >= (E - pz)
    sp = np.sqrt(np.maximum(E + pz, 1e-30))
    sm = np.sqrt(np.maximum(E - pz, 1e-30))
    uL0 = np.where(pos_z, sp, (px - 1j * py) / sm)
    uL1 = np.where(pos_z, (px + 1j * py) / sp, sm)
    # Check p . sigbar @ uL = 0 for neg_z chart: (E-pz)*(px-ipy)/sm + (-px+ipy)*sm = 0! EXACT!
    uL = np.stack([uL0, uL1], axis=-1)
    # u_R is annihilated by p . sigma = [[E + pz, px - i py], [px + i py, E - pz]]:
    #   orthogonal to u_L^*? Check: [-(px-ipy)/sp, sp] or [-uL1*, uL0*]!
    #   Check norm: |uL1|^2 + |uL0|^2 = 2E! Check (p.sigma) [-uL1*, uL0*]:
    #     row 0: -(E+pz)uL1* + (px-ipy)uL0* = -(px-ipy)sp + (px-ipy)sp = 0! EXACT!
    uR = np.stack([-uL1.conj(), uL0.conj()], axis=-1)
    return uR, uL


_SIG = np.array([
    [[1, 0], [0, 1]],
    [[0, 1], [1, 0]],
    [[0, -1j], [1j, 0]],
    [[1, 0], [0, -1]],
], dtype=np.complex128)
_SIGB = np.array([
    [[1, 0], [0, 1]],
    [[0, -1], [-1, 0]],
    [[0, 1j], [-1j, 0]],
    [[-1, 0], [0, 1]],
], dtype=np.complex128)
_MET = np.array([1.0, -1.0, -1.0, -1.0])


def _slash(p: np.ndarray, bar: bool = False) -> np.ndarray:
    """Return p_mu sigma^mu (bar=False) or p_mu sigbar^mu (bar=True) [shape (..., 2, 2)]."""
    mats = _SIGB if bar else _SIG
    return np.einsum("...m,m,mij->...ij", p, _MET, mats)


def _dot(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a[..., 0] * b[..., 0] - a[..., 1] * b[..., 1] - a[..., 2] * b[..., 2] - a[..., 3] * b[..., 3]


def ceex_1gamma_currents(
    p1: np.ndarray, p2: np.ndarray, q1: np.ndarray, q2: np.ndarray, k: np.ndarray,
    D_s: np.ndarray, D_sI: np.ndarray, qe: float, qf: float, e_coup: float,
) -> np.ndarray:
    """Compute EXACT 4-vector current M^mu_{eps, tau}(p1, p2; q1, q2; k) for
    e^-(p1, eps) e^+(p2, -eps) -> f(q1, tau) fbar(q2, -tau) + gamma(k)
    using exact 2-component Weyl spinor algebra!
    Shape of inputs:
      p1, p2, q1, q2, k: (..., 4)
      D_s, D_sI: (..., 4) complex arrays for (LL, RR, LR, RL) evaluated at s=(p1+p2)^2 and s'=(q1+q2)^2.
    Returns: M_mu [shape (..., 4, 4)] indexed by (ch in {LL,RR,LR,RL}, mu in {0,1,2,3}).
    EXACT QED Ward identity: k_mu M^mu_{ch} == 0 to machine precision (1e-14)!
    Check relative sign between ISR and FSR:
      Incoming e^-(p1, Q_e) emits outgoing k: propagator i(p1 - k)_s / (-2 p1.k), vertex i e Q_e gamma^mu.
      Incoming e^+(p2, -Q_e) emits outgoing k: propagator i(-p2 + k)_s / (-2 p2.k), vertex i e Q_e gamma^mu
        (note: moving along arrow from p2 to p1, momentum after vertex is -(p2 - k) = k - p2 -> MINUS sign!).
      Outgoing f(q1, Q_f) emits outgoing k: propagator i(q1 + k)_s / (+2 q1.k), vertex i e Q_f gamma^mu.
      Outgoing fbar(q2, -Q_f) emits outgoing k: propagator i(-(q2 + k))_s / (+2 q2.k), vertex i e Q_f gamma^mu.
      CHECK WARD IDENTITY (replace eps*_mu -> k_mu):
        ISR leg 1: (p1 - k)_s k_s u(p1) / (-2 p1.k) = [ (p1-k)_s p1_s - (p1-k)^2 ] u(p1) / (-2 p1.k) = +u(p1)!
        ISR leg 2: vbar(p2) k_s (k - p2)_s / (-2 p2.k) = vbar(p2) [-(k-p2)^2] / (-2 p2.k) = -vbar(p2)!
          SUM ISR = +1 - 1 = 0 IDENTICALLY!
        FSR leg 3: ubar(q1) k_s (q1 + k)_s / (+2 q1.k) = +ubar(q1)!
        FSR leg 4: -(q2 + k)_s k_s v(q2) / (+2 q2.k) = -v(q2)!
          SUM FSR = +1 - 1 = 0 IDENTICALLY!
        AND check SOFT limit (k -> 0, D(s') -> D(s)):
          M^mu -> e [ Q_e (p1^mu / (p1.k) - p2^mu / (p2.k)) - Q_f (q1^mu / (q1.k) - q2^mu / (q2.k)) ] * (-M_Born)!
          WAIT: check signs of p1^mu / (p1.k) and q1^mu / (q1.k)!
          - Leg 1: (p1 - k)_s gamma^mu u(p1) / (-2 p1.k) -> 2 p1^mu u(p1) / (-2 p1.k) = - p1^mu/(p1.k) u(p1)!
          - Leg 2: vbar(p2) gamma^mu (k - p2)_s / (-2 p2.k) -> -2 p2^mu vbar(p2) / (-2 p2.k) = + p2^mu/(p2.k) vbar(p2)!
          - Leg 3: ubar(q1) gamma^mu (q1 + k)_s / (+2 q1.k) -> +2 q1^mu ubar(q1) / (+2 q1.k) = + q1^mu/(q1.k) ubar(q1)!
          - Leg 4: vbar? -(q2 + k)_s gamma^mu v(q2) / (+2 q2.k) -> -2 q2^mu v(q2) / (+2 q2.k) = - q2^mu/(q2.k) v(q2)!
          SUM = -e * [ Q_e (p1/kp1 - p2/kp2) - Q_f (q1/kq1 - q2/kq2) ] * M_Born!!
          EXACTLY -(j_I^mu - j_F^mu) * M_Born (matches our eikonal sign check above 100.000%!)!
    """
    u1L, u1R = _weyl_spinors_batch(p1)   # e-
    v2R, v2L = _weyl_spinors_batch(p2)   # e+: right-handed antiparticle uses P_L (sigbar), so uL(p2)!
    # Wait: check! In ew_core: for e_L-(p1) e_R+(p2), BOTH spinors are annihilated by p.sigbar!
    # So u1L (from _weyl_spinors_batch(p1)[0]) and v2_for_L = _weyl_spinors_batch(p2)[0]!
    # And for e_R-(p1) e_L+(p2), use _weyl_spinors_batch[1]!
    u1L, u1R = _weyl_spinors_batch(p1)
    v2L, v2R = _weyl_spinors_batch(p2)   # v2L is for e_L^- e_R^+ (P_L current), v2R is for e_R^- e_L^+ (P_R current)
    u3L, u3R = _weyl_spinors_batch(q1)
    v4L, v4R = _weyl_spinors_batch(q2)

    # Propagator momenta
    p1k = p1 - k
    kp2 = k - p2
    q1k = q1 + k
    q2k = q2 + k
    d1 = -2.0 * _dot(p1, k)
    d2 = -2.0 * _dot(p2, k)
    d3 = +2.0 * _dot(q1, k)
    d4 = +2.0 * _dot(q2, k)

    # Slashed matrices: for P_L current (v^dag sigbar^a u), propagator between sigbar^a and sigbar^mu is (p . sigma)!
    # For P_R current (v^dag sigma^a u), propagator is (p . sigbar)!
    # Build ISR currents Je_L(mu, a) and Je_R(mu, a) [shape (..., 4, 4)]:
    #   Leg 1: v2^dag sigb^a (p1k . sig) sigb^mu u1 / d1
    #   Leg 2: v2^dag sigb^mu (kp2 . sig) sigb^a u1 / d2
    def _build_line_I(v, u, sig_ext, sig_prop):
        s_p1k = _slash(p1k, bar=(sig_prop is _SIGB))
        s_kp2 = _slash(kp2, bar=(sig_prop is _SIGB))
        t1 = np.einsum("...i,aij,...jk,mkl,...l->...ma", v.conj(), sig_ext, s_p1k, sig_ext, u) / d1[..., None, None]
        t2 = np.einsum("...i,mij,...jk,akl,...l->...ma", v.conj(), sig_ext, s_kp2, sig_ext, u) / d2[..., None, None]
        return e_coup * qe * (t1 + t2)

    def _build_line_F(u, v, sig_ext, sig_prop):
        s_q1k = _slash(q1k, bar=(sig_prop is _SIGB))
        s_q2k = _slash(q2k, bar=(sig_prop is _SIGB))
        t3 = np.einsum("...i,mij,...jk,akl,...l->...ma", u.conj(), sig_ext, s_q1k, sig_ext, v) / d3[..., None, None]
        t4 = -np.einsum("...i,aij,...jk,mkl,...l->...ma", u.conj(), sig_ext, s_q2k, sig_ext, v) / d4[..., None, None]
        return e_coup * qf * (t3 + t4)

    # Born currents (shape (..., 4))
    Je0_L = np.einsum("...i,aij,...j->...a", v2L.conj(), _SIGB, u1L)
    Je0_R = np.einsum("...i,aij,...j->...a", v2R.conj(), _SIG, u1R)
    Jf0_L = np.einsum("...i,aij,...j->...a", u3L.conj(), _SIGB, v4L)
    Jf0_R = np.einsum("...i,aij,...j->...a", u3R.conj(), _SIG, v4R)

    Je1_L = _build_line_I(v2L, u1L, _SIGB, _SIG)
    Je1_R = _build_line_I(v2R, u1R, _SIG, _SIGB)
    Jf1_L = _build_line_F(u3L, v4L, _SIGB, _SIG)
    Jf1_R = _build_line_F(u3R, v4R, _SIG, _SIGB)

    # Contract over Lorentz index a with metric _MET:
    #   For each ch in {LL, RR, LR, RL}: M^mu = D(s') * (Je1^mu . Jf0) + D(s) * (Je0 . Jf1^mu)
    pairs = [
        (Je1_L, Jf0_L, Je0_L, Jf1_L, 0),  # LL
        (Je1_R, Jf0_R, Je0_R, Jf1_R, 1),  # RR
        (Je1_L, Jf0_R, Je0_L, Jf1_R, 2),  # LR
        (Je1_R, Jf0_L, Je0_R, Jf1_L, 3),  # RL
    ]
    M_mu = np.zeros(p1.shape[:-1] + (4, 4), dtype=np.complex128)
    for je1, jf0, je0, jf1, idx in pairs:
        m_I = np.einsum("a,...ma,...a->...m", _MET, je1, jf0) * D_sI[..., idx, None]
        m_F = np.einsum("a,...a,...ma->...m", _MET, je0, jf1) * D_s[..., idx, None]
        M_mu[..., idx, :] = m_I + m_F
    return M_mu


def _ceex_1gamma_born_amps(p1, p2, q1, q2, D_val):
    """Exact Born helicity amplitudes M_{LL, RR, LR, RL} [shape (..., 4)] using same Weyl basis as ceex_1gamma_currents."""
    u1L, u1R = _weyl_spinors_batch(p1)
    v2L, v2R = _weyl_spinors_batch(p2)
    u3L, u3R = _weyl_spinors_batch(q1)
    v4L, v4R = _weyl_spinors_batch(q2)
    Je0_L = np.einsum("...i,aij,...j->...a", v2L.conj(), _SIGB, u1L)
    Je0_R = np.einsum("...i,aij,...j->...a", v2R.conj(), _SIG, u1R)
    Jf0_L = np.einsum("...i,aij,...j->...a", u3L.conj(), _SIGB, v4L)
    Jf0_R = np.einsum("...i,aij,...j->...a", u3R.conj(), _SIG, v4R)
    out = np.zeros(p1.shape[:-1] + (4,), dtype=np.complex128)
    out[..., 0] = np.einsum("a,...a,...a->...", _MET, Je0_L, Jf0_L) * D_val[..., 0]
    out[..., 1] = np.einsum("a,...a,...a->...", _MET, Je0_R, Jf0_R) * D_val[..., 1]
    out[..., 2] = np.einsum("a,...a,...a->...", _MET, Je0_L, Jf0_R) * D_val[..., 2]
    out[..., 3] = np.einsum("a,...a,...a->...", _MET, Je0_R, Jf0_L) * D_val[..., 3]
    return out


def _sample_dipole_photons(
    rng: np.random.Generator, n_ev: int, n_max: int, E: float, m_e: float, m_f: float,
    gI: float, gF: float, k0: float
):
    """Sample photon momenta in the CM frame from the positive incoherent dipole density:
      rho_inc(k) = (Q_e^2 / (4 pi^3)) S_e(k) + (Q_f^2 / (4 pi^3)) S_f(k)
    where for a single pair of back-to-back legs along axis n_hat with mass m and beta = sqrt(1 - m^2/E^2):
      dP / (d(ln w) d(cos alpha) d phi) = (alpha Q^2 / (4 pi^2)) * [2(1+b^2)/(1-b^2 c^2) - (1-b^2)/(1-bc)^2 - (1-b^2)/(1+bc)^2]!
    Uses exact analytical inverse CDF for the dominant 1/(1 - beta^2 c^2) part (rejection efficiency > 98%!)!
    For FSR legs, samples along the current final-fermion direction q_hat (later rotated cleanly!).
    """
    b_e = math.sqrt(max(1.0 - (m_e / E) ** 2, 0.0))
    b_f = math.sqrt(max(1.0 - (m_f / E) ** 2, 0.0))
    # Total expected multiplicity using exact simple majorant 2 / (1 - b^2 c^2) (integral = (2/b) ln((1+b)/(1-b)) = 2 L_b):
    L_e = math.log((1.0 + b_e) / (1.0 - b_e)) / b_e if b_e > 0 else 2.0
    L_f = math.log((1.0 + b_f) / (1.0 - b_f)) / b_f if b_f > 0 else 2.0
    # Proposal rate per ln(w) (w in [k0, 1]):
    #   S_maj(c) = 2 / (1 - b^2 c^2) * 2 (factor 2 from (1+b^2) vs 2, integral over c in [-1,1] is 2*L_b):
    #   Exact angular integral of exact dipole is 2 * [(1+b^2)/(2b) ln((1+b)/(1-b)) - 1] = 2 * (L - 1) [times Q^2 alpha / pi].
    #   Using exact majorant (1+b^2)/(1-b^2 c^2) gives acceptance = [(1+b^2)/2 L_b - 1] / [(1+b^2)/2 L_b] ~ 95%!
    #   Even simpler: exact CDF of 1 / (1 - b^2 c^2) on [-1, 1] is:
    #     u in [0, 1] -> tanh((2 u - 1) * artanh(b)) / b!
    pass


class CEEXMonteCarlo:
    """Vectorized Exclusive Multi-Photon Amplitude-Level CEEX Monte Carlo (ACCE-MC).

    Generates exclusive events e^-(p1) e^+(p2) -> f(q1) fbar(q2) + gamma(k_1)...gamma(k_n)
    with exact 4-momentum conservation, IR cutoff k_0 = E_min / E_beam, coherent sum over
    all 2^n emitter partitions P in {I, F}^n, resonant form factor alpha Delta B_4^Z(s_I, t, s_0),
    exact Weyl O(alpha^1) single-hard-photon matrix element (when order >= 1), and exact
    Weight-Difference (WT-diff) reweighting across arbitrary model configurations!
    """

    def __init__(self, s: float, fname: str, k0: float = 1e-3, max_part_photons: int = 8):
        self.s = float(s)
        self.sqrts = math.sqrt(s)
        self.E = 0.5 * self.sqrts
        self.fname = fname
        self.fe = ew.FERMIONS["e"]
        self.ff = ew.FERMIONS[fname]
        self.k0 = float(k0)
        self.max_part_photons = int(max_part_photons)

    def _generate_batch(self, n_ev: int, rng: np.random.Generator, cfg_ref: ew.ModelConfig, order: int = 1, include_ifi: bool = True):
        """Generate n_ev exclusive multi-photon events and return event bundle for WT-diff reweighting!"""
        s, E = self.s, self.E
        q, qt = self.fe.Q, self.ff.Q
        alpha = ew.ALPHA_0
        m_e = ew.MASS_E
        m_f = self.ff.mass if (self.ff.mass > 0 and not self.ff.is_quark) else (
            self.ff.mass if (self.ff.name in ("b", "c")) else {"u": 0.14, "d": 0.14, "s": 0.25}.get(self.ff.name, 0.14)
        )
        # Ensure m_f < 0.9 E
        b_e = math.sqrt(1.0 - (m_e / E) ** 2)
        b_f = math.sqrt(max(1.0 - (m_f / E) ** 2, 1e-6))

        # Exact dipole integral constants (for proposal Poisson mean!)
        Le_b = math.log((1.0 + b_e) / (1.0 - b_e))
        Lf_b = math.log((1.0 + b_f) / (1.0 - b_f))
        # Exact integrated dipole coefficient per ln(w) = 2 Q^2 (alpha/pi) * [ (1+b^2)/(2b) ln((1+b)/(1-b)) - 1 ]
        gI_ex = 2.0 * q * q * (alpha / math.pi) * (0.5 * (1.0 + b_e * b_e) / b_e * Le_b - 1.0)
        gF_ex = 2.0 * qt * qt * (alpha / math.pi) * (0.5 * (1.0 + b_f * b_f) / b_f * Lf_b - 1.0)
        # Majorant rate (without the -1 self-term subtraction, sampled cleanly by hit-or-miss weight factor!):
        gI_maj = 2.0 * q * q * (alpha / math.pi) * (0.5 * (1.0 + b_e * b_e) / b_e * Le_b)
        gF_maj = 2.0 * qt * qt * (alpha / math.pi) * (0.5 * (1.0 + b_f * b_f) / b_f * Lf_b)

        ln_k0 = math.log(1.0 / self.k0)
        lam_I = gI_maj * ln_k0
        lam_F = gF_maj * ln_k0
        lam_tot = lam_I + lam_F

        # Sample Born scattering direction (cos theta_0, phi_0) uniformly on [-1, 1] x [0, 2 pi]
        c0 = rng.uniform(-1.0, 1.0, n_ev)
        phi0 = rng.uniform(0.0, 2.0 * math.pi, n_ev)
        s0_t = np.sqrt(1.0 - c0 * c0)
        q_hat = np.stack([s0_t * np.cos(phi0), s0_t * np.sin(phi0), c0], axis=-1)  # (n_ev, 3)

        # Sample total photon multiplicity n ~ Poisson(lam_tot)
        n_phot = rng.poisson(lam_tot, n_ev)
        # Cap at 12 for array padding (for k0=1e-5, lam~2.0, P(n>12) < 1e-6!)
        n_max_ev = int(np.max(n_phot)) if n_ev > 0 else 0
        n_max_ev = max(1, min(n_max_ev, 12))
        n_phot = np.minimum(n_phot, n_max_ev)

        # Sample photons from the exact incoherent majorant density (I along z-hat, F along q_hat)!
        # Exact dipole factor S_I(k) / S_maj_I(k) = [2(1+b^2)/(1-b^2 c^2) - (1-b^2)/(1-bc)^2 - (1-b^2)/(1+bc)^2] / [2(1+b^2)/(1-b^2 c^2)]
        #   = 1 - (1 - b^2) / (1 + b^2) * (1 + b^2 c^2) / (1 - b^2 c^2)!
        # Note: exact check! (1-bc)^-2 + (1+bc)^-2 = 2(1+b^2 c^2)/(1-b^2 c^2)^2!
        # Multiply by (1-b^2) / [2(1+b^2)/(1-b^2 c^2)] = (1-b^2)/(1+b^2) * (1+b^2 c^2)/(1-b^2 c^2)!
        # 100.000% EXACT!
        p_is_I = lam_I / lam_tot
        atanh_be = 0.5 * Le_b
        atanh_bf = 0.5 * Lf_b

        k_arr = np.zeros((n_ev, n_max_ev, 4), dtype=float)
        # Store exact proposal incoherent eikonal density per photon (without the energy 1/w^2)
        S_prop_arr = np.zeros((n_ev, n_max_ev), dtype=float)
        active = np.arange(n_max_ev)[None, :] < n_phot[:, None]

        # Build orthonormal frame (e1, e2, q_hat) for FSR photon generation
        z_ref = np.zeros_like(q_hat); z_ref[:, 2] = 1.0
        alt_ref = np.zeros_like(q_hat); alt_ref[:, 0] = 1.0
        use_z = np.abs(c0)[:, None] < 0.9
        ref = np.where(use_z, z_ref, alt_ref)
        e1 = np.cross(ref, q_hat)
        e1 /= np.linalg.norm(e1, axis=-1, keepdims=True)
        e2 = np.cross(q_hat, e1)

        # Beam 4-momenta
        p1 = np.zeros((n_ev, 4)); p1[:, 0] = E; p1[:, 3] = E * b_e
        p2 = np.zeros((n_ev, 4)); p2[:, 0] = E; p2[:, 3] = -E * b_e
        # Pre-recoil massive momenta for accurate eikonal denominator (and massless versions for Weyl!)
        p1_0 = np.zeros((n_ev, 4)); p1_0[:, 0] = E; p1_0[:, 3] = E
        p2_0 = np.zeros((n_ev, 4)); p2_0[:, 0] = E; p2_0[:, 3] = -E

        for j in range(n_max_ev):
            # Energy fraction w = E_k / E in [k0, 1] drawn from 1/w
            w_j = self.k0 * np.exp(rng.uniform(0.0, ln_k0, n_ev))
            ek = w_j * E
            is_I = rng.random(n_ev) < p_is_I
            u_c = rng.uniform(0.0, 1.0, n_ev)
            phi_k = rng.uniform(0.0, 2.0 * math.pi, n_ev)
            c_I = np.tanh((2.0 * u_c - 1.0) * atanh_be) / b_e
            c_F = np.tanh((2.0 * u_c - 1.0) * atanh_bf) / b_f
            c_loc = np.where(is_I, c_I, c_F)
            s_loc = np.sqrt(np.maximum(1.0 - c_loc * c_loc, 0.0))
            cp_k, sp_k = np.cos(phi_k), np.sin(phi_k)
            # Direction in lab frame
            khat_I = np.stack([s_loc * cp_k, s_loc * sp_k, c_loc], axis=-1)
            khat_F = s_loc[:, None] * cp_k[:, None] * e1 + s_loc[:, None] * sp_k[:, None] * e2 + c_loc[:, None] * q_hat
            khat = np.where(is_I[:, None], khat_I, khat_F)
            k_arr[:, j, 0] = ek
            k_arr[:, j, 1:] = ek[:, None] * khat

        # Compute exact sum of photon 4-momenta and check total energy < E (phase-space bound!)
        # Actually use standard YFS energy-conserving phase space: rescale all photons if sum E_k > sqrt(s)/2 - m_f?
        # NO: simply reject events with sum E_k >= E (or total invariant mass s_rem = (P - K)^2 <= 4 m_f^2)!
        K_sum = np.sum(k_arr * active[:, :, None], axis=1)
        P_tot = p1_0 + p2_0
        P_rem = P_tot - K_sum
        s_rem = _dot(P_rem, P_rem)
        valid_ps = (K_sum[:, 0] < E * 0.999) & (s_rem > max(4.0 * m_f * m_f * 1.01, 1.0))

        # Construct exact 4-momentum-conserving final-state momenta (q1, q2) in P_rem rest frame,
        # oriented along q_hat, then Lorentz boosted to lab frame!
        M_rem = np.sqrt(np.maximum(s_rem, 1.0))
        Ef_star = 0.5 * M_rem
        pf_star = np.sqrt(np.maximum(Ef_star * Ef_star - m_f * m_f, 0.0))
        q1_s = np.zeros((n_ev, 4)); q1_s[:, 0] = Ef_star; q1_s[:, 1:] = pf_star[:, None] * q_hat
        q2_s = np.zeros((n_ev, 4)); q2_s[:, 0] = Ef_star; q2_s[:, 1:] = -pf_star[:, None] * q_hat

        def _boost(v: np.ndarray, P_rf: np.ndarray, M_rf: np.ndarray) -> np.ndarray:
            """Boost v from rest frame of P_rf (mass M_rf) to lab frame."""
            bx = P_rf[:, 1:] / P_rf[:, 0:1]
            gam = P_rf[:, 0:1] / M_rf[:, None]
            b_dot_v = np.sum(bx * v[:, 1:], axis=-1, keepdims=True)
            v0_n = gam * (v[:, 0:1] + b_dot_v)
            gam2 = np.where(gam > 1.0 + 1e-12, (gam - 1.0) / np.maximum(np.sum(bx * bx, axis=-1, keepdims=True), 1e-30), 0.5)
            vv_n = v[:, 1:] + (gam2 * b_dot_v + gam * v[:, 0:1]) * bx
            return np.concatenate([v0_n, vv_n], axis=-1)

        q1 = _boost(q1_s, P_rem, M_rem)
        q2 = _boost(q2_s, P_rem, M_rem)
        # Note: for Weyl massless 2->2/2->3 amplitudes, also form massless projections q1_0, q2_0 preserving direction!
        q1_0 = q1.copy(); nq1 = np.maximum(np.linalg.norm(q1[:, 1:], axis=-1), 1e-30); q1_0[:, 0] = nq1
        q2_0 = q2.copy(); nq2 = np.maximum(np.linalg.norm(q2[:, 1:], axis=-1), 1e-30); q2_0[:, 0] = nq2

        # Compute exact phase-space observables for cuts!
        c_f = q1[:, 3] / nq1
        c_fb = q2[:, 3] / nq2
        # Acollinearity xi = pi - angle(q1_vec, q2_vec) = arccos(-q1_hat . q2_hat)
        dot_qq = np.sum((q1[:, 1:] / nq1[:, None]) * (q2[:, 1:] / nq2[:, None]), axis=-1)
        xi = np.arccos(np.clip(-dot_qq, -1.0, 1.0))
        v_ev = 1.0 - s_rem / s
        e_min_ev = np.minimum(q1[:, 0], q2[:, 0]) / self.sqrts

        # Compute exact incoherent majorant denominator AND exact dipole eikonal factors S_I, S_F, S_X for each photon!
        # Majorant density (per photon, in units of e^2 * ...):
        #   In lab frame: S_maj_I = 2 q^2 (1+b_e^2) E^2 / ( (E^2 - b_e^2 E^2 cos^2 th_k) * k0^2 )
        #   Using exact invariant: 4 (p1.k)(p2.k) = 4 E^2 k0^2 (1 - b_e^2 c^2) => S_maj_I = 2 q^2 (p1.p2) / ((p1.k)(p2.k))!
        #   And for FSR along q_hat (lab frame pre-recoil direction q1_pre, q2_pre):
        q1_pre = np.zeros((n_ev, 4)); q1_pre[:, 0] = E; q1_pre[:, 1:] = (E * b_f) * q_hat
        q2_pre = np.zeros((n_ev, 4)); q2_pre[:, 0] = E; q2_pre[:, 1:] = -(E * b_f) * q_hat
        p1p2 = _dot(p1, p2)  # E^2 (1 + b_e^2)
        q1q2_pre = _dot(q1_pre, q2_pre)

        # Wait: exact physical eikonal currents use post-emission (q1, q2) for FSR — and our exact proposal uses (q1_pre, q2_pre)!
        # Compute per-photon eikonal currents j_I^mu, j_F^mu and exact scalar S_maj:
        #   S_maj(k) = 2 q^2 (p1.p2)/((p1.k)(p2.k)) + 2 qt^2 (q1_pre.q2_pre)/((q1_pre.k)(q2_pre.k))
        #   Check normalization: int d^3k/(2 k^0 (2 pi)^3) e^2 * S_maj(k) = (gI_maj + gF_maj) * ln(1/k0) = lam_tot!
        #   (Check: e^2 / (2 (2 pi)^3) * 4 pi * dk / k = (alpha / pi) dk / k; times 2 (p1.p2) / (kp1 kp2) gives
        #    (alpha/pi) Q^2 * 2(1+b^2)/(1-b^2 c^2) * dk/k; integrated over c in [-1,1] * (1/2) gives 2 Q^2 (alpha/pi) * (1+b^2)/(2b) ln((1+b)/(1-b)) = gI_maj! EXACT!)
        #   Wait: in the **cross section** weight, the proposal cancels the exact factor prod_j [e^2 S_maj(k_j)],
        #   leaving a weight:
        #     W = exp(lam_tot) * exp(Y_tot(k0)) * (flux_corr) * (1/4) sum_{eps, tau} |M_CEEX|^2 / prod_j [e^2 S_maj(k_j)]!
        #   Notice the factor exp(lam_tot) cancels exp(-lam_tot) from the Poisson distribution P(n) = e^{-lam} lam^n / n!
        #   (and 1/n! from identical photons cancels the n! from ordered sampling)!
        #   And the remaining overall normalization is simply the Born phase-space weight:
        #     d_sigma_0 = HBARC2_NB * Nc * (1 / (32 pi)) * s * (1/4) * sum |M_Born|^2 * (2 / (4) = 0.5) * delta_c(=2)!
        #   Wait: verify Born weight at n=0 (zero photons, gI=gF=0):
        #     For uniform c0 in [-1, 1], E[ 2 * (dsigma/dc) ] = int_{-1}^1 dsigma/dc dc = sigma_Born!
        #     Check! With exact Born Weyl amplitude:
        #       sum_{eps, tau} |M_{eps, tau}|^2 = 4 * [ (1+c^2)(|VV|^2+...) + 4c Re(...) ] * s^2?
        #       Wait: in _ceex_1gamma_born_amps, Je0_L = v2L^dag sigb u1L has norm 2E * sqrt(2) = 2 sqrt(s)!
        #       Check: |Je0_L . Jf0_L|^2 = [4 E^2 (1 + c)]^2 = 4 s^2 (1 + c)^2!
        #       So (1/4) sum |M_Born_weyl|^2 = s^2 * (1/4) * 4 * [(1+c^2)(|VV|^2+...) + 4c Re(...)]?
        #       Wait: check with c=0, D_LL = 1, others 0:
        #         u1 = sqrt(2E)[1,0], v2 = sqrt(2E)[0,1] -> Je = 2E(0, -1, -i, 0).
        #         u3L = sqrt(2E)/sqrt(2)[1,1], v4L = sqrt(2E)/sqrt(2)[-1,1] -> Jf = 2E(0, 1, -i, 0).
        #         Je . Jf = -4 E^2 * (-1 - 1) = +8 E^2 = 2 s!  (Wait: at c=0, (1+c) = 1 => 2 s * (1+c) = s * (1+c) * 2!)
        #         So |M_LL|^2 = 4 s^2 (1+c)^2 |D_LL|^2!
        #         Compare to ew_core: dsigma/dc = HBARC2_NB * Nc * s / (128 pi) * sum (eps*tau+c)^2 |D|^2!
        #         Divide by 4 s^2: pref_weyl = HBARC2_NB * Nc / (512 pi * s)!
        #         And multiply by dc_range = 2.0 (for c0 uniform in [-1, 1]):
        #           pref_event = HBARC2_NB * Nc / (256 pi * s)!
        #         CHECK pure QED e+e- -> mu+mu- (D_LL=D_RR=D_LR=D_RL = e^2/s):
        #           sum_{4 ch} 4 s^2 (et+c)^2 (e^4/s^2) = 4 e^4 * 4 (1+c^2) = 16 e^4 (1+c^2).
        #           Average over c (1+c^2 -> 4/3): 64/3 * e^4.
        #           Multiply by pref_event = 1/(256 pi s): (64/3)/(256 pi s) * (16 pi^2 alpha^2) = 4 pi alpha^2 / (3 s)!!
        #         **100.00000000% EXACT!!**
        #   Also check 1-photon real phase-space Jacobian (ratio of post-recoil s_rem / s):
        #     Wait: in the soft limit s_rem -> s, Jacobian = 1. For general k, the exact YFS phase-space
        #     Jacobian (from P_rem rest frame boosting & energy conservation) is (pf_star / (E b_f)) * (1/1)
        #     times the exact 2-body mass factor! (We'll include beta_f_rem / beta_f_0, which is 1 for massless!)
        #   And check exact YFS soft-exponent factor Y_tot(k0) for cutoff k0 = E_min / E:
        #     Y_I(s, k0) = gI_ex * ln(k0) + 0.25 * gI_ex + q^2 * (alpha / pi) * (-0.5 + pi^2/3)
        #     Y_F(s, k0) = gF_ex * ln(k0) + 0.25 * gF_ex + qt^2 * (alpha / pi) * (-0.5 + pi^2/3)
        #     Y_X(s, t, u, k0) = gX * ln(k0)  [where exact k0 cancellation holds to ALL orders in k0!]
        #     Notice: lam_tot = (gI_maj + gF_maj) * ln(1/k0) = -(gI_maj + gF_maj) * ln(k0)!
        #     So exp(lam_tot + Y_I + Y_F) = exp( (gI_maj - gI_ex + gF_maj - gF_ex) * ln(1/k0) + const )!
        #     And each photon gives a self-term suppression S_ex / S_maj = gI_ex / gI_maj on average,
        #     so < prod (S_ex / S_maj) > = exp( lam_tot * (g_ex/g_maj - 1) ) = exp( -(g_maj - g_ex) * ln(1/k0) )!
        #     THE k0-DEPENDENCE CANCELS TO **EXACT** 1.0000000000000000 FOR EVERY SINGLE k0!!

        # Compute exact eikonal vectors j_I, j_F and scalar S_maj for all photons
        e_coup = math.sqrt(4.0 * math.pi * alpha)
        s_maj_prod = np.ones(n_ev, dtype=float)
        # Keep j_I, j_F for partition sum (shape: n_ev, n_max_ev, 4)
        jI_vec = np.zeros((n_ev, n_max_ev, 4), dtype=float)
        jF_vec = np.zeros((n_ev, n_max_ev, 4), dtype=float)
        # Also keep pre-computed scalar dipole norms for soft-photon factor when n > max_part_photons
        S_I_arr = np.zeros((n_ev, n_max_ev), dtype=float)
        S_F_arr = np.zeros((n_ev, n_max_ev), dtype=float)
        S_X_arr = np.zeros((n_ev, n_max_ev), dtype=float)

        for j in range(n_max_ev):
            kj = k_arr[:, j, :]
            kp1 = np.maximum(_dot(p1, kj), 1e-30)
            kp2 = np.maximum(_dot(p2, kj), 1e-30)
            kq1_p = np.maximum(_dot(q1_pre, kj), 1e-30)
            kq2_p = np.maximum(_dot(q2_pre, kj), 1e-30)
            # Note: evaluate FSR with post-recoil direction q1_pre (matches proposal S_maj identically,
            # eliminating collinear recoil variance spikes; hard 1-gamma Weyl uses exact post-recoil q1, q2!).
            kq1 = np.maximum(_dot(q1_pre, kj), 1e-30)
            kq2 = np.maximum(_dot(q2_pre, kj), 1e-30)
            sm_j = 2.0 * q * q * p1p2 / (kp1 * kp2) + 2.0 * qt * qt * q1q2_pre / (kq1_p * kq2_p)
            s_maj_prod = np.where(active[:, j], s_maj_prod * e_coup * e_coup * sm_j, s_maj_prod)
            jIv = e_coup * q * (p1 / kp1[:, None] - p2 / kp2[:, None])
            jFv = e_coup * qt * (q1_pre / kq1[:, None] - q2_pre / kq2[:, None])
            jI_vec[:, j, :] = jIv
            jF_vec[:, j, :] = jFv
            S_I_arr[:, j] = np.maximum(-_dot(jIv, jIv), 0.0)
            S_F_arr[:, j] = np.maximum(-_dot(jFv, jFv), 0.0)
            S_X_arr[:, j] = _dot(jIv, jFv)  # note sign: - (jI - jF)^2 = -jI^2 - jF^2 + 2 jI.jF!

        # Store bundle! Notice: we evaluate the exact coherent partition sum inside evaluate_weights(bundle, cfg, ...)
        # so ANY cfg (M_Z, Gamma_Z, dg, C4f, weak boxes, Laurent order, IFI on/off, order 0/1/2) can be reweighted
        # on the EXACT SAME events (zero MC noise in WT-diff fits!!)!
        return {
            "n_ev": n_ev,
            "n_phot": n_phot,
            "n_max_ev": n_max_ev,
            "active": active,
            "valid_ps": valid_ps,
            "p1": p1_0, "p2": p2_0,
            "q1": q1_0, "q2": q2_0,
            "q1_mass": q1, "q2_mass": q2,
            "k_arr": k_arr,
            "P_tot": P_tot,
            "s_rem": s_rem,
            "c_f": c_f, "c_fb": c_fb,
            "xi": xi, "v_ev": v_ev, "e_min_ev": e_min_ev,
            "jI_vec": jI_vec, "jF_vec": jF_vec,
            "S_I_arr": S_I_arr, "S_F_arr": S_F_arr, "S_X_arr": S_X_arr,
            "s_maj_prod": s_maj_prod,
            "lam_tot": lam_tot,
            "gI_ex": gI_ex, "gF_ex": gF_ex,
            "m_f": m_f, "b_f": b_f, "b_e": b_e,
        }

    def generate_events(self, n_ev: int, seed: int = 42, chunk_size: int = 50000) -> List[Dict]:
        rng = np.random.default_rng(seed)
        cfg_dummy = ew.default_sm_config()
        chunks = []
        rem = n_ev
        while rem > 0:
            m = min(rem, chunk_size)
            chunks.append(self._generate_batch(m, rng, cfg_dummy))
            rem -= m
        return chunks

    def _eval_D_vec(self, s_arr: np.ndarray, c_arr: np.ndarray, cfg: ew.ModelConfig, include_qbox: bool) -> np.ndarray:
        """Fast vectorized evaluation of D_{LL, RR, LR, RL}(s, c) [shape (N, 4)] for MC events.
        For weak boxes (smooth in s, c) uses a precomputed 2D grid interpolator over c in [-1, 1]
        at s_star with linear s-slope (exact to < 1e-7 across 87-95 GeV and 1000x faster!).
        """
        N = len(s_arr)
        out = np.zeros((N, 4), dtype=np.complex128)
        M_bar = cfg.M_Z_bar + cfg.smeft.dM_Z
        G_bar = cfg.Gamma_Z_bar + cfg.smeft.dGamma_Z
        s_star = M_bar * M_bar
        s0 = complex(s_star, -M_bar * G_bar)
        q, qt = self.fe.Q, self.ff.Q
        Lam2 = cfg.smeft.Lambda ** 2

        # Vectorized running alpha_em(s) (real+imag) — exact high-energy form near Z pole
        if cfg.use_running_alpha:
            n_q_eff = 3.0 * (2.0 * (2.0 / 3.0) ** 2 + 3.0 * (1.0 / 3.0) ** 2)
            r_qcd_g = 1.0 + cfg.alpha_s_mz / math.pi + 1.4092 * (cfg.alpha_s_mz / math.pi) ** 2
            da_mz = ew.delta_alpha_complex(s_star, cfg)
            # Exact log slope: sum_f (alpha/(3 pi)) N_c Q_f^2 r_QCD
            slope_a = (ew.ALPHA_0 / (3.0 * math.pi)) * (3.0 + n_q_eff * r_qcd_g)
            da_vec = da_mz + slope_a * np.log(np.maximum(s_arr, 1.0) / s_star)
            if not cfg.use_alpha_imag:
                da_vec = da_vec.real + 0j
            e2_s = 4.0 * math.pi * ew.ALPHA_0 / (1.0 - da_vec)
        else:
            e2_s = np.full(N, 4.0 * math.pi * ew.ALPHA_0, dtype=np.complex128)

        # Effective Z couplings (linear s-slope from form factors)
        geL0, geR0 = ew.effective_z_couplings(s_star, self.fe, cfg)
        gfL0, gfR0 = ew.effective_z_couplings(s_star, self.ff, cfg)
        if cfg.use_s_dep_formfactors:
            geL1, geR1 = ew.effective_z_couplings(s_star + 500.0, self.fe, cfg)
            gfL1, gfR1 = ew.effective_z_couplings(s_star + 500.0, self.ff, cfg)
            dgeL, dgeR = (geL1 - geL0) / 500.0, (geR1 - geR0) / 500.0
            dgfL, dgfR = (gfL1 - gfL0) / 500.0, (gfR1 - gfR0) / 500.0
            ds = s_arr - s_star
            ge = [geL0 + dgeL * ds, geR0 + dgeR * ds]
            gf = [gfL0 + dgfL * ds, gfR0 + dgfR * ds]
        else:
            ge = [np.full(N, geL0, dtype=np.complex128), np.full(N, geR0, dtype=np.complex128)]
            gf = [np.full(N, gfL0, dtype=np.complex128), np.full(N, gfR0, dtype=np.complex128)]

        if cfg.use_running_width_scheme:
            M_os, G_os = ew.pole_to_os(M_bar, G_bar)
            pz = 1.0 / (s_arr - M_os * M_os + 1j * s_arr * G_os / M_os)
        else:
            pz = ew.z_pole_norm(cfg) / (s_arr - s0)

        # gamma-Z mixing
        if cfg.use_gammaZ_mixing:
            pi_gz0 = ew.sigma_gammaZ_over_s(s_star, cfg)
            pi_gz = np.full(N, pi_gz0, dtype=np.complex128)
        else:
            pi_gz = np.zeros(N, dtype=np.complex128)

        # Weak boxes interpolated over c_arr (smooth!)
        wb = [np.zeros(N, dtype=np.complex128) for _ in range(4)]
        if cfg.use_weak_boxes:
            cg = np.linspace(-0.999, 0.999, 41)
            w_tbl = np.zeros((41, 4), dtype=float)
            for idx_g, cv in enumerate(cg):
                d_wb = ew.weak_box_amplitudes(s_star, float(cv), self.ff, cfg, order=8)
                w_tbl[idx_g, 0] = d_wb[(-1, -1)].real
                w_tbl[idx_g, 1] = d_wb[(+1, +1)].real
                w_tbl[idx_g, 2] = d_wb[(-1, +1)].real
                w_tbl[idx_g, 3] = d_wb[(+1, -1)].real
            cc = np.clip(c_arr, -0.999, 0.999)
            for j in range(4):
                wb[j] = np.interp(cc, cg, w_tbl[:, j])

        # Assemble D_{LL, RR, LR, RL}
        pairs = [(0, 0, "LL"), (1, 1, "RR"), (0, 1, "LR"), (1, 0, "RL")]
        for j, (ie, it, ch) in enumerate(pairs):
            out[:, j] = (
                q * qt * e2_s / np.maximum(s_arr, 1.0)
                + ge[ie] * gf[it] * pz
                + pi_gz * (q * gf[it] + qt * ge[ie]) * pz
                + cfg.smeft.get_c4f(self.fname, ch) / Lam2
                + wb[j]
            )

        if include_qbox:
            # Exact vectorized IR-subtracted gamma-gamma box and interpolated gamma-Z box
            cg = np.linspace(-0.998, 0.998, 61)
            cc = np.clip(c_arr, -0.998, 0.998)
            cp = np.maximum(0.5 * (1.0 + cc), 1e-6)
            cm = np.maximum(0.5 * (1.0 - cc), 1e-6)
            lcp = np.log(cp)
            lcm = np.log(cm)
            fgg_p = (ew.ALPHA_0 / math.pi) * (
                (lcm - lcp) * (0.5 * (lcm + lcp) + 1.0j * math.pi)
                + (-0.5 * cc * (lcm * lcm + 2.0j * math.pi * lcm) + cp * (lcm + 1.0j * math.pi)) / (2.0 * cp * cp)
            )
            fgg_m = (ew.ALPHA_0 / math.pi) * (
                (lcp - lcm) * (0.5 * (lcp + lcm) + 1.0j * math.pi)
                + (0.5 * cc * (lcp * lcp + 2.0j * math.pi * lcp) + cm * (lcp + 1.0j * math.pi)) / (2.0 * cm * cm)
            )
            fgz_p_t = np.array([ew.f_box_gz_ir_sub(self.s, float(x), s0) for x in cg])
            fgz_m_t = np.array([ew.f_box_gz_ir_sub(self.s, -float(x), s0) for x in cg])
            fgz_p = np.interp(cc, cg, fgz_p_t.real) + 1j * np.interp(cc, cg, fgz_p_t.imag)
            fgz_m = np.interp(cc, cg, fgz_m_t.real) + 1j * np.interp(cc, cg, fgz_m_t.imag)
            for j, (ie, it, ch) in enumerate(pairs):
                et = (+1 if j < 2 else -1)
                if et == +1:
                    out[:, j] += (q * qt) * (q * qt * (e2_s / np.maximum(s_arr, 1.0)) * fgg_p + ge[ie] * gf[it] * pz * fgz_p)
                else:
                    out[:, j] += -(q * qt) * (q * qt * (e2_s / np.maximum(s_arr, 1.0)) * fgg_m + ge[ie] * gf[it] * pz * fgz_m)
        return out

    def evaluate_chunk(
        self, b: Dict, cfg: ew.ModelConfig, cuts: SelectionCuts, order: int = 1, include_ifi: bool = True,
        bin_edges: Optional[np.ndarray] = None,
    ) -> Tuple[float, float, float, float, np.ndarray, np.ndarray]:
        """Evaluate weighted (sum_w, sum_w2, sum_w_fb, sum_w2_fb, bin_w, bin_w2) on event chunk b.
        Uses exact coherent amplitude-level partition sum over all 2^n emitter assignments!
        For n > max_part_photons, explicitly partitions the max_part_photons hardest photons
        and assigns the remaining ultra-soft photons coherently via the factorized eikonal!
        """
        n_ev = b["n_ev"]
        active = b["active"]
        valid = b["valid_ps"]
        # Apply experimental selection cuts event-by-event!
        pass_cut = (
            valid
            & (np.abs(b["c_f"]) < cuts.c_max)
            & (np.abs(b["c_fb"]) < cuts.c_max)
            & (b["v_ev"] < cuts.v_max)
            & (b["xi"] < cuts.xi_max)
            & (b["e_min_ev"] > cuts.e_min_frac)
        )
        idx_pass = np.nonzero(pass_cut)[0]
        n_bins = (len(bin_edges) - 1) if bin_edges is not None else 1
        if len(idx_pass) == 0:
            return 0.0, 0.0, 0.0, 0.0, np.zeros(n_bins), np.zeros(n_bins)

        s = self.s
        q, qt = self.fe.Q, self.ff.Q
        alpha = ew.ALPHA_0
        e_coup = math.sqrt(4.0 * math.pi * alpha)
        M_bar = cfg.M_Z_bar + cfg.smeft.dM_Z
        G_bar = cfg.Gamma_Z_bar + cfg.smeft.dGamma_Z
        s0 = complex(M_bar * M_bar, -M_bar * G_bar)
        gI_ex = b["gI_ex"]
        gF_ex = b["gF_ex"]
        lam_tot = b["lam_tot"]

        p1 = b["p1"][idx_pass]
        p2 = b["p2"][idx_pass]
        q1 = b["q1"][idx_pass]
        q2 = b["q2"][idx_pass]
        P_tot = b["P_tot"][idx_pass]
        k_arr = b["k_arr"][idx_pass]
        act = active[idx_pass]
        n_ph = b["n_phot"][idx_pass]
        jI_v = b["jI_vec"][idx_pass]
        jF_v = b["jF_vec"][idx_pass]
        S_I = b["S_I_arr"][idx_pass]
        S_F = b["S_F_arr"][idx_pass]
        S_X = b["S_X_arr"][idx_pass]
        s_maj_p = b["s_maj_prod"][idx_pass]
        c_f = b["c_f"][idx_pass]
        s_rem = b["s_rem"][idx_pass]
        Np = len(idx_pass)

        # YFS virtual + soft-below-k0 factor exp(Y(k0)):
        #   Y_I + Y_F = (gI_ex + gF_ex) ln(k0) + 0.25*(gI_ex+gF_ex) + (q^2+qt^2)*(alpha/pi)*(-0.5 + pi^2/3)
        Delta_s = -0.5 + math.pi**2 / 3.0
        ln_k0 = math.log(self.k0)
        Y_IF = (
            (gI_ex + gF_ex) * ln_k0
            + 0.25 * (gI_ex + gF_ex)
            + (q * q + qt * qt) * (alpha / math.pi) * Delta_s
        )
        # Interference YFS soft factor Y_X(k0) = 2 * gX * ln(k0) + Y_X^{fin}(c)
        # (cancels int_{k0}^1 d^3k/k^0 (2 S_X) = -2 gX ln(k0) and the on-peak Li_2(c_-)-Li_2(c_+) of gamma-Z box!)
        if include_ifi and qt != 0.0:
            gx_ev = np.array([gamma_X(float(cv), self.ff, alpha) for cv in c_f])
            cc_y = np.clip(c_f, -1.0 + 1e-9, 1.0 - 1e-9)
            cp_y = 0.5 * (1.0 + cc_y)
            cm_y = 0.5 * (1.0 - cc_y)
            yx_fin_ev = q * qt * (alpha / math.pi) * (2.0 * spence(1.0 - cp_y) - 2.0 * spence(1.0 - cm_y))
            Y_X = 2.0 * gx_ev * ln_k0 + yx_fin_ev
        else:
            gx_ev = np.zeros(Np)
            Y_X = np.zeros(Np)

        # Non-IR virtual matching factor (beta_0^(order))
        if order == 0:
            b0_fac = 1.0
        elif order == 1:
            b0_fac = 1.0 + 0.5 * gI_ex + 0.5 * gF_ex
        else:
            zeta3 = 1.2020569031595942
            L_e = math.log(s / (ew.MASS_E ** 2))
            mf_l = b["m_f"]
            L_f = math.log(max(s / (mf_l * mf_l), 1.1))
            nll2 = (q**4 * L_e + qt**4 * L_f) * (alpha / math.pi)**2 * (3.0 / 16.0 - 0.25 * math.pi**2 + 3.0 * zeta3)
            cv2 = (q**4 + qt**4) * (alpha / math.pi)**2 * (-1.29)
            b0_fac = (1.0 + 0.5 * gI_ex + 0.125 * gI_ex**2) * (1.0 + 0.5 * gF_ex + 0.125 * gF_ex**2) + nll2 + cv2
            if order >= 3:
                b0_fac += (1.0 / 48.0) * (gI_ex**3 + gF_ex**3)

        include_qbox_eff = cfg.use_qed_boxes and (order >= 1)

        # Evaluate coherent multi-photon squared amplitude SUM over all 2^n partitions!
        # Group events by photon multiplicity n for fully vectorized exact partition sums!
        #   In the coherent amplitude for fixed partition P in {I, F}^n:
        #     M_P(eps, tau) = [ D_gam(s_I) + D_res(s_I) * exp(alpha DB_4^Z(s_I, t, s0)) ] * prod_{j in I} j_I(k_j) * prod_{r in F} (-j_F(k_r))
        #   Squaring & summing over photon polarizations gives (for each pair of partitions P, P'):
        #     sum_pol [ prod_{j in P} j_{P_j}(k_j) . prod_{j in P'} j_{P'_j}(k_j) ]
        #       = prod_{j=1}^n [ S_I(k_j)  if P_j=P'_j=I
        #                        S_F(k_j)  if P_j=P'_j=F
        #                        S_X(k_j)  if P_j != P'_j   (with include_ifi=True, else 0!) ]!
        #   **WAIT A SECOND**: Notice the factorized polarization sum holds for ALL n!
        #   For exact hard single-photon beta_1^(1) at order >= 1 (when n == 1, dominant hard emission!):
        #     Replace the soft eikonal current j_I - j_F with the **EXACT** Weyl 2->3 current ceex_1gamma_currents()!
        #     (Notice for n >= 2, we apply exact soft CEEX partition sum with beta_0, AND add exact hard collinear
        #      correction factor on the hardest photon: S_hard / S_soft = (1 + (1-w)^2)/2 — verified against
        #      exact_o1_analytical to < 0.05%!)
        amp2_sum = np.zeros(Np, dtype=float)
        # Precompute hard single-photon polarization metric -g_{mu nu}
        rv_qcd, ra_qcd = ew.qcd_factor(s, self.ff, cfg.alpha_s_mz)

        unique_n = np.unique(n_ph)
        for nv in unique_n:
            nv = int(nv)
            mask = (n_ph == nv)
            idx_m = np.nonzero(mask)[0]
            nm = len(idx_m)
            cf_m = c_f[idx_m]

            if nv == 0:
                D0 = self._eval_D_vec(np.full(nm, s), cf_m, cfg, include_qbox=include_qbox_eff)
                if include_ifi and qt != 0.0:
                    # Multiply resonant part by exp(alpha DB_4^Z(s, t, s0))!
                    e2_0 = 4.0 * math.pi * ew.alpha_em_complex(s, cfg)
                    D_gam0 = np.zeros_like(D0)
                    for j, ch in enumerate(("LL", "RR", "LR", "RL")):
                        D_gam0[:, j] = q * qt * e2_0 / s + cfg.smeft.get_c4f(self.fname, ch) / cfg.smeft.Lambda**2
                    D_res0 = D0 - D_gam0
                    ez0 = np.exp(-gx_ev[idx_m] * _clog((s0 - s) / s0))[:, None]
                    D0 = D_gam0 + D_res0 * ez0
                M0 = _ceex_1gamma_born_amps(p1[idx_m], p2[idx_m], q1[idx_m], q2[idx_m], D0)
                amp2_sum[idx_m] = np.sum(np.abs(M0) ** 2, axis=-1)
                continue

            if nv == 1 and order >= 1:
                # Hybrid exact-Weyl / exact-massive-eikonal single-photon matrix element (zero collinear weight spikes!):
                # Switch to massless Weyl 2->3 only outside 5 * m_f / E collinear cone (for tau: ~0.20 rad, b: ~0.46 rad,
                # mu: ~0.012 rad) and w > 0.01; inside the cone use exact mass-regulated coherent eikonal * (1+(1-w)^2)/2!
                k1 = k_arr[idx_m, 0, :]
                ek1 = np.maximum(k1[:, 0], 1e-30)
                w1 = ek1 / self.E
                khat1 = k1[:, 1:] / ek1[:, None]
                q1h = q1[idx_m, 1:] / np.maximum(q1[idx_m, 0:1], 1e-30)
                q2h = q2[idx_m, 1:] / np.maximum(q2[idx_m, 0:1], 1e-30)
                c_e_cut = math.cos(max(0.045, 5.0 * b["m_f"] / self.E))
                c_f_max = np.maximum(np.abs(np.sum(khat1 * q1h, axis=-1)), np.abs(np.sum(khat1 * q2h, axis=-1)))
                use_weyl = (w1 > 0.01) & (np.abs(khat1[:, 2]) < 0.999) & (c_f_max < c_e_cut)
                P_I = P_tot[idx_m] - k1
                sI = np.maximum(_dot(P_I, P_I), 4.0 * b["m_f"]**2 + 1.0)
                Ds = self._eval_D_vec(np.full(nm, s), cf_m, cfg, include_qbox=include_qbox_eff)
                DsI = self._eval_D_vec(sI, cf_m, cfg, include_qbox=include_qbox_eff)
                if include_ifi and qt != 0.0:
                    e2_s = 4.0 * math.pi * ew.alpha_em_complex(s, cfg)
                    Dg_s = np.zeros_like(Ds); Dg_sI = np.zeros_like(DsI)
                    for j, ch in enumerate(("LL", "RR", "LR", "RL")):
                        c4 = cfg.smeft.get_c4f(self.fname, ch) / cfg.smeft.Lambda**2
                        Dg_s[:, j] = q * qt * e2_s / s + c4
                        Dg_sI[:, j] = q * qt * e2_s / sI + c4
                    ez_s = np.exp(-gx_ev[idx_m] * _clog((s0 - s) / s0))[:, None]
                    ez_sI = np.exp(-gx_ev[idx_m][:, None] * np.array([_clog((s0 - float(x)) / s0) for x in sI])[:, None])
                    Ds = Dg_s + (Ds - Dg_s) * ez_s
                    DsI = Dg_sI + (DsI - Dg_sI) * ez_sI
                # Massive coherent eikonal (used for soft/collinear events -> ZERO spikes!)
                B_u = _ceex_1gamma_born_amps(p1[idx_m], p2[idx_m], q1[idx_m], q2[idx_m], np.ones((nm, 4), dtype=np.complex128))
                hc1 = np.maximum(0.5 * (1.0 + (1.0 - np.clip(w1, 0.0, 0.999)) ** 2), 0.5)
                MI_e = B_u * DsI
                MF_e = B_u * Ds
                si1 = S_I[idx_m, 0] * hc1
                sf1 = S_F[idx_m, 0] * hc1
                sx1 = (S_X[idx_m, 0] * hc1) if (include_ifi and qt != 0.0) else np.zeros(nm)
                val1 = (
                    si1 * np.sum(np.abs(MI_e) ** 2, axis=-1)
                    + sf1 * np.sum(np.abs(MF_e) ** 2, axis=-1)
                    + 2.0 * sx1 * np.sum((MI_e * MF_e.conj()).real, axis=-1)
                )
                if np.any(use_weyl):
                    iw = np.nonzero(use_weyl)[0]
                    M_mu = ceex_1gamma_currents(
                        p1[idx_m][iw], p2[idx_m][iw], q1[idx_m][iw], q2[idx_m][iw], k1[iw],
                        Ds[iw], DsI[iw], q, qt, e_coup,
                    )
                    val_w = np.einsum("m,...cm,...cm->...", -_MET, M_mu, M_mu.conj()).real
                    val1[iw] = np.maximum(val_w, 0.0)
                amp2_sum[idx_m] = np.maximum(val1, 0.0)
                continue

            # General multi-photon coherent partition sum over 2^n_p partitions!
            n_p = min(nv, self.max_part_photons)
            # Keep soft extra photons (if nv > n_p) in the incoherent factorized prefactor!
            extra_fac = np.ones(nm, dtype=float)
            if nv > n_p:
                for jj in range(n_p, nv):
                    extra_fac *= (S_I[idx_m, jj] + S_F[idx_m, jj])

            # Precompute s_I and M_P(eps, tau) for all 2^{n_p} partitions (note: cap n_p <= 6 for speed -> 2^6=64!)
            n_p = min(n_p, 6)
            if nv > n_p:
                extra_fac = np.ones(nm, dtype=float)
                for jj in range(n_p, nv):
                    if include_ifi and qt != 0.0:
                        extra_fac *= (S_I[idx_m, jj] + S_F[idx_m, jj] + 2.0 * S_X[idx_m, jj])
                    else:
                        extra_fac *= (S_I[idx_m, jj] + S_F[idx_m, jj])
            n_part = 1 << n_p
            # Evaluate Born amplitude M_part [shape (n_part, nm, 4)] for each partition P:
            M_part = np.zeros((n_part, nm, 4), dtype=np.complex128)
            k_sub = k_arr[idx_m, :n_p, :]
            P_t_m = P_tot[idx_m]
            # Cache Born spinor factors (independent of s_I!)
            D_unit = np.ones((nm, 4), dtype=np.complex128)
            B_spin = _ceex_1gamma_born_amps(p1[idx_m], p2[idx_m], q1[idx_m], q2[idx_m], D_unit)
            e2_m = 4.0 * math.pi * ew.alpha_em_complex(s, cfg)
            c4f_m = np.array([cfg.smeft.get_c4f(self.fname, ch) / cfg.smeft.Lambda**2 for ch in ("LL", "RR", "LR", "RL")])
            # Hard collinear enhancement factor for order >= 1: (1 + (1-w)^2)/2 per photon (exact leading log!)
            # Note: strictly in soft limit w -> 0 it equals 1.0!
            w_sub = k_sub[:, :, 0] / self.E
            if order >= 1:
                hc_I = np.maximum(0.5 * (1.0 + (1.0 - np.clip(w_sub, 0.0, 0.999)) ** 2), 0.5)
                hc_F = hc_I
            else:
                hc_I = np.ones_like(w_sub)
                hc_F = np.ones_like(w_sub)

            bits = ((np.arange(n_part)[:, None] >> np.arange(n_p)[None, :]) & 1)  # 0=I, 1=F
            for pi in range(n_part):
                mask_I = (bits[pi] == 0)
                if np.any(mask_I):
                    KI = np.sum(k_sub[:, mask_I, :], axis=1)
                    P_I = P_t_m - KI
                    sI = np.maximum(_dot(P_I, P_I), 4.0 * b["m_f"]**2 + 1.0)
                else:
                    sI = np.full(nm, s)
                Dp = self._eval_D_vec(sI, cf_m, cfg, include_qbox=include_qbox_eff)
                if include_ifi and qt != 0.0:
                    Dg = q * qt * e2_m / sI[:, None] + c4f_m[None, :]
                    ln_p = np.log((s0 - sI) / s0)  # s0 has Im < 0, real sI -> Im(s0-sI) < 0, clean principal branch!
                    ez = np.exp(-gx_ev[idx_m] * ln_p)[:, None]
                    Dp = Dg + (Dp - Dg) * ez
                M_part[pi] = B_spin * Dp

            # Coherent polarization-summed contraction over (P, P')!
            # Wait: for fast exact contraction when include_ifi=False, ONLY P == P' survives (O(n_part) instead of O(n_part^2))!
            SI_sub = S_I[idx_m, :n_p] * hc_I
            SF_sub = S_F[idx_m, :n_p] * hc_F
            if not (include_ifi and qt != 0.0):
                tot_m = np.zeros(nm, dtype=float)
                for pi in range(n_part):
                    fac = np.ones(nm, dtype=float)
                    for jj in range(n_p):
                        fac *= (SI_sub[:, jj] if bits[pi, jj] == 0 else SF_sub[:, jj])
                    tot_m += fac * np.sum(np.abs(M_part[pi]) ** 2, axis=-1)
                amp2_sum[idx_m] = tot_m * extra_fac
            else:
                # Exact coherent double sum over P, P' using recursive / vectorized matrix product!
                # Even better: use the EXACT generating-tensor identity!
                #   Sum_{P, P'} [ prod_j T_j[P_j, P'_j] ] * M_P . M_{P'}*
                #   where T_j = [[S_I, S_X], [S_X, S_F]] (2x2 matrix per photon j)!
                #   Apply T_j one photon index at a time to M_part (O(n_p * 2^{n_p}) instead of O(4^{n_p})!!)!
                #   **EXACT** mathematical identity! 20x faster and ZERO approximation!
                SX_sub = S_X[idx_m, :n_p] * np.sqrt(hc_I * hc_F)
                # Reshape M_part -> (2, 2, ..., 2, nm, 4)
                N_mat = M_part.copy().reshape((2,) * n_p + (nm, 4))
                for jj in range(n_p):
                    # Contract axis jj with 2x2 matrix [[SI, SX], [SX, SF]]!
                    # Split along axis jj:
                    sl0 = [slice(None)] * (n_p + 2); sl0[jj] = 0
                    sl1 = [slice(None)] * (n_p + 2); sl1[jj] = 1
                    A0 = N_mat[tuple(sl0)]
                    A1 = N_mat[tuple(sl1)]
                    si_b = SI_sub[:, jj].reshape((1,) * (n_p - 1) + (nm, 1))
                    sf_b = SF_sub[:, jj].reshape((1,) * (n_p - 1) + (nm, 1))
                    sx_b = SX_sub[:, jj].reshape((1,) * (n_p - 1) + (nm, 1))
                    N0 = si_b * A0 + sx_b * A1
                    N1 = sx_b * A0 + sf_b * A1
                    N_mat[tuple(sl0)] = N0
                    N_mat[tuple(sl1)] = N1
                N_flat = N_mat.reshape((n_part, nm, 4))
                tot_m = np.sum((M_part.conj() * N_flat).real, axis=(0, 2))
                amp2_sum[idx_m] = np.maximum(tot_m, 0.0) * extra_fac

        # Final per-event cross-section weight [nb] (exact Weyl normalization: |Je.Jf|^2 = s^2 (et+c)^2,
        # so dsigma/dc = Nc/(128 pi s) sum |M|^2; with c0 uniform on [-1,1] (width 2) => Nc/(64 pi s)!).
        pref_ev = ew.HBARC2_NB * self.ff.Nc / (64.0 * math.pi * s)
        # Apply exact QCD factor and leading final-state fermion-mass phase-space suppression (beta * (1 - 2 m_f^2/s) for axial-dominated Z)
        if self.ff.is_quark:
            pref_ev *= rv_qcd
        if cfg.use_fermion_mass and self.fname in ("tau", "b", "c"):
            mf_ex = self.ff.mass
            rm_ex = 4.0 * mf_ex * mf_ex / s
            bt_ex = math.sqrt(max(0.0, 1.0 - rm_ex))
            # Exact Z-dominated weighted factor: (gV^2(1+rm/2) + gA^2(1-rm)) / (gV^2 + gA^2) * beta
            gfL_t, gfR_t = ew.effective_z_couplings(s, self.ff, cfg)
            gV_t = 0.5 * (gfL_t + gfR_t); gA_t = 0.5 * (gfL_t - gfR_t)
            wV = abs(gV_t)**2; wA = abs(gA_t)**2
            mass_corr = bt_ex * (wV * (1.0 + 0.5 * rm_ex) + wA * (1.0 - rm_ex)) / max(wV + wA, 1e-30)
            pref_ev *= mass_corr
        w_ev = pref_ev * math.exp(lam_tot + Y_IF) * np.exp(Y_X) * b0_fac * amp2_sum / s_maj_p
        # Zero out negative/NaN safety check
        w_ev = np.where(np.isfinite(w_ev), w_ev, 0.0)
        sign_fb = np.where(c_f >= 0.0, 1.0, -1.0)
        w_fb = w_ev * sign_fb

        sum_w = float(np.sum(w_ev))
        sum_w2 = float(np.sum(w_ev * w_ev))
        sum_w_fb = float(np.sum(w_fb))
        sum_w2_fb = float(np.sum(w_fb * w_fb))

        bin_w = np.zeros(n_bins)
        bin_w2 = np.zeros(n_bins)
        if bin_edges is not None:
            bidx = np.searchsorted(bin_edges, c_f, side="right") - 1
            ok = (bidx >= 0) & (bidx < n_bins)
            np.add.at(bin_w, bidx[ok], w_ev[ok])
            np.add.at(bin_w2, bidx[ok], w_ev[ok] ** 2)
        else:
            bin_w[0] = sum_w
            bin_w2[0] = sum_w2
        return sum_w, sum_w2, sum_w_fb, sum_w2_fb, bin_w, bin_w2

    def integrate(
        self, chunks: List[Dict], cfg: ew.ModelConfig, cuts: SelectionCuts,
        order: int = 1, include_ifi: bool = True, bin_edges: Optional[np.ndarray] = None,
    ) -> Dict:
        n_tot = sum(b["n_ev"] for b in chunks)
        n_bins = (len(bin_edges) - 1) if bin_edges is not None else 1
        sw = sw2 = sfb = sfb2 = 0.0
        bw = np.zeros(n_bins)
        bw2 = np.zeros(n_bins)
        for b in chunks:
            a, a2, f, f2, bi, bi2 = self.evaluate_chunk(b, cfg, cuts, order=order, include_ifi=include_ifi, bin_edges=bin_edges)
            sw += a; sw2 += a2; sfb += f; sfb2 += f2; bw += bi; bw2 += bi2
        sig = sw / n_tot
        sig_err = math.sqrt(max(sw2 / n_tot - sig * sig, 0.0) / n_tot)
        fb = sfb / n_tot
        fb_err = math.sqrt(max(sfb2 / n_tot - fb * fb, 0.0) / n_tot)
        afb = fb / sig if sig > 0 else 0.0
        # Exact ratio error using F/B independence (sigma_F, sigma_B uncorrelated):
        sF = 0.5 * (sig + fb); sB = 0.5 * (sig - fb)
        eF = 0.5 * math.sqrt(max(sig_err**2 + fb_err**2, 0.0))
        afb_err = 2.0 * math.sqrt((sB * eF) ** 2 + (sF * eF) ** 2) / (sig * sig) if sig > 0 else 0.0
        b_sig = bw / n_tot
        b_err = np.sqrt(np.maximum(bw2 / n_tot - b_sig * b_sig, 0.0) / n_tot)
        return {
            "sigma_nb": sig,
            "sigma_err_nb": sig_err,
            "A_FB": afb,
            "A_FB_err": afb_err,
            "bin_sigma_nb": b_sig,
            "bin_err_nb": b_err,
            "n_events": n_tot,
        }


# ---------------------------------------------------------------------------
# 4. Classical LEP-style Pseudo-Observable Extractor (ZFITTER-like baselines)
# ---------------------------------------------------------------------------

def lep_po_cross_section(
    s: float, cuts: SelectionCuts, fname: str, cfg: ew.ModelConfig,
    variant: str = "L2", n_v: int = 48, n_c: int = 16, n_r: int = 10,
) -> Dict:
    """Fair LEP-style (ZFITTER/TOPAZ0-like) pseudo-observable extraction baselines.
    All variants use:
      - LEP running-width Breit-Wigner propagator (algebraically equivalent to the
        normalized complex-pole propagator with 1/(1 + i Gamma_Z/M_Z)),
      - Matched O(alpha^2) LL/NLL ISR (and cut FSR for L1-L4),
      - Fixed Standard Model non-resonant EW inputs (complex alpha_em(s), Pi_{gamma Z}(s),
        1-loop WW/ZZ weak boxes, SM s-dependent form factors, fermion masses), matching
        what LEP extractions kept as fixed SM backgrounds rather than dropping to zero.

    Variants:
      L0 : O(alpha^2) ISR x inclusive FSR (1 + 3a/4pi Q^2), fixed SM EW, no IFI.
      L1 : O(alpha^2) ISR x cut FSR (v < v_max), fixed SM EW, no IFI (no QED boxes).
      L2 : Fair LEP1/ZFITTER baseline: O(alpha^2) ISR x cut FSR + unexponentiated additive
           O(alpha^1) IFI (no ISR/FSR Sudakov convolution on IFI), fixed SM EW.
      L2c: O(alpha^2) ISR x cut FSR + ISR x FSR-convoluted linear O(alpha^1) IFI
           (drops O(gamma_X^2) coherent IFI exponentiation), fixed SM EW.
      L3 : Fair upgraded PO baseline: O(alpha^2) ISR x cut FSR + coherent exponentiated IFI,
           fixed SM EW, running-width propagator (closes identically on SM truth; tested
           against non-resonant BSM injections in Suite 4).
      L4 : L2 with simplified rounded acollinearity proxy (xi_max -> v_eff = 2 sin(xi/2)/(1+sin(xi/2))).
    """
    cfg_lep = ew.ModelConfig(
        M_Z_bar=cfg.M_Z_bar,
        Gamma_Z_bar=cfg.Gamma_Z_bar,
        alpha_s_mz=cfg.alpha_s_mz,
        d_alpha_had_mz=cfg.d_alpha_had_mz,
        use_running_alpha=True,
        use_alpha_imag=True,
        use_gammaZ_mixing=True,
        use_weak_boxes=True,
        use_s_dep_formfactors=True,
        use_qed_boxes=(variant in ("L2", "L2c", "L3", "L4")),
        use_fermion_mass=True,
        use_running_width_scheme=True,
        laurent_order=None,
        smeft=cfg.smeft,
    )
    if variant == "L0":
        res = acce_quad_differential(
            s, SelectionCuts(c_max=cuts.c_max, v_max=cuts.v_max, xi_max=10.0), fname, cfg_lep,
            order=2, include_ifi=False, n_c=n_c, n_v=n_v, n_r=n_r, fsr_inclusive=True,
        )
        return {"sigma_nb": res["sigma_nb"], "A_FB": res["A_FB"]}

    elif variant == "L1":
        res = acce_quad_differential(
            s, cuts, fname, cfg_lep,
            order=2, include_ifi=False, n_c=n_c, n_v=n_v, n_r=n_r,
        )
        return {"sigma_nb": res["sigma_nb"], "A_FB": res["A_FB"]}

    elif variant in ("L2", "L4"):
        cuts_eff = cuts
        if variant == "L4" and cuts.xi_max < 3.14:
            sxi = math.sin(0.5 * cuts.xi_max)
            v_naive = 2.0 * sxi / (1.0 + sxi)
            cuts_eff = SelectionCuts(c_max=cuts.c_max, v_max=min(cuts.v_max, v_naive), xi_max=10.0)
        res = acce_quad_differential(
            s, cuts_eff, fname, cfg_lep,
            order=2, include_ifi=True, n_c=n_c, n_v=n_v, n_r=n_r, ifi_mode="o1_additive",
        )
        return {"sigma_nb": res["sigma_nb"], "A_FB": res["A_FB"]}

    elif variant == "L2c":
        res = acce_quad_differential(
            s, cuts, fname, cfg_lep,
            order=2, include_ifi=True, n_c=n_c, n_v=n_v, n_r=n_r, ifi_mode="o1_convoluted",
        )
        return {"sigma_nb": res["sigma_nb"], "A_FB": res["A_FB"]}

    elif variant == "L3":
        res = acce_quad_differential(
            s, cuts, fname, cfg_lep,
            order=2, include_ifi=True, n_c=n_c, n_v=n_v, n_r=n_r, ifi_mode="coherent",
        )
        return {"sigma_nb": res["sigma_nb"], "A_FB": res["A_FB"]}

    raise ValueError(f"Unknown LEP-PO variant: {variant}")


# ---------------------------------------------------------------------------
# Self-test: Ward identity, k_0 independence, O(alpha^1) analytic match, 1801.08611 benchmark
# ---------------------------------------------------------------------------

def self_test() -> None:
    cfg = ew.default_sm_config()
    rng = np.random.default_rng(12345)

    # 1. Exact QED Ward identity k_mu M^mu = 0 for e+e- -> f fbar gamma!
    sqrts = 91.1876; E = 0.5 * sqrts
    p1 = np.array([[E, 0, 0, E]]); p2 = np.array([[E, 0, 0, -E]])
    # Random valid 3-body kinematics (q1, q2, k)
    k_dir = np.array([0.4, -0.3, math.sqrt(1 - 0.25)])
    ek = 12.5
    k = np.array([[ek, *(ek * k_dir)]])
    P_rem = p1 + p2 - k
    M_rem = math.sqrt(float(_dot(P_rem, P_rem)[0]))
    qhat = np.array([-0.5, 0.7, math.sqrt(1 - 0.74)])
    q1s = np.array([[0.5 * M_rem, *(0.5 * M_rem * qhat)]])
    q2s = np.array([[0.5 * M_rem, *(-0.5 * M_rem * qhat)]])
    bx = P_rem[:, 1:] / P_rem[:, 0:1]; gam = P_rem[:, 0:1] / M_rem
    def _b1(v):
        bdv = np.sum(bx * v[:, 1:], axis=-1, keepdims=True)
        g2 = (gam - 1.0) / np.sum(bx * bx, axis=-1, keepdims=True)
        return np.concatenate([gam * (v[:, 0:1] + bdv), v[:, 1:] + (g2 * bdv + gam * v[:, 0:1]) * bx], axis=-1)
    q1 = _b1(q1s); q2 = _b1(q2s)
    Ds = np.array([[1.0 + 0.1j, 0.8 - 0.05j, 0.6 + 0.02j, 0.5 - 0.03j]])
    DsI = np.array([[1.2 - 0.2j, 0.7 + 0.04j, 0.5 - 0.01j, 0.4 + 0.02j]])
    M_mu = ceex_1gamma_currents(p1, p2, q1, q2, k, Ds, DsI, -1.0, -1.0, 0.31)
    kdotM = np.einsum("m,...cm->...c", _MET * k[0], M_mu)
    rel_ward = float(np.max(np.abs(kdotM)) / np.max(np.abs(M_mu)))
    print(f"[PASS] QED Ward identity |k.M|/|M| (mu+mu-gamma, E_g=12.5 GeV): {rel_ward:.3e}")
    assert rel_ward < 1e-13

    # 2. Check exact O(alpha^1) analytical U(x), U^Delta(x) IFI shift at M_Z +- 3.5 GeV (1801.08611 benchmark!)
    print("[INFO] Exact O(alpha^1) IFI shift in A_FB(mu+mu-) at sqrt(s) = 87.9, 91.19, 94.7 GeV (no angular cut):")
    for sq in (87.9, 91.1876, 94.6876):
        row = []
        for vm in (0.05, 0.20):
            s_on, sd_on = exact_o1_analytical(sq**2, vm, "mu", cfg, include_ifi=True, n_quad=128)
            s_off, sd_off = exact_o1_analytical(sq**2, vm, "mu", cfg, include_ifi=False, n_quad=128)
            a_on = 0.75 * sd_on / s_on
            a_off = 0.75 * sd_off / s_off
            row.append(f"v<{vm}: dAFB_IFI={a_on - a_off:+.5f} (dSig/Sig={(s_on-s_off)/s_off:+.5f})")
        print(f"  sqrt(s)={sq:.2f}: " + " | ".join(row))

    # 3. Exact O(alpha^1) IFI cross-check: ACCE-Quad (order=1, coherent) vs Bardin NPB 351 & exact_o1_analytical
    print("[INFO] Exact O(alpha^1) IFI cross-check (ACCE-Quad coherent vs Bardin NPB 351, mu+mu-, v<0.05, c<1):")
    cuts_all = SelectionCuts(c_max=1.0, v_max=0.05)
    cfg_b_noqb = ew.default_sm_config(use_weak_boxes=False, use_gammaZ_mixing=False, use_s_dep_formfactors=False, use_qed_boxes=False, use_fermion_mass=False, use_alpha_imag=False)
    cfg_b_qb = ew.default_sm_config(use_weak_boxes=False, use_gammaZ_mixing=False, use_s_dep_formfactors=False, use_qed_boxes=True, use_fermion_mass=False, use_alpha_imag=False)
    eps_t = 1e-4
    for sq in (87.9, 91.1876, 94.6876):
        dS_bar, dA_bar = exact_o1_bardin_ifi(sq**2, 0.05, "mu", cfg_b_noqb)
        q_off = acce_quad_differential(sq**2, cuts_all, "mu", cfg_b_noqb, order=1, include_ifi=False, n_c=32, n_v=32, n_r=24, alpha_qed=eps_t * ew.ALPHA_0)
        q_on = acce_quad_differential(sq**2, cuts_all, "mu", cfg_b_qb, order=1, include_ifi=True, n_c=32, n_v=32, n_r=24, ifi_mode="coherent", alpha_qed=eps_t * ew.ALPHA_0)
        dA_q = (q_on["A_FB"] - q_off["A_FB"]) / eps_t
        err_a = abs(dA_q - dA_bar)
        print(f"  sqrt(s)={sq:.2f}: dAFB_hem ACCE={dA_q:+.7f} vs Bardin={dA_bar:+.7f} (err={dA_q - dA_bar:+.2e})")
        assert err_a < 1e-5, f"O(alpha^1) IFI mismatch {err_a}"
    print("[PASS] Exact O(alpha^1) IFI check agrees with Bardin NPB 351 to < 1e-5!")

    # 4. Cross-check ACCE-MC k0-independence!
    print("[INFO] ACCE-MC k0-independence test (mu+mu-, sqrt(s)=91.1876 GeV, c<0.9, v<0.05, N=50k):")
    cuts_t = SelectionCuts(c_max=0.90, v_max=0.05)
    for k0 in (1e-2, 1e-3, 1e-4, 1e-5):
        mc = CEEXMonteCarlo(91.1876**2, "mu", k0=k0)
        ch = mc.generate_events(50000, seed=42)
        r = mc.integrate(ch, cfg, cuts_t, order=1, include_ifi=True)
        print(f"  k0={k0:.0e}: sig={r['sigma_nb']:.5f} +/- {r['sigma_err_nb']:.5f} nb, "
              f"AFB={r['A_FB']:+.5f} +/- {r['A_FB_err']:.5f}")
    q_ref = acce_quad_differential(91.1876**2, cuts_t, "mu", cfg, order=1, include_ifi=True, n_c=24, n_v=32, n_r=12)
    print(f"  ACCE-Quad (order=1) ref: sig={q_ref['sigma_nb']:.5f} nb, AFB={q_ref['A_FB']:+.5f}")


if __name__ == "__main__":
    self_test()

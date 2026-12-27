#!/usr/bin/env python3
"""
Exact numerical and asymptotic analysis of the Tye & Wohns (2009, arXiv:0910.1088;
2011, PRB 84, 184518, arXiv:1106.3075) double-thin-wall resonant tunneling construction
applied to superfluid 3He (A^i -> A^j -> B^k).

Checks:
1. Exact evaluation of U(lambda), m(lambda), turning points (0, lambda_A, lambda_Lambda, r1),
   barrier exponents ln(Theta/2), ln(Phi/2), well action W, and peak resonant probability
   P_res = 4 / (Theta/Phi + Phi/Theta)^2 over the entire allowed interval r2 in (r2_min, r2_max).
2. Verifies the typos in arXiv:1106.3075 Eq. (32) (dimensional inconsistency) and
   growth condition (r2 > 2 sigma1/eps1 vs true r2 > 2 sigma2/eps2 from arXiv:0910.1088).
3. Scans (sigma1/sigma2, eps1/eps2) over [1e-6, 1] x [1e-9, 1], focusing on the physical
   3He dipole/Zeeman/textural sub-phase hierarchy:
     sigma1/sigma2 ~ xi / xi_D ~ 10^-3 .. 10^-2,
     eps1/eps2     ~ (xi / xi_D)^2 ~ 10^-6 .. 10^-4,
   and compares the BEST-CASE resonant suppression -ln(P_max) against the TRUE single-barrier
   A->B Euclidean action S_E^{A->B} (not just S_E^{A->A'}!).
4. Maps the actual parameter domain of Tye & Wohns Fig. 6 (TunRate.pdf: fixed sigma1,
   eps1 with sigma2/sigma1 in [1, 5], eps2/eps1 in [1, 8]), locating the exact growing-B
   Theta = Phi matching wedge (including sigma1/sigma2 = eps1/eps2 = 0.3) and contrasting
   it with the out-of-range hybrid combination pairing Fig. 6's (sigma1, eps1) with
   Section 2's bulk 3He values (sigma2/sigma1 = 372, eps2/eps1 = 130).
5. Quantifies the exact violation of the classical/Euclidean field equations by the
   double-bubble MPEP ansatz phi_0(|x|, lambda) in Region III (lambda_A < lambda < lambda_Lambda).
"""

import json
import math
import os
import time
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


def solve_r1(r2, s1, s2, e1, e2):
    """
    Solve energy conservation E = U(r1) = 0 (Eq. 15 of arXiv:1106.3075):
      (s1 - e1 r1 / 3) r1^2 + (s2 - e2 r2 / 3) r2^2 = 0.
    For r2 < l2c = 3 s2 / e2, the second term is > 0, so r1 > l1c = 3 s1 / e1 uniquely!
    """
    l1c = 3.0 * s1 / e1
    term2 = (s2 - e2 * r2 / 3.0) * r2**2
    if term2 <= 0.0:
        return l1c
    def f(r1):
        # Write s1 - e1*r1/3 = -(e1/3)*(r1 - l1c) to eliminate catastrophic cancellation!
        return -(e1 / 3.0) * (r1 - l1c) * r1**2 + term2
    # Solve in offset delta = r1 - l1c >= 0:
    def f_d(delta):
        r1 = l1c + delta
        return -(e1 / 3.0) * delta * r1**2 + term2
    hi_d = max(1e-15, (3.0 * term2 / (e1 * l1c**2)), (3.0 * term2 / e1)**(1.0 / 3.0)) * 2.0
    while f_d(hi_d) > 0:
        hi_d *= 2.0
    return l1c + brentq(f_d, 0.0, hi_d, xtol=1e-15, rtol=1e-14)


def U_and_m(lam, r1, r2, s1, s2, e1, e2):
    """Exact U(lam) and m(lam) from Eqs. (13)-(14) of arXiv:1106.3075."""
    if lam <= 0.0:
        return 0.0, 0.0
    Lam2 = r1**2 - r2**2
    U1 = 2.0 * math.pi * s1 * (lam / r1 + r1 / lam) * lam**2 - (4.0 * math.pi / 3.0) * e1 * lam**3
    m1 = 4.0 * math.pi * (s1 / r1) * lam**3
    if lam**2 > Lam2:
        lp = math.sqrt(lam**2 - Lam2)
        U2 = 2.0 * math.pi * s2 * (lp / r2 + r2 / lp) * lp**2 - (4.0 * math.pi / 3.0) * e2 * lp**3
        m2 = 4.0 * math.pi * (s2 * lam**2 / r2) * lp
    else:
        U2 = 0.0
        m2 = 0.0
    return U1 + U2, m1 + m2


def analyze_r2(r2, s1, s2, e1, e2, vF=1.0, exact_quad=True):
    """
    Evaluate turning points and WKB integrals for a given r2 (setting vF=1 so actions
    are in units of S_E^{A->B} / [(27 pi^2/2) s2^4 / e2^3]).
    """
    l1c = 3.0 * s1 / e1
    l2c = 3.0 * s2 / e2
    if not (0.0 < r2 < l2c):
        return None
    r1 = solve_r1(r2, s1, s2, e1, e2)
    Lam2 = r1**2 - r2**2
    if Lam2 <= 0:
        return None
    Lam = math.sqrt(Lam2)
    # Turning point lambda_A of outer bubble alone (where U1(lam) = 0):
    # 2 pi s1 (lam/r1 + r1/lam) lam^2 = (4 pi / 3) e1 lam^3
    # => s1 (lam^2 + r1^2) / r1 = (2/3) e1 lam^2 => s1 r1^2 = (2 e1 / 3 - s1/r1) r1 lam^2
    # Wait: simplify! 3 s1 (lam^2 + r1^2) = 2 e1 r1 lam^2 => lam^2 (2 e1 r1 - 3 s1) = 3 s1 r1^2
    # Divide by e1: lam^2 (2 r1 - l1c) = l1c r1^2  (exact match to Eq. 17 of 1106.3075!)
    # Note: write 2*r1 - l1c = l1c + 2*(r1 - l1c) and U1 in terms of delta = r1 - l1c to prevent cancellation!
    delta_r1 = r1 - l1c
    lamA2 = l1c * r1**2 / (l1c + 2.0 * delta_r1)
    lamA = math.sqrt(lamA2)
    # Check Lam > lamA without catastrophic cancellation!
    # Lam^2 - lamA^2 = r1^2 - r2^2 - l1c*r1^2/(2*r1 - l1c) = 2*r1^2*delta_r1/(2*r1 - l1c) - r2^2
    diff_Lam2_lamA2 = (2.0 * r1**2 * delta_r1) / (l1c + 2.0 * delta_r1) - r2**2
    if diff_Lam2_lamA2 <= 0.0:
        return None  # no classically allowed region!
    # Condition for second barrier: dU/dlam|_{r1^-} < 0 <=> 2(s1+s2) < r1 e1 + r2 e2
    # Wait: verify dU/dlam|_{r1^-} directly!
    # dU1/dlam = 2 pi s1 (3 lam^2 / r1 + r1) - 4 pi e1 lam^2 -> at r1: 4 pi r1 (2 s1 - e1 r1)
    # dU2/dlam = dU2/dlp * (lam/lp) -> at lp = r2: 4 pi r1 (2 s2 - e2 r2)
    # Sum at r1^- = 4 pi r1 [2(s1+s2) - (e1 r1 + e2 r2)]! EXACT match to Eq. (17)!
    if 2.0 * (s1 + s2) >= r1 * e1 + r2 * e2:
        return None  # no second barrier!

    # Use smooth variable lp = sqrt(lam^2 - Lam^2) in [0, r2] on [Lam, r1]!
    # Since lam = sqrt(Lam^2 + lp^2), dlam = (lp / lam) dlp, which cancels the sqrt singularity
    # in dU/dlam and dm/dlam at lam = Lam!
    def U_of_lp(lp):
        # Compute U1(lam) cleanly relative to U1(r1) = -term2 = -(s2 - e2*r2/3)*r2^2!
        # U1(lam) = 2 pi s1 (lam^2 + r1^2) lam / r1 - (4 pi / 3) e1 lam^3
        # Using lp = sqrt(lam^2 - Lam^2), lam^2 = r1^2 - (r2^2 - lp^2).
        # Let d2 = r2^2 - lp^2 >= 0, so lam = sqrt(r1^2 - d2) and r1 - lam = d2 / (r1 + lam) (NO cancellation!)
        d2 = r2**2 - lp**2
        lam = math.hypot(Lam, lp)
        dl = d2 / (r1 + lam)  # r1 - lam >= 0 exactly!
        # U1(lam) = U1(r1) + [U1(lam) - U1(r1)]
        # U1(r1) = 4 pi (s1 - e1 r1 / 3) r1^2 = -(4 pi / 3) e1 delta_r1 r1^2 = -4 pi (s2 - e2 r2 / 3) r2^2
        # U1(lam) - U1(r1) = 2 pi s1 / r1 * [lam^3 - r1^3 + r1^2(lam - r1)] - (4 pi/3) e1 (lam^3 - r1^3)
        #                  = -dl * [ 2 pi s1 / r1 * (lam^2 + lam*r1 + 2*r1^2) - (4 pi/3) e1 (lam^2 + lam*r1 + r1^2) ]
        # Wait: simplify using e1*r1 = 3*s1 + e1*delta_r1!
        #   = -dl * [ 2 pi s1/r1 * (-lam^2 - lam*r1) ... check sign! ]
        # Let's check directly: lam = r1 - dl =>
        #   (lam^3 - r1^3) = -dl*(lam^2 + lam*r1 + r1^2)
        #   bracket = (2 pi s1 / r1)*(lam^2 + lam*r1 + 2*r1^2) - (4 pi / 3) e1 * (lam^2 + lam*r1 + r1^2)
        #   At lam = r1: (2 pi s1 / r1)*(4 r1^2) - (4 pi / 3) e1 (3 r1^2) = 4 pi r1 (2 s1 - e1 r1) = -4 pi r1 (s1 + e1 delta_r1)!
        #   Notice for lam < r1, U1(lam) > U1(r1) so U1(lam) - U1(r1) > 0!
        U1_r1 = -4.0 * math.pi * (s2 - e2 * r2 / 3.0) * r2**2
        diff_U1 = -dl * (
            (2.0 * math.pi * s1 / r1) * (lam**2 + lam * r1 + 2.0 * r1**2)
            - (4.0 * math.pi / 3.0) * e1 * (lam**2 + lam * r1 + r1**2)
        )
        U1 = U1_r1 + diff_U1
        if lp > 0.0:
            U2 = 2.0 * math.pi * s2 * (lp / r2 + r2 / lp) * lp**2 - (4.0 * math.pi / 3.0) * e2 * lp**3
        else:
            U2 = 0.0
        return U1 + U2

    def m_of_lp(lp):
        lam = math.hypot(Lam, lp)
        return 4.0 * math.pi * (s1 / r1) * lam**3 + 4.0 * math.pi * (s2 * lam**2 / r2) * lp

    # At lp = 0, U(Lam) = U1(Lam) < 0 (since lamA < Lam < r1).
    # At lp = r2, U(r1) = 0 and dU/dlp = (lp/lam) dU/dlam < 0, so U > 0 just below r2.
    # Find root lp_Lam in (0, r2) where U_of_lp changes sign from - to +!
    lp_grid = np.concatenate([np.geomspace(1e-12, 1.0 - 1e-12, 400) * r2])
    U_grid = np.array([U_of_lp(lp) for lp in lp_grid])
    idx_pos = np.where(U_grid > 0)[0]
    if len(idx_pos) == 0:
        return None
    i0 = int(idx_pos[0])
    lo_lp = 0.0 if i0 == 0 else float(lp_grid[i0 - 1])
    hi_lp = float(lp_grid[i0])
    if U_of_lp(lo_lp) >= 0.0:
        # Very close to lp = 0 (tiny negative well past Lam)
        lp_Lam = lo_lp
    else:
        lp_Lam = brentq(U_of_lp, lo_lp, hi_lp, xtol=1e-15, rtol=1e-14)
    lam_Lam = math.hypot(Lam, lp_Lam)

    # Analytic value for ln(Theta/2) = int_0^{lamA} sqrt(2 m1 U1) dlam = (pi^2/4) s1 lamA^3 / vF
    ln_Theta = (math.pi**2 / 4.0) * s1 * lamA**3 / vF

    if exact_quad:
        # Exact analytic W1 on [lamA, Lam] (same integral as TW Eq. (A1)!)
        # 2 m1 (-U1) = 16 pi^2 s1^2 lam^4 (lam^2 / lamA^2 - 1)
        def integrand_W1(lam):
            val = lam**2 / lamA2 - 1.0
            return 4.0 * math.pi * s1 * lam**2 * math.sqrt(val) if val > 0 else 0.0

        def integrand_W2_lp(lp):
            lam = math.hypot(Lam, lp)
            val = -2.0 * m_of_lp(lp) * U_of_lp(lp)
            return math.sqrt(val) * (lp / lam) if val > 0 else 0.0

        def integrand_Phi_lp(lp):
            lam = math.hypot(Lam, lp)
            val = 2.0 * m_of_lp(lp) * U_of_lp(lp)
            return math.sqrt(val) * (lp / lam) if val > 0 else 0.0

        # Use Gauss-Legendre in angle/smooth variable for ultra-high precision with zero warnings
        xs, ws = np.polynomial.legendre.leggauss(128)
        # W1 on [lamA, Lam]:
        a1, b1 = lamA, Lam
        t1 = 0.5 * (b1 - a1) * xs + 0.5 * (b1 + a1)
        W1 = 0.5 * (b1 - a1) * float(np.sum(ws * np.array([integrand_W1(float(t)) for t in t1])))
        # W2 on [0, lp_Lam] via lp = lp_Lam * sin^2(theta) or linear:
        if lp_Lam > 0:
            t2 = 0.5 * lp_Lam * (xs + 1.0)
            W2 = 0.5 * lp_Lam * float(np.sum(ws * np.array([integrand_W2_lp(float(t)) for t in t2])))
        else:
            W2 = 0.0
        W = (W1 + W2) / vF
        # ln_Phi on [lp_Lam, r2]:
        a3, b3 = lp_Lam, r2
        t3 = 0.5 * (b3 - a3) * xs + 0.5 * (b3 + a3)
        ln_Phi = 0.5 * (b3 - a3) * float(np.sum(ws * np.array([integrand_Phi_lp(float(t)) for t in t3]))) / vF
    else:
        W = 0.0
        ln_Phi = 0.0

    # Resonance best-case exponent: P_res = 4 / (Theta/Phi + Phi/Theta)^2 ~ exp(-2 |ln_Theta - ln_Phi|)
    # Note: SE_AB = (27 pi^2 / 2) * s2^4 / (e2^3 * vF), SE_AAp = (27 pi^2 / 2) * s1^4 / (e1^3 * vF)
    SE_AB = (27.0 * math.pi**2 / 2.0) * s2**4 / (e2**3 * vF)
    SE_AAp = (27.0 * math.pi**2 / 2.0) * s1**4 / (e1**3 * vF)
    S_res_best = 2.0 * abs(ln_Theta - ln_Phi)
    # Growth condition for inner B bubble (true condition from arXiv:0910.1088): r2 > 2 s2 / e2 = (2/3) l2c
    grows_B = (r2 > 2.0 * s2 / e2)
    return {
        "r1": r1, "r2": r2, "Lam": Lam, "lamA": lamA, "lam_Lam": lam_Lam,
        "ln_Theta": ln_Theta, "ln_Phi": ln_Phi, "W": W,
        "S_res_best": S_res_best, "SE_AB": SE_AB, "SE_AAp": SE_AAp,
        "ratio_to_SE_AB": S_res_best / SE_AB,
        "ratio_to_SE_AAp": S_res_best / SE_AAp,
        "grows_B": grows_B,
        "log_Theta_over_Phi": ln_Theta - ln_Phi,
    }


def scan_single_ratio(s_ratio, e_ratio, n_pts=80, resonant_only=True):
    """
    Fix s2 = 1, e2 = 1 (so SE_AB = 27 pi^2 / 2, l2c = 3), s1 = s_ratio, e1 = e_ratio.
    Find allowed interval [r2_min, r2_max] (and [2/3 l2c, r2_max] if resonant_only=True)
    and minimize S_res_best / SE_AB!
    Also check whether ln_Theta = ln_Phi is achievable (exact resonance P ~ 1)!
    """
    s1, e1, s2, e2 = s_ratio, e_ratio, 1.0, 1.0
    l2c = 3.0
    l1c = 3.0 * s1 / e1
    SE_AB = 27.0 * math.pi**2 / 2.0
    SE_AAp = SE_AB * (s1**4 / e1**3)

    # Check growth condition r2 in (2, 3) for resonant A->B, or (0, 3) including catalyzed A->A'
    r2_lo_bound = 2.0 if resonant_only else 1e-6
    r2_grid = np.linspace(r2_lo_bound, l2c * (1.0 - 1e-9), 2000)
    valid = []
    for r2 in r2_grid:
        r1 = solve_r1(r2, s1, s2, e1, e2)
        delta_r1 = r1 - l1c
        diff_Lam2_lamA2 = (2.0 * r1**2 * delta_r1) / (l1c + 2.0 * delta_r1) - r2**2
        if diff_Lam2_lamA2 > 0 and 2.0 * (s1 + s2) < r1 * e1 + r2 * e2:
            valid.append(r2)
    if not valid:
        return {
            "s1_s2": s_ratio, "e1_e2": e_ratio,
            "SE_AAp_over_SE_AB": float(SE_AAp / SE_AB),
            "l1c_over_l2c": float(l1c / l2c),
            "has_window": False,
            "matching_possible": False,
            "min_Sres_over_SE_AB": None,
            "min_Sres_over_SE_AAp": None,
        }

    r2_min, r2_max = valid[0], valid[-1]
    sample = np.linspace(r2_min, r2_max, n_pts)
    # Also add near-boundary points where ln_Phi is largest (near r2_max)
    sample = np.unique(np.concatenate([sample, r2_max - np.geomspace(1e-8, 1e-2, 10) * (r2_max - r2_min)]))
    sample = sample[(sample >= r2_min) & (sample <= r2_max)]

    evals = []
    for r2 in sample:
        res = analyze_r2(float(r2), s1, s2, e1, e2)
        if res is not None:
            evals.append(res)
    if not evals:
        return {
            "s1_s2": s_ratio, "e1_e2": e_ratio,
            "SE_AAp_over_SE_AB": float(SE_AAp / SE_AB),
            "l1c_over_l2c": float(l1c / l2c),
            "has_window": False,
            "matching_possible": False,
            "min_Sres_over_SE_AB": None,
            "min_Sres_over_SE_AAp": None,
        }

    diffs = np.array([e["log_Theta_over_Phi"] for e in evals])
    matching = bool(np.min(diffs) <= 0.0 <= np.max(diffs))
    best = min(evals, key=lambda d: d["S_res_best"])
    return {
        "s1_s2": s_ratio, "e1_e2": e_ratio,
        "SE_AAp_over_SE_AB": float(SE_AAp / SE_AB),
        "l1c_over_l2c": float(l1c / l2c),
        "has_window": True,
        "r2_min_over_l2c": float(r2_min / l2c),
        "r2_max_over_l2c": float(r2_max / l2c),
        "matching_possible": matching,
        "min_ln_Theta_over_SE_AB": float(min(e["ln_Theta"] for e in evals) / SE_AB),
        "max_ln_Phi_over_SE_AB": float(max(e["ln_Phi"] for e in evals) / SE_AB),
        "min_ln_Phi_over_SE_AB": float(min(e["ln_Phi"] for e in evals) / SE_AB),
        "min_diff_Theta_minus_Phi_over_SE_AB": float(np.min(diffs) / SE_AB),
        "max_diff_Theta_minus_Phi_over_SE_AB": float(np.max(diffs) / SE_AB),
        "min_Sres_over_SE_AB": 0.0 if matching else float(best["ratio_to_SE_AB"]),
        "min_Sres_over_SE_AAp": 0.0 if matching else float(best["ratio_to_SE_AAp"]),
        "W_range": [float(min(e["W"] for e in evals)), float(max(e["W"] for e in evals))],
    }


def _fast_r2_max_growing(sr, er):
    """
    Find upper endpoint r2_max in (2, 3) of the growing-B allowed window (s2=e2=1, l2c=3).
    Returns None if no growing-B window exists.
    """
    l1c = 3.0 * sr / er
    def hw(r2):
        r1 = solve_r1(r2, sr, 1.0, er, 1.0)
        d = r1 - l1c
        return (2.0 * r1**2 * d) / (l1c + 2.0 * d) - r2**2
    if hw(2.0 + 1e-7) <= 0.0:
        return None
    r2m = brentq(hw, 2.0 + 1e-7, 3.0 * (1.0 - 1e-12), xtol=1e-13)
    # Also verify second-barrier condition at r2_lo = 2 + 1e-7
    r1_lo = solve_r1(2.0 + 1e-7, sr, 1.0, er, 1.0)
    if 2.0 * (sr + 1.0) >= r1_lo * er + (2.0 + 1e-7):
        return None
    return r2m


def analyze_tye_wohns_fig6_domain():
    """
    Analyze the ACTUAL parameter range plotted in Tye & Wohns (2011) Fig. 6 (TunRate.pdf):
      fixed sigma1 = 2.5e-11 J/m^2, eps1 = 1.0e-4 J/m^3, vF = 55 m/s
      => S_E^{A->A'}/hbar = 8973.35 (~8e3 quoted in TW caption),
      plotted over sigma2/sigma1 in [1, 5] and eps2/eps1 in [1, 8]
      (corresponding to sigma2 in [2.5e-11, 1.25e-10] J/m^2 and
       eps2 in [1.0e-4, 8.0e-4] J/m^3).

    Computes:
    (a) Exact lower and upper eps2/eps1 boundaries of the growing-B (r2 > 2/3 l2c)
        exact-matching wedge (Theta = Phi) across sigma2/sigma1 in [2.3, 5.0].
    (b) Coarse 2D classification across [1.2, 5.0] x [1.0, 8.0] (20 x 15 = 300 points).
    (c) Detailed benchmark at sigma1/sigma2 = eps1/eps2 = 0.3 (sigma2/sigma1 = eps2/eps1 = 10/3),
        including exact r2*/l2c, discrete Bohr-Sommerfeld modes, and Lorentzian EOM check.
    """
    hbar = 1.054571817e-34
    s1_fig6, e1_fig6, vF = 2.5e-11, 1.0e-4, 55.0
    SE_AAp_fig6 = (27.0 * math.pi**2 / 2.0) * s1_fig6**4 / (e1_fig6**3 * vF * hbar)

    def diff_at_r2_lo(s21, e21):
        sr, er = 1.0 / s21, 1.0 / e21
        if _fast_r2_max_growing(sr, er) is None:
            return None
        res = analyze_r2(2.0 + 1e-7, sr, 1.0, er, 1.0)
        return res["log_Theta_over_Phi"] if res is not None else None

    def diff_at_r2_max(s21, e21):
        sr, er = 1.0 / s21, 1.0 / e21
        r2m = _fast_r2_max_growing(sr, er)
        if r2m is None:
            return None
        res = analyze_r2(r2m - 1e-7 * (r2m - 2.0), sr, 1.0, er, 1.0)
        return res["log_Theta_over_Phi"] if res is not None else None

    # (a) Exact growing-B matching wedge boundaries + closed-form window-edge onset tip
    # On the lower edge r2_max = (2/3) l2c = 2 (in units s2=e2=1), exact algebra gives
    #   e1/e2 = (1/2) * (1 + 1.5 s1/s2) * sqrt(1 - 1.5 s1/s2)   for s2/s1 > 3/2.
    def _e21_window_edge(s21):
        sr = 1.0 / s21
        return 2.0 / ((1.0 + 1.5 * sr) * math.sqrt(1.0 - 1.5 * sr))

    def _diff_on_edge(s21):
        e21 = _e21_window_edge(s21)
        sr = 1.0 / s21
        er = 1.0 / (e21 * (1.0 + 1e-6))
        r = analyze_r2(2.0 + 1e-7, sr, 1.0, er, 1.0)
        return r["log_Theta_over_Phi"]

    s21_tip = float(brentq(_diff_on_edge, 2.20, 2.35, xtol=1e-10))
    e21_tip = float(_e21_window_edge(s21_tip))
    wedge_onset_tip = {
        "sigma2_over_sigma1_min": s21_tip,
        "eps2_over_eps1_at_tip": e21_tip,
        "SE_AAp_over_SE_ApB_at_tip": float((e21_tip**3) / (s21_tip**4)),
    }

    C1_grow = (8.0 / math.pi) * quad(lambda x: x**1.5 * math.sqrt(1.0 + x**2 / 3.0), 0.0, 1.0)[0]
    C1_tight = (8.0 / math.pi) * quad(lambda x: x**1.5 * math.sqrt(1.0 - x**2 / 3.0), 0.0, 1.0)[0]
    wedge_slices = []
    for s21 in [2.25, 2.3, 2.4, 2.5, 3.0, 10.0 / 3.0, 3.5, 4.0, 4.5, 5.0]:
        e_edge = _e21_window_edge(s21)
        # Fine grid starting just above exact window edge e_edge so narrow intervals near tip are never missed
        e_grid = np.unique(np.concatenate([
            e_edge * (1.0 + np.geomspace(1e-5, 0.25, 60)),
            np.linspace(max(1.0, e_edge), 9.0, 161),
        ]))
        lo_vals = [(float(e), diff_at_r2_lo(s21, float(e))) for e in e_grid]
        hi_vals = [(float(e), diff_at_r2_max(s21, float(e))) for e in e_grid]
        e_lo = None
        for (e1g, v1), (e2g, v2) in zip(lo_vals[:-1], lo_vals[1:]):
            if v1 is not None and v2 is not None and v1 <= 0.0 <= v2:
                e_lo = float(brentq(lambda e: diff_at_r2_lo(s21, e), e1g, e2g, xtol=1e-8))
                break
        e_hi = None
        for (e1g, v1), (e2g, v2) in zip(hi_vals[:-1], hi_vals[1:]):
            if v1 is not None and v2 is not None and v1 <= 0.0 <= v2:
                e_hi = float(brentq(lambda e: diff_at_r2_max(s21, e), e1g, e2g, xtol=1e-8))
                break
        sr = 1.0 / s21
        e21_thm4_grow = float(((1.0 + 2.0 * C1_grow * math.sqrt(sr)) * s21**4) ** (1.0 / 3.0))
        e21_thm4_tight = float(((1.0 + 2.0 * C1_tight * math.sqrt(sr)) * s21**4) ** (1.0 / 3.0))
        has_match = (e_lo is not None and e_hi is not None and e_lo < e_hi)
        wedge_slices.append({
            "sigma2_over_sigma1": float(s21),
            "growing_B_matching_exists": has_match,
            "eps2_over_eps1_min": e_lo if has_match else None,
            "eps2_over_eps1_max": e_hi if has_match else None,
            "SE_AAp_over_SE_ApB_min": float((e_lo**3) / (s21**4)) if has_match else None,
            "SE_AAp_over_SE_ApB_max": float((e_hi**3) / (s21**4)) if has_match else None,
            "thm4_upper_bound_eps2_over_eps1_C1_1.108": e21_thm4_grow,
            "thm4_upper_bound_eps2_over_eps1_C1_0.918": e21_thm4_tight,
        })

    # (b) Fast 2D box census over [1.2, 5.0] x [1.0, 8.0]
    s21_vals = np.linspace(1.2, 5.0, 20)
    e21_vals = np.linspace(1.0, 8.0, 15)
    n_win, n_match, n_theta_gt_phi, n_theta_lt_phi = 0, 0, 0, 0
    for s21 in s21_vals:
        for e21 in e21_vals:
            sr, er = 1.0 / float(s21), 1.0 / float(e21)
            r2m = _fast_r2_max_growing(sr, er)
            if r2m is None:
                continue
            r_lo = analyze_r2(2.0 + 1e-6, sr, 1.0, er, 1.0)
            r_hi = analyze_r2(r2m - 1e-6 * (r2m - 2.0), sr, 1.0, er, 1.0)
            if r_lo is None or r_hi is None:
                continue
            n_win += 1
            d_lo = r_lo["log_Theta_over_Phi"]
            d_hi = r_hi["log_Theta_over_Phi"]
            if d_lo >= 0.0 >= d_hi or d_hi >= 0.0 >= d_lo:
                n_match += 1
            elif d_lo > 0.0 and d_hi > 0.0:
                n_theta_gt_phi += 1
            else:
                n_theta_lt_phi += 1

    # (c) Benchmark inside Fig. 6: s1/s2 = e1/e2 = 0.3 (s2/s1 = e2/e1 = 10/3)
    s1_b, e1_b, s2_b, e2_b = 0.3, 0.3, 1.0, 1.0
    l2c = 3.0
    r2_max_b = _fast_r2_max_growing(s1_b, e1_b)
    r2_star_b = float(brentq(lambda r2: analyze_r2(r2, s1_b, s2_b, e1_b, e2_b)["log_Theta_over_Phi"],
                             2.0 + 1e-6, r2_max_b - 1e-6, xtol=1e-13))
    res_star = analyze_r2(r2_star_b, s1_b, s2_b, e1_b, e2_b)
    scale = SE_AAp_fig6 / res_star["SE_AAp"]
    W_star_phys = float(res_star["W"] * scale)
    lnT_star_phys = float(res_star["ln_Theta"] * scale)
    SE_ApB_phys = float(res_star["SE_AB"] * scale)
    n_near = round(W_star_phys / math.pi - 0.5)
    discrete_modes = []
    for n in [n_near - 1, n_near, n_near + 1]:
        target_W = (n + 0.5) * math.pi / scale
        r2_n = float(brentq(lambda r2: analyze_r2(r2, s1_b, s2_b, e1_b, e2_b)["W"] - target_W,
                            2.0 + 1e-6, r2_max_b - 1e-6, xtol=1e-13))
        rn = analyze_r2(r2_n, s1_b, s2_b, e1_b, e2_b)
        diff_phys = abs(rn["log_Theta_over_Phi"]) * scale
        P_res = 4.0 / (math.exp(diff_phys) + math.exp(-diff_phys))**2
        neg_ln_P = -math.log(P_res)
        discrete_modes.append({
            "n": int(n),
            "r2_over_l2c": float(r2_n / l2c),
            "abs_ln_Theta_over_Phi": float(diff_phys),
            "neg_ln_P": float(neg_ln_P),
            "P_res": float(P_res),
            "TW_enhancement_SE_AAp_over_neg_ln_P": float(SE_AAp_fig6 / neg_ln_P),
        })
    lp_Lam_b = math.sqrt(res_star["lam_Lam"]**2 - res_star["Lam"]**2)
    a_out_b = e1_b / s1_b - 2.0 / res_star["lam_Lam"]
    a_in_b = e2_b / s2_b - 2.0 / lp_Lam_b

    # (d) Exact discrete Bohr-Sommerfeld black-dot peaks inside Fig. 6 (-SE_AAp/(hbar ln P) > 1000)
    def _W_star_at(s21, e21):
        sr_l, er_l = 1.0 / s21, 1.0 / e21
        r2m_l = _fast_r2_max_growing(sr_l, er_l)
        r2s_l = float(brentq(lambda r2: analyze_r2(r2, sr_l, 1.0, er_l, 1.0)["log_Theta_over_Phi"],
                             2.0 + 1e-6, r2m_l - 1e-6, xtol=1e-13))
        res_l = analyze_r2(r2s_l, sr_l, 1.0, er_l, 1.0)
        sc_l = SE_AAp_fig6 / res_l["SE_AAp"]
        return float(res_l["W"] * sc_l), float(r2s_l / 3.0)

    e21_exact_res = float(brentq(lambda e21: _W_star_at(10.0 / 3.0, e21)[0] - (n_near + 0.5) * math.pi,
                                 3.30, 3.38, xtol=1e-10))
    W_exact_res, r2_exact_res = _W_star_at(10.0 / 3.0, e21_exact_res)

    black_dot_samples = []
    for s21_g, e21_g in [(3.5, 3.5), (4.0, 4.5), (4.5, 5.5), (5.0, 6.0), (5.0, 6.5)]:
        sr_g, er_g = 1.0 / s21_g, 1.0 / e21_g
        r2m_g = _fast_r2_max_growing(sr_g, er_g)
        r2s_g = float(brentq(lambda r2: analyze_r2(r2, sr_g, 1.0, er_g, 1.0)["log_Theta_over_Phi"],
                             2.0 + 1e-6, r2m_g - 1e-6, xtol=1e-13))
        res_g = analyze_r2(r2s_g, sr_g, 1.0, er_g, 1.0)
        sc_g = SE_AAp_fig6 / res_g["SE_AAp"]
        Ws_g = float(res_g["W"] * sc_g)
        n0_g = round(Ws_g / math.pi - 0.5)
        best_mode = None
        for ng in [n0_g - 1, n0_g, n0_g + 1]:
            tW_g = (ng + 0.5) * math.pi / sc_g
            try:
                r2n_g = float(brentq(lambda r2: analyze_r2(r2, sr_g, 1.0, er_g, 1.0)["W"] - tW_g,
                                     2.0 + 1e-6, r2m_g - 1e-6, xtol=1e-13))
                rn_g = analyze_r2(r2n_g, sr_g, 1.0, er_g, 1.0)
                dp_g = abs(rn_g["log_Theta_over_Phi"]) * sc_g
                P_g = 4.0 / (math.exp(dp_g) + math.exp(-dp_g))**2
                nlp_g = -math.log(P_g)
                if best_mode is None or nlp_g < best_mode["neg_ln_P"]:
                    best_mode = {
                        "sigma2_over_sigma1": s21_g, "eps2_over_eps1": e21_g,
                        "r2_star_over_l2c": float(r2s_g / 3.0),
                        "W_star_phys": Ws_g, "best_n": int(ng),
                        "neg_ln_P": float(nlp_g), "P_res": float(P_g),
                        "TW_enhancement_SE_AAp_over_neg_ln_P": float(SE_AAp_fig6 / nlp_g),
                    }
            except Exception:
                pass
        if best_mode is not None:
            black_dot_samples.append(best_mode)

    return {
        "fixed_params": {
            "sigma1_J_m2": s1_fig6, "eps1_J_m3": e1_fig6, "vF_m_s": vF,
            "SE_AAp_hbar": float(SE_AAp_fig6),
        },
        "plotted_range": {
            "sigma2_over_sigma1": [1.0, 5.0],
            "eps2_over_eps1": [1.0, 8.0],
            "implied_sigma2_J_m2": [s1_fig6, 5.0 * s1_fig6],
            "implied_eps2_J_m3": [e1_fig6, 8.0 * e1_fig6],
        },
        "box_census_300pts": {
            "grid_shape": [20, 15],
            "sigma2_over_sigma1_range": [1.2, 5.0],
            "eps2_over_eps1_range": [1.0, 8.0],
            "n_has_growing_B_window": n_win,
            "n_exact_matching_growing_B": n_match,
            "n_Theta_gt_Phi_everywhere": n_theta_gt_phi,
            "n_Theta_lt_Phi_on_growing_B_catalyzed": n_theta_lt_phi,
        },
        "growing_B_matching_wedge": wedge_slices,
        "growing_B_matching_wedge_onset_tip": wedge_onset_tip,
        "exact_P1_resonance_near_ratio_0p3": {
            "sigma2_over_sigma1": 10.0 / 3.0,
            "eps2_over_eps1": e21_exact_res,
            "r2_star_over_l2c": r2_exact_res,
            "W_star_phys": W_exact_res,
            "mode_n": int(n_near),
            "P_res": 1.0,
        },
        "discrete_black_dot_samples_gt_1000": black_dot_samples,
        "benchmark_ratio_0p3": {
            "sigma1_over_sigma2": 0.3, "eps1_over_eps2": 0.3,
            "sigma2_over_sigma1": 10.0 / 3.0, "eps2_over_eps1": 10.0 / 3.0,
            "implied_sigma2_J_m2": float(s1_fig6 / 0.3),
            "implied_eps2_J_m3": float(e1_fig6 / 0.3),
            "SE_ApB_hbar": SE_ApB_phys,
            "SE_AB_direct_e1_plus_e2_hbar": float(SE_ApB_phys / (1.3**3)),
            "growing_B_r2_over_l2c_window": [2.0 / 3.0, float(r2_max_b / l2c)],
            "r2_star_over_l2c": float(r2_star_b / l2c),
            "ln_Theta_eq_ln_Phi_over_SE_ApB": float(res_star["ln_Theta"] / res_star["SE_AB"]),
            "ln_Theta_eq_ln_Phi_phys": lnT_star_phys,
            "W_star_phys": W_star_phys,
            "discrete_Bohr_Sommerfeld_modes": discrete_modes,
            "eom_check_dimless_s2_e2_eq_1": {
                "r1": float(res_star["r1"]), "r2": float(r2_star_b),
                "lamA": float(res_star["lamA"]), "Lam": float(res_star["Lam"]),
                "lam_Lam": float(res_star["lam_Lam"]), "lp_Lam": float(lp_Lam_b),
                "outer_wall_accel_a_out": float(a_out_b),
                "lower_bound_e1_over_3s1": float(e1_b / (3.0 * s1_b)),
                "inner_wall_accel_a_in": float(a_in_b),
            },
        },
    }


def verify_hybrid_fig6_sec2_point():
    """
    Out-of-range hybrid combination pairing Tye & Wohns (2011) Fig. 6's fixed
    (sigma1 = 2.5e-11 J/m^2, eps1 = 1.0e-4 J/m^3, vF = 55 m/s) with the bulk 3He
    A-B parameters quoted in Sec. 2 (sigma2 = 9.3e-9 J/m^2, eps2 = 0.013 J/m^3).
    Note: sigma2/sigma1 = 372 and eps2/eps1 = 130 lie far outside Fig. 6's plotted
    domain ([1, 5] x [1, 8]); here SE_AAp/SE_AB = 1.15e-4 << 1, so growing-B matching
    fails in the Theta < Phi direction (NOT via Theorem 4), while Theta = Phi occurs
    only for collapsing inner B bubbles (r2/l2c in [0.647, 0.667)).
    """
    hbar = 1.054571817e-34
    s1, e1 = 2.5e-11, 1.0e-4
    s2, e2 = 9.3e-9, 0.013
    vF = 55.0
    SE_AAp = (27.0 * math.pi**2 / 2.0) * s1**4 / (e1**3 * vF * hbar)
    SE_ApB = (27.0 * math.pi**2 / 2.0) * s2**4 / (e2**3 * vF * hbar)
    SE_AB_direct = (27.0 * math.pi**2 / 2.0) * s2**4 / ((e1 + e2)**3 * vF * hbar)
    scan_res = scan_single_ratio(s1 / s2, e1 / e2, n_pts=100, resonant_only=True)
    scan_cat = scan_single_ratio(s1 / s2, e1 / e2, n_pts=100, resonant_only=False)
    min_Sres_hbar = float(scan_res["min_Sres_over_SE_AAp"] * SE_AAp)
    # Check nearest discrete Bohr-Sommerfeld mode just above r2 = (2/3) l2c
    sr, er = s1 / s2, e1 / e2
    res_lo = analyze_r2(2.0 + 1e-7, sr, 1.0, er, 1.0)
    scale = SE_ApB / res_lo["SE_AB"]
    W_lo_phys = res_lo["W"] * scale
    # W(r2) increases with r2 near r2=2 or decreases? Check r2 = 2.001
    res_step = analyze_r2(2.001, sr, 1.0, er, 1.0)
    W_step_phys = res_step["W"] * scale
    if W_step_phys >= W_lo_phys:
        n_bs = math.ceil(W_lo_phys / math.pi - 0.5)
    else:
        n_bs = math.floor(W_lo_phys / math.pi - 0.5)
    target_W = (n_bs + 0.5) * math.pi / scale
    r2_bs = float(brentq(lambda r2: analyze_r2(r2, sr, 1.0, er, 1.0)["W"] - target_W,
                         2.0 + 1e-7, 2.001, xtol=1e-13))
    r_bs = analyze_r2(r2_bs, sr, 1.0, er, 1.0)
    neg_ln_P_bs = float(2.0 * abs(r_bs["log_Theta_over_Phi"]) * scale - math.log(4.0))
    return {
        "SE_AAp_hbar": float(SE_AAp),
        "SE_AB_hbar": float(SE_ApB),
        "SE_ApB_hbar": float(SE_ApB),
        "SE_AB_direct_e1_plus_e2_hbar": float(SE_AB_direct),
        "s1_s2": float(sr),
        "e1_e2": float(er),
        "sigma2_over_sigma1": float(s2 / s1),
        "eps2_over_eps1": float(e2 / e1),
        "inside_fig6_plotted_range": False,
        "min_neg_ln_P_max_hbar": min_Sres_hbar,
        "SE_ApB_over_min_Sres": float(SE_ApB / min_Sres_hbar),
        "SE_AB_direct_over_min_Sres": float(SE_AB_direct / min_Sres_hbar),
        "nearest_discrete_BS_mode": {
            "mode_n": int(n_bs),
            "r2_over_l2c": float(r2_bs / 3.0),
            "W_phys": float(r_bs["W"] * scale),
            "neg_ln_P_hbar": neg_ln_P_bs,
            "SE_ApB_over_neg_ln_P": float(SE_ApB / neg_ln_P_bs),
        },
        "resonant_A_to_B": scan_res,
        "including_catalyzed": scan_cat,
    }


def check_mpep_eom_violation():
    """
    Quantify the inconsistency of the Tye-Wohns double-bubble ansatz Eq. (10)
    in the purported 'classically allowed' region (lamA < lam < lam_Lam):
    Compare the true Lorentzian radial equation residual and the fact that
    phi_0(r, lam) has non-zero time derivative at lam_A (actually d phi_0/dt = 0 at lam_A
    only for the outer wall; at lam_Lam, the inner wall appears with infinite velocity!).
    Compute the exact 4D/3D energy U(lam) along the ansatz at a concrete resonant point.
    """
    # Take Tye & Wohns arXiv:0910.1088 Fig. 5 parameters: s1=1, s2=1.4, e1=0.25, e2=8.4e-3, r2=14, r1=20
    s1, s2, e1, e2, r2 = 1.0, 1.4, 0.25, 8.4e-3, 14.0
    r1 = solve_r1(r2, s1, s2, e1, e2)
    info = analyze_r2(r2, s1, s2, e1, e2)
    # Check derivative discontinuity of U(lam) at lam = Lam^+!
    Lam = info["Lam"]
    # For lam = Lam + delta (delta -> 0^+), lp = sqrt(2 Lam delta),
    # U2 ~ 2 pi s2 r2 * lp = 2 pi s2 r2 sqrt(2 Lam delta)
    # dU2/dlam ~ pi s2 r2 sqrt(2 Lam / delta) -> +infinity!
    # Also check dm/dlam at Lam^+ -> +infinity, and exact d phi_0/dlam at lam = Lam^+.
    # In the inner bubble, d(lp)/dlam = lam / lp -> +infinity at lam = Lam^+!
    # Thus the inner bubble wall accelerates from lp=0 at infinite speed (|d lp/d lam| = inf),
    # whereas in Minkowski space a causal wall satisfies |d R/dt| < c_GL!
    # Also check the turning point lam = lam_Lam:
    # At lam = lam_Lam, lp = sqrt(lam_Lam^2 - Lam^2) > 0, and BOTH walls have:
    #   d(lam)/dt != 0? Since U(lam_Lam)=0, in the 1D QM reduction dot(lam)=0 at lam_Lam,
    #   so BOTH walls stop simultaneously at (lam = lam_Lam, lp = lp_Lam).
    #   Wait: in the true Lorentzian PDE, the outer wall at r = lam_Lam > l1c = 3 s1/e1
    #   has outward acceleration d^2 R/dt^2 = (e1/s1) - 2/R > (e1/s1)(1 - 2/3) = +e1/(3 s1) > 0!
    #   It CANNOT decelerate and stop! It is exponentially accelerating outward!
    #   And for the inner wall at lp_Lam < l2c = 3 s2/e2:
    #   if lp_Lam < 2 s2/e2, d^2 lp/dt^2 = e2/s2 - 2/lp < 0 (it wants to collapse, NOT expand!).
    l1c = 3.0 * s1 / e1
    l2c = 3.0 * s2 / e2
    lam_Lam = info["lam_Lam"]
    lp_Lam = math.sqrt(lam_Lam**2 - Lam**2)
    outer_accel = e1 / s1 - 2.0 / lam_Lam  # > 0 always since lam_Lam > Lam > lamA > l1c > 2 s1/e1!
    inner_accel = e2 / s2 - 2.0 / lp_Lam   # < 0 when lp_Lam < 2 s2/e2
    return {
        "tw09_fig5_params": {"s1": s1, "s2": s2, "e1": e1, "e2": e2, "r1": r1, "r2": r2, "Lam": Lam},
        "lamA": info["lamA"], "lam_Lam": lam_Lam, "lp_Lam": lp_Lam,
        "l1c": l1c, "l2c": l2c,
        "outer_wall_accel_at_lam_Lam_in_true_EOM": outer_accel,
        "inner_wall_accel_at_lam_Lam_in_true_EOM": inner_accel,
        "outer_wall_can_stop_at_lam_Lam": False,
        "note": ("Along the TW ansatz, at lam=lam_Lam the outer wall satisfies lam_Lam > l1c = 3 s1/e1 > 2 s1/e1, "
                 "so in the true Lorentzian PDE it experiences strictly positive outward acceleration "
                 "a = e1/s1 - 2/lam_Lam > e1/(3 s1) > 0 (for a thin-wall bubble with gamma=1, "
                 "d^2R/dt^2 = (1-Rdot^2)(e1/s1 - 2/R) > 0). Wait: at a turning point Rdot=0, "
                 "U'(R) = 4 pi R (2 s1 - e1 R) < 0 strictly! The ONLY reason U(lam) turns back up "
                 "for lam in (Lam, lam_Lam) is a non-local instantaneous subtraction of outer-wall "
                 "kinetic energy to nucleate the spatially separated inner bubble at x=0 (at infinite "
                 "speed d lp/d lam = lam/lp -> +inf at lam=Lam^+).")
    }


def main():
    t0 = time.time()
    # 1. Exact check of TW Eq. (32) dimensional analysis
    # [s2^8 / e2^6] = (J/m^2)^8 / (J/m^3)^6 = J^2 m^2; [s1^2 * (s1^2/e1^2 - s2^2/e2^2)] = J^2 / m^2!
    # Off by a factor of m^4 = (length)^4!
    # Derive exact asymptotic inequality when s1/s2 << 1, e1/e2 << 1, l1c >> l2c:
    # For r2 in (2/3 l2c, l2c), set r2 = x * l2c with x in (2/3, 1).
    # Then term2 = s2 (1 - x) x^2 l2c^2 = (9 s2^3 / e2^2) x^2 (1 - x).
    # Energy conservation: (e1/3) r1^2 (r1 - l1c) = term2.
    # Let delta = r1 - l1c > 0. If delta << l1c:
    #   delta ~ 3 term2 / (e1 l1c^2) = 3 (e1 / 9 s1^2) term2 = term2 * e1 / (3 s1^2)
    #         = (3 e1 s2^3 / (s1^2 e2^2)) x^2 (1 - x).
    # Condition for allowed window: Lam^2 > lamA^2 <=> r1^2 - r2^2 > l1c r1^2 / (2 r1 - l1c)
    #   <=> r1^2 * 2 (r1 - l1c) / (2 r1 - l1c) > r2^2
    #   In limit delta << l1c: 2 r1 delta > r2^2 <=> 2 l1c delta > r2^2
    #   <=> 2 (3 s1/e1) * (e1/(3 s1^2)) * s2 (1-x) r2^2 > r2^2
    #   <=> 2 (s2 / s1) (1 - x) > 1  <=>  1 - x > s1 / (2 s2)!
    # ALWAYS satisfied for s1/s2 << 1! (Since 1-x can be up to 1/3 >> s1/(2 s2)!)
    # NOW check second-barrier condition: 2(s1+s2) < r1 e1 + r2 e2
    #   With r1 e1 = 3 s1 + e1 delta, r2 e2 = 3 x s2:
    #   2 s1 + 2 s2 < 3 s1 + e1 delta + 3 x s2  <=>  s1 + e1 delta + (3x - 2) s2 > 0,
    #   AUTOMATICALLY satisfied whenever x > 2/3!
    # NOW check ln(Theta/2) vs ln(Phi/2) in the limit s1/s2 << 1, l1c >> l2c!
    #   ln(Theta/2) = (pi^2/4) s1 lamA^3 ~ (pi^2/4) s1 l1c^3 = (27 pi^2/4) s1^4 / e1^3 = (1/2) SE_AAp!
    #   Wait: what is SE_AAp / SE_AB = (s1/s2)^4 / (e1/e2)^3?!
    #   Check for dipole/texture splitting: s1/s2 ~ xi/xi_D = eps, e1/e2 ~ (xi/xi_D)^2 = eps^2:
    #     SE_AAp / SE_AB ~ eps^4 / eps^6 = eps^-2 ~ 10^6 >> 1!!
    #   Meanwhile what is ln(Phi/2) when l1c >> l2c?!
    #     Wait: at r2 = x l2c, as s1/s2 -> 0 and e1/e2 -> 0 with (s1/s2)^4/(e1/e2)^3 >> 1:
    #     Check whether ln(Phi/2) can grow to (1/2) SE_AAp!!
    #     Let's scan numerically right now!

    # 2. Scan physical 3He dipole/Zeeman hierarchy and wider (s1/s2, e1/e2) plane
    s_vals = [1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.3, 0.7]
    e_vals = [1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.1, 0.3, 0.7]
    grid = []
    n_match = 0
    for sr in s_vals:
        for er in e_vals:
            res = scan_single_ratio(sr, er, n_pts=60, resonant_only=True)
            grid.append(res)
            if res["matching_possible"]:
                n_match += 1
    print(f"[TW grid] {len(grid)} points scanned; matching (Theta=Phi, P~1) possible at {n_match} points")

    # Print key slice: physical dipole/texture scaling e1/e2 = (s1/s2)^2
    print("[physical dipole/texture line e1/e2 = (s1/s2)^2]:")
    dipole_line = []
    for sr in [1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.3]:
        er = sr**2
        r = scan_single_ratio(sr, er, n_pts=100, resonant_only=True)
        dipole_line.append(r)
        print(f"  s1/s2={sr:.0e}, e1/e2={er:.0e}: l1c/l2c={r['l1c_over_l2c']:.1e}, "
              f"SE_AAp/SE_AB={r['SE_AAp_over_SE_AB']:.1e}, match={r['matching_possible']}, "
              f"min(lnT)/SE_AB={r['min_ln_Theta_over_SE_AB']:.3e}, "
              f"max(lnP)/SE_AB={r['max_ln_Phi_over_SE_AB']:.3e}, "
              f"min(S_res)/SE_AB={r['min_Sres_over_SE_AB']:.3e}")

    # Analyze actual Fig. 6 domain ([1,5] x [1,8]) AND the out-of-range hybrid Sec. 2 combination
    fig6_domain = analyze_tye_wohns_fig6_domain()
    c = fig6_domain["box_census_300pts"]
    b03 = fig6_domain["benchmark_ratio_0p3"]
    print(f"[TW Fig. 6 domain] 300-pt box [1.2,5]x[1,8]: window={c['n_has_growing_B_window']}, "
          f"exact growing-B matching={c['n_exact_matching_growing_B']}, "
          f"Theta>Phi={c['n_Theta_gt_Phi_everywhere']}, Theta<Phi(cat)={c['n_Theta_lt_Phi_on_growing_B_catalyzed']}")
    print(f"  benchmark s1/s2=e1/e2=0.3: r2*/l2c={b03['r2_star_over_l2c']:.6f}, "
          f"W*={b03['W_star_phys']:.2f}, best mode -ln(P)={min(m['neg_ln_P'] for m in b03['discrete_Bohr_Sommerfeld_modes']):.4f}, "
          f"a_out={b03['eom_check_dimless_s2_e2_eq_1']['outer_wall_accel_a_out']:.4f} > 0")

    hybrid_check = verify_hybrid_fig6_sec2_point()
    print(f"[Out-of-range hybrid s2/s1=372, e2/e1=130] SE_AAp={hybrid_check['SE_AAp_hbar']:.3e}, "
          f"SE_AB={hybrid_check['SE_AB_hbar']:.3e}, match_AB={hybrid_check['resonant_A_to_B']['matching_possible']}, "
          f"min(S_res)/SE_AB={hybrid_check['resonant_A_to_B']['min_Sres_over_SE_AB']}, "
          f"min(S_res)/SE_AAp={hybrid_check['resonant_A_to_B']['min_Sres_over_SE_AAp']}")

    # Print which points in the 2D grid DO achieve matching (Theta = Phi)
    print("[grid points with Theta=Phi matching OR S_res < SE_AB]:")
    for r in grid:
        if r["has_window"] and (r["matching_possible"] or (r["min_Sres_over_SE_AB"] is not None and r["min_Sres_over_SE_AB"] < 1.0)):
            print(f"  s1/s2={r['s1_s2']:.0e}, e1/e2={r['e1_e2']:.0e}: l1c/l2c={r['l1c_over_l2c']:.2e}, "
                  f"SE_AAp/SE_AB={r['SE_AAp_over_SE_AB']:.2e}, match={r['matching_possible']}, "
                  f"min(S_res)/SE_AB={r['min_Sres_over_SE_AB']:.3e}")

    # 3. Check exact matching boundary along constant s1/s2 = 1e-3, varying e1/e2
    # Wait: why would max(lnPhi) vs min(lnTheta) cross? Check!
    boundary_slice = []
    for er in np.geomspace(1e-6, 1e-2, 17):
        r = scan_single_ratio(1e-3, float(er), n_pts=80, resonant_only=True)
        boundary_slice.append(r)
        if r["has_window"]:
            print(f"  [s1/s2=1e-3] e1/e2={er:.2e}: SE_AAp/SE_AB={r['SE_AAp_over_SE_AB']:.2e}, "
                  f"min(lnT)/SE_AB={r['min_ln_Theta_over_SE_AB']:.2e}, "
                  f"max(lnP)/SE_AB={r['max_ln_Phi_over_SE_AB']:.2e}, "
                  f"match={r['matching_possible']}, S_res/SE_AB={r['min_Sres_over_SE_AB']:.2e}")

    # 4. EOM violation check
    eom_viol = check_mpep_eom_violation()
    print(f"[EOM check] TW09 Fig.5: r1={eom_viol['tw09_fig5_params']['r1']:.3f}, "
          f"lamA={eom_viol['lamA']:.3f}, Lam={eom_viol['tw09_fig5_params']['Lam']:.3f}, lam_Lam={eom_viol['lam_Lam']:.3f}, "
          f"outer accel at lam_Lam = {eom_viol['outer_wall_accel_at_lam_Lam_in_true_EOM']:.4f} > 0!")

    out = {
        "tw_eq32_dimensional_check": {
            "LHS_units": "J^2 m^2 (sigma2^8 / eps2^6)",
            "RHS_units": "J^2 m^-2 (sigma1^2 * (sigma1^2/eps1^2 - sigma2^2/eps2^2))",
            "consistent": False,
            "note": "Off by length^4; exact asymptotic window check derived directly from Eqs. (15) & (17)."
        },
        "dipole_line": dipole_line,
        "tw_fig6_domain": fig6_domain,
        "tw_fig6_sec2_hybrid_out_of_range": hybrid_check,
        "grid_2d": grid,
        "s1_s2_1e3_slice": boundary_slice,
        "mpep_eom_violation": eom_viol,
        "runtime_s": round(time.time() - t0, 2),
    }
    here = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(here, "tye_wohns_data.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"[done] saved {out_path} in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()

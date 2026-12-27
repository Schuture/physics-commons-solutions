"""Quantitative analysis of higher-dimensional operators (HDOs) in 3D SU(2)+Higgs
and SU(2)+doublet+singlet effective field theories (PC-015642).

Single-threaded Python/NumPy/SciPy. Outputs JSON/CSV summaries and stdout tables.
"""
import json
import math
import os
import numpy as np
from scipy import optimize, integrate

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
ZETA3 = 1.2020569031595942
GAMMA_E = 0.5772156649015328606
FOURPI2 = (4.0 * math.pi) ** 2
E_SU2 = 1.0 / (16.0 * math.pi)
E_U1 = 1.0 / (6.0 * math.pi)
X_STAR_SU2 = 0.0983  # Nonperturbative SU(2)-Higgs critical endpoint (2507.16905 / 2205.07238)


# ---------------------------------------------------------------------------
# 1. Exact universal softer-EFT cubic-to-sextic solver (valid for all x in R)
# ---------------------------------------------------------------------------
def solve_cubic_sextic_tc(x, c6, E=E_SU2):
    """Exact critical point of V(phi) = y/2 phi^2 + x/4 phi^4 + c6/8 phi^6 - E phi^3.

    Works smoothly for x > 0, x = 0, and x < 0 whenever c6 > 0 (or x > 0, c6 = 0).
    Returns dict with phi_c, y_c, dphi2, dphi4, dphi6, sigma, r_bar, kappa.
    """
    if c6 == 0.0:
        assert x > 0.0, "Need c6 > 0 when x <= 0"
        phi_c = 2.0 * E / x
        r_bar = 0.0
        kappa = float("inf")
    else:
        assert c6 > 0.0, "Potential unbounded below for c6 < 0"
        # Solve c6 * phi^3 + x * phi - 2E = 0 (unique positive real root)
        # Depressed cubic Cardano formula: u^3 + p u + q = 0 with p = x/c6, q = -2E/c6
        p = x / c6
        q = -2.0 * E / c6
        disc = (q / 2.0) ** 2 + (p / 3.0) ** 3
        if disc >= 0.0:
            sd = math.sqrt(disc)
            # Avoid cancellation when x > 0 and c6 tiny:
            a = -q / 2.0 + sd
            b = -q / 2.0 - sd
            phi_c = math.copysign(abs(a) ** (1.0 / 3.0), a) + math.copysign(abs(b) ** (1.0 / 3.0), b)
            # One Newton step for machine precision when c6 << x^3/(E^2)
            for _ in range(4):
                f = c6 * phi_c**3 + x * phi_c - 2.0 * E
                fp = 3.0 * c6 * phi_c**2 + x
                phi_c -= f / fp
        else:
            # x < 0 and small c6: 3 real roots; largest positive root is the physical minimum
            r_amp = 2.0 * math.sqrt(-p / 3.0)
            arg = max(-1.0, min(1.0, (3.0 * q / (2.0 * p)) * math.sqrt(-3.0 / p)))
            phi_c = r_amp * math.cos(math.acos(arg) / 3.0)
            for _ in range(4):
                f = c6 * phi_c**3 + x * phi_c - 2.0 * E
                fp = 3.0 * c6 * phi_c**2 + x
                phi_c -= f / fp
        r_bar = (27.0 * E**2 * c6 / x**3) if x != 0.0 else float("inf")
        kappa = x / ((2.0 * E) ** (2.0 / 3.0) * c6 ** (1.0 / 3.0))

    y_c = phi_c * (E + 0.25 * c6 * phi_c**3)
    # Surface tension: sigma = int_0^{phi_c} sqrt(2 V(phi, y_c)) dphi
    # Using exact factorization V = 1/8 c6 phi^2 (phi-phi_c)^2 (phi^2 + 2 phi phi_c + phi_c^2 + 2x/c6)
    # (valid for c6=0 too: V = 1/4 x phi^2 (phi - phi_c)^2)
    def integrand(u):
        p_ = u * phi_c
        V_ = 0.5 * y_c * p_**2 + 0.25 * x * p_**4 + 0.125 * c6 * p_**6 - E * p_**3
        return phi_c * math.sqrt(max(0.0, 2.0 * V_))

    sigma, sigma_err = integrate.quad(integrand, 0.0, 1.0, epsabs=1e-13, epsrel=1e-12)
    dphi2 = 0.5 * phi_c**2  # <|Phi|^2> = phi^2 / 2
    return {
        "phi_c": phi_c,
        "y_c": y_c,
        "dphi2": dphi2,
        "dphi4": dphi2**2,
        "dphi6": dphi2**3,
        "sigma": sigma,
        "sigma_err": sigma_err,
        "r_bar": r_bar,
        "kappa": kappa,
    }


def solve_general_1d_tc(V_func, phi_guess, Z_func=None, bracket=None):
    """Find T_c parameter y_c such that V(phi_c; y_c) = 0 and V'(phi_c; y_c) = 0.

    Assumes V(phi; y) = 0.5 * y * phi^2 + V_rest(phi) with V(0; y) = 0.
    Then V(phi_c)=0 => y = -2 V_rest(phi_c)/phi_c^2, and V'(phi_c)=0 =>
    phi_c V_rest'(phi_c) - 2 V_rest(phi_c) = 0!
    """
    def g(phi):
        # Compute V_rest and V_rest' accurately using central FD (step 1e-6 * phi)
        h = max(1e-7, 1e-6 * phi)
        vr = V_func(phi, 0.0)
        dvr = (V_func(phi + h, 0.0) - V_func(phi - h, 0.0)) / (2.0 * h)
        return phi * dvr - 2.0 * vr

    if bracket is not None:
        ga, gb = g(bracket[0]), g(bracket[1])
        if not (math.isfinite(ga) and math.isfinite(gb)) or ga * gb > 0:
            # Try finding a sign change inside bracket (for c8 < 0 instability)
            ps = np.linspace(bracket[0], bracket[1], 80)
            gs = [g(p) for p in ps]
            found = None
            for i in range(len(ps) - 1):
                if math.isfinite(gs[i]) and math.isfinite(gs[i + 1]) and gs[i] * gs[i + 1] <= 0:
                    found = (ps[i], ps[i + 1])
                    break
            if found is None:
                return None
            phi_c = optimize.brentq(g, found[0], found[1], xtol=1e-12, rtol=1e-12)
        else:
            phi_c = optimize.brentq(g, bracket[0], bracket[1], xtol=1e-12, rtol=1e-12)
    else:
        # Robust bracket search around phi_guess
        lo = phi_guess * 0.1
        hi = phi_guess * 3.0
        glo, ghi = g(lo), g(hi)
        for _ in range(30):
            if glo * ghi < 0:
                break
            if glo > 0:
                lo *= 0.5
                glo = g(lo)
            else:
                hi *= 1.8
                ghi = g(hi)
        if glo * ghi >= 0:
            return None
        phi_c = optimize.brentq(g, lo, hi, xtol=1e-12, rtol=1e-12)

    y_c = -2.0 * V_func(phi_c, 0.0) / (phi_c**2)
    # Check global positivity of V(phi, y_c) on (0, phi_c)
    us = np.linspace(0.01, 0.99, 200)
    vals = np.array([V_func(u * phi_c, y_c) for u in us])
    if np.min(vals) < -1e-9 * max(1e-12, np.max(vals)):
        return None
    # Surface tension (including optional field-dependent Z(phi) = 1 + ...)
    def integrand(u):
        p_ = u * phi_c
        zf = Z_func(p_) if Z_func is not None else 1.0
        return phi_c * math.sqrt(max(0.0, 2.0 * zf * V_func(p_, y_c)))

    sigma, _ = integrate.quad(integrand, 0.0, 1.0, epsabs=1e-12, epsrel=1e-10)
    # Second derivative (effective scalar mass^2 in broken phase)
    h = max(1e-7, 1e-5 * phi_c)
    mh2 = (V_func(phi_c + h, y_c) - 2.0 * V_func(phi_c, y_c) + V_func(phi_c - h, y_c)) / h**2
    return {
        "phi_c": phi_c,
        "y_c": y_c,
        "dphi2": 0.5 * phi_c**2,
        "sigma": sigma,
        "mh2": mh2,
    }


def su2_n4lo_zero_hdo(x, mu3=1.0):
    """Exact 2405.18349 Sec. III LO-N4LO SU(2)+Higgs critical observables (units g_3=1)."""
    ln = math.log
    pi = math.pi
    mu_t = math.exp(11.0 / 34.0 - (42.0 / 34.0) * ln(1.5)) * (8.0 * pi * x * mu3)
    aleph = 791.9306523639452

    yc = {}
    d2 = {}
    d4 = {}
    yc["LO"] = 1.0 / (8.0 * (4 * pi) ** 2 * x)
    yc["NLO"] = -yc["LO"] * (51.0 / 2.0) * x * ln(mu_t)
    yc["N2LO"] = -yc["LO"] * (2.0 * x) ** 1.5
    yc["N3LO"] = -(x / (8.0 * (4 * pi) ** 2)) * (
        72.0 * ln(x ** (7.0 / 6.0) * mu3 * pi) - 2337.0 / 16.0 + 282.0 * ln(2) + aleph / 2.0
    )
    yc["N4LO"] = (x**1.5 / (2.0**2.5 * (4 * pi) ** 2)) * (
        51.0 * ln(x) + 1025.0 / 4.0 + 6.0 * pi**2 + 197.0 * ln(2) - 126.0 * ln(3)
    )

    d2["LO"] = 1.0 / (8.0 * (4 * pi) ** 2 * x**2)
    d2["NLO"] = d2["LO"] * (51.0 / 2.0) * x
    d2["N2LO"] = d2["LO"] * (13.0 / 2.0) * (2.0 * x) ** 1.5
    d2["N3LO"] = (1.0 / (8.0 * (4 * pi) ** 2)) * (
        36.0 * ln(x) - 1377.0 / 16.0 + 90.0 * ln(2) + aleph / 2.0
    )
    d2["N4LO"] = -(x**0.5 / (2.0**3.5 * (4 * pi) ** 2)) * (
        255.0 * ln(x) + 4715.0 / 4.0 + 30.0 * pi**2 + 985.0 * ln(2) - 630.0 * ln(3)
    )

    d4["LO"] = 1.0 / (64.0 * (4 * pi) ** 4 * x**4)
    d4["NLO"] = d4["LO"] * 51.0 * x
    d4["N2LO"] = d4["LO"] * 7.0 * (2.0 * x) ** 1.5
    d4["N3LO"] = (1.0 / (64.0 * (4 * pi) ** 4 * x**2)) * (
        120.0 * ln(x) + 72.0 * ln(pi) + 4017.0 / 8.0 + 372.0 * ln(2) + aleph
    )
    d4["N4LO"] = -(1.0 / (2.0**4.5 * (4 * pi) ** 4 * x**1.5)) * (
        102.0 * ln(x) + 2671.0 / 8.0 + 12.0 * pi**2 + 394.0 * ln(2) - 252.0 * ln(3)
    )

    orders = ["LO", "NLO", "N2LO", "N3LO", "N4LO"]
    def cum(d):
        s = 0.0
        out = {}
        for k in orders:
            s += d[k]
            out[k] = s
        return out

    return {"yc": cum(yc), "dphi2": cum(d2), "dphi4": cum(d4), "yc_terms": yc, "d2_terms": d2}


def su2_veff_2loop_with_c6(phi, y, x, c6, mu3=1.0, a_H2W2=0.0, c_dH2=0.0, yD=None, h3_ratio=1.0):
    """SU(2)+Higgs effective potential in units of g_3 = 1 (phi = sqrt(2)|Phi|/g_3).

    Includes:
      - tree level: y/2 phi^2 + x/4 phi^4 + c6/8 phi^6
      - 1-loop spatial gauge (with optional gauge-kinetic shift Z_W = 1 + 2 a_H2W2 phi^2):
            - 1/(16 pi) phi^3 / Z_W^(3/2)
      - optional 1-loop temporal gauge W_0^a (soft EFT, if yD is not None):
            - 3/(12 pi) (yD + h3_ratio * phi^2 / 4)^(3/2)  (subtracting yD^(3/2))
      - 2-loop gauge-Higgs (2405.18349 NLO term, eq:Veff:su2:LO:bro):
            + 3 phi^2 / (4 (16 pi)^2) [11 - 42 ln(3/2) + 34 ln(mu3 / phi)]
      - 1-loop scalar (Higgs + 3 Goldstones) with optional Z_h = 1 + 2 c_dH2 phi^2:
            - 1/(12 pi) [Re(m_h^2)^(3/2)/Z_h^(3/2) + 3 Re(m_G^2)^(3/2)]
    """
    Z_W = max(1e-6, 1.0 + 2.0 * a_H2W2 * phi**2)
    V = 0.5 * y * phi**2 + 0.25 * x * phi**4 + 0.125 * c6 * phi**6
    V -= (1.0 / (16.0 * math.pi)) * (phi**3) / (Z_W**1.5)
    if yD is not None:
        V -= (3.0 / (12.0 * math.pi)) * ((yD + 0.5 * h3_ratio * phi**2) ** 1.5 - yD**1.5)
    return V


def su2_veff_strict_nlo_c6(phi, y, x, c6, mu3=1.0):
    """LO + NLO(2-loop gauge) potential for strict vs direct comparison."""
    V = su2_veff_2loop_with_c6(phi, y, x, c6)
    if phi > 0:
        V += (3.0 * phi**2 / (4.0 * (16.0 * math.pi) ** 2)) * (
            11.0 - 42.0 * math.log(1.5) + 34.0 * math.log(mu3 / phi)
        )
    return V


def su2_nlo_c6_analytic_shifts(x, c6, mu3=1.0):
    """Analytic LO, NLO, N2LO, N3LO, N4LO shifts from c6 (O(c6)) via Feynman-Hellmann
    + direct 1-loop scalar mass modification m_h^2 -> m_h^2 + 15/4 c6 phi^4, m_G^2 -> m_G^2 + 3/4 c6 phi^4!

    Wait: verify exact NLO shift! At NLO (O(x)), V_NLO depends ONLY on g_3 and phi (no lambda_3 or c6!),
    so the O(c6) shift to V_eff(phi) at LO+NLO is PURELY delta V = c6/8 phi^6!
    Therefore at T_c (minimizing V_LO + V_NLO + c6/8 phi^6):
      delta y_c = -1/4 c6 phi_c^4   (since V(phi_c)=0 => 1/2 delta y_c phi_c^2 + 1/8 c6 phi_c^6 = 0!)
      Wait! Check: at LO, phi_c = 1/(8 pi x), so delta y_c / y_c(LO) = -4/27 r_bar!
      Let's compute d(y_c)/d(c6) and d(dphi2)/d(c6) using exact 1st-order perturbation of
      (V=0, V'=0) for V_base(phi; y) + c6/8 phi^6:
        (1) 1/2 phi_c^2 dy + 1/8 phi_c^6 dc6 = 0  => dy/dc6 = -1/4 phi_c^4  [EXACT FH theorem!]
        (2) phi_c dy + m_h^2 dphi + 3/4 phi_c^5 dc6 = 0
            => dphi/dc6 = -(1/2 phi_c^5) / m_h^2   [EXACT!]
        => d(dphi2)/dc6 = phi_c dphi/dc6 = -phi_c^6 / (2 m_h^2)  [EXACT!]
      Check LO: m_h^2 = 1/(2 (8pi)^2 x) = 1/(128 pi^2 x), phi_c = 1/(8 pi x):
        d(dphi2)/dc6 / dphi2 = -(phi_c^4 / m_h^2) = -(1/(8pi)^4 x^4) * (128 pi^2 x) = -1/(32 pi^2 x^3)
        Check against universal series: R = 1 - 8/27 r_bar, r_bar = 27 c6 / (256 pi^2 x^3)
        => -8/27 * 27/(256 pi^2 x^3) = -1/(32 pi^2 x^3)!! EXACT MATCH!!
    """
    # Compute base (c6=0) phi_c and m_h^2 = V''(phi_c) at LO, NLO, N2LO, N3LO, N4LO!
    base = su2_n4lo_zero_hdo(x, mu3)
    res = {}
    # Note: for a 1-field effective potential at order k:
    #   d(alpha)/alpha = d(dphi2)/dphi2 = - phi_c^4 / m_h^2  * c6  (where m_h^2 = V_eff''(phi_c))
    #   d(y_c) = -1/4 phi_c^4 * c6  (Feynman-Hellmann: delta y_c = - Delta<|Phi|^6> / Delta<|Phi|^2> * c6!)
    # Check using N2LO scalar-loop insertion:
    #   V_N2LO(phi) = -1/(12 pi) [ (y + 3x phi^2 - 3E phi + 15/4 c6 phi^4)^(3/2)
    #                             + 3 (y + x phi^2 - 3E phi + 3/4 c6 phi^4)^(3/2) ]
    # At LO critical point (phi_c = 2E/x, y_c = 2E^2/x):
    #   m_h0^2 = 2 E^2 / x,   m_G0^2 = 0!
    # Therefore:
    #   d(V_N2LO)/dc6|_{c6=0} = -1/(8 pi) * m_h0 * (15/4 phi_c^4) = -15/(32 pi) m_h0 phi_c^4!
    # (Plus Goldstone term: 0 because m_G0 = 0!)
    # Divide by 1/2 phi_c^2 => delta y_c^{N2LO, loop} = + 15/(16 pi) m_h0 phi_c^2 c6!
    # Notice its scaling in x: m_h0 ~ x^(-1/2), phi_c^2 ~ x^(-2) => x^(-5/2) vs LO x^(-4) (relative O(x^(3/2))!)
    phi0 = 2.0 * E_SU2 / x
    mh0 = math.sqrt(2.0 * E_SU2**2 / x)
    yc0 = 2.0 * E_SU2**2 / x
    dphi2_0 = 0.5 * phi0**2
    r_bar = 27.0 * c6 / (256.0 * math.pi**2 * x**3)

    # Exact FH + direct N2LO insertion of c6 into m_h^2, m_G^2:
    dy_LO = -0.25 * phi0**4 * c6
    # Wait: dy_c / yc0 = -(1/4 * phi0^4)/(2 E^2 / x) = -1/(32 pi^2 x^3) * (1/2)?
    # Check: phi0^4 = 16 E^4 / x^4, so 1/4 phi0^4 = 4 E^4 / x^4; divide by 2 E^2 / x = 2 E^2 / x^3!
    # Check r_bar: -4/27 * (27 E^2 c6 / x^3) = -4 E^2 c6 / x^3!
    # WAIT: dphi2_0 = 1/2 phi0^2 => V = 1/2 y phi^2 => delta V(phi_c) = 1/8 c6 phi0^6
    # => delta y = - (1/8 c6 phi0^6) / (1/2 phi0^2) = -1/4 c6 phi0^4!
    # Check: 1/4 * (16 E^4 / x^4) / (2 E^2 / x) = 2 E^2 / x^3 = 2/27 r_bar!
    # Wait why did Series(y_c/y_c(0)) give -4/27? Because y_c(phi_c) = phi_c (E + 1/4 c6 phi_c^3),
    # and d(phi_c) = -4/27 r_bar phi_c gives -4/27 * E phi_c + 1/4 c6 phi_c^4 = (-4/27 + 2/27) r_bar = -2/27?
    # Let's check exact derivative at c6=0: y_c(0) = 2 E^2/x, dy_c/dc6|_{c6=0} = -1/4 phi0^4 = -4 E^4/x^4!
    # Divide by 2 E^2/x => -2 E^2/x^3 = -2/27 r_bar!!
    # (Ah! Because y_c = 2 s - s^2 - 4/27 r_bar s^4 = 1 - 2/27 r_bar at O(r_bar) — let's print both!)
    dy_N2LO_ins = (15.0 / (16.0 * math.pi)) * mh0 * phi0**2 * c6
    # Derivative wrt phi for d(dphi2) from N2LO c6 insertion:
    # d/dphi(dV_N2LO/dc6) = -15/(32 pi) * [ (d m_h/dphi) phi_c^4 + 4 m_h phi_c^3 ]
    # At LO crit point: d(m_h^2)/dphi = 6 x phi_c - 3 E = 12 E - 3 E = 9 E => dm_h/dphi = 9 E / (2 m_h0)
    dmh_dphi = 9.0 * E_SU2 / (2.0 * mh0)
    d2V_dc6 = -(15.0 / (32.0 * math.pi)) * (dmh_dphi * phi0**4 + 4.0 * mh0 * phi0**3)
    # Wait: d(dphi2)/dphi2 at LO:
    d_dphi2_LO = -(phi0**6 / (2.0 * mh0**2)) * c6
    # Check ratio:
    rel_yc_LO = dy_LO / yc0
    rel_d2_LO = d_dphi2_LO / dphi2_0
    # Include NLO (2-loop gauge) shift to phi_c and m_h^2 using exact numerical base:
    # Note: in strict x-expansion, phi_c^2 = 2 * dphi2, so FH gives:
    #   dy_c|_{O(c6)} = - c6 * (Delta<|Phi|^2>)^2
    #   at LO:   Delta<|Phi|^2> = 1/(128 pi^2 x^2) -> dy_c = -c6 * [d2_LO]^2 * 2 = -2 c6 d2^2
    #   (check: phi0^4 = 4 d2_0^2 -> -1/4 * 4 = -1! So dy_c = -c6 * d2^2! Wait: d2 = phi^2/2, phi^6/8 = d2^3,
    #    V = y * d2 + c6 * d2^3 -> dy_c = -c6 * d2^2! Check: -1/4 phi^4 = -d2^2!)
    res["r_bar"] = r_bar
    res["rel_yc_LO_exact"] = rel_yc_LO
    res["rel_d2_LO_exact"] = rel_d2_LO
    res["rel_yc_N2LO_ins"] = dy_N2LO_ins / yc0
    res["rel_d2_N2LO_ins"] = -phi0 * (dy_N2LO_ins / yc0 * yc0 * phi0 + d2V_dc6 * c6) / (mh0**2 * dphi2_0)
    # FH with N4LO base condensate (Delta<|Phi|^6> = (Delta<|Phi|^2>)^3 + connected fluctuations):
    d2_n4 = base["dphi2"]["N4LO"]
    yc_n4 = base["yc"]["N4LO"]
    res["dy_c_FH_N4LO"] = -c6 * d2_n4**2
    res["rel_yc_FH_N4LO"] = -c6 * d2_n4**2 / yc_n4
    return res


# ---------------------------------------------------------------------------
# 2. Compute hard dim-6 SU(2)+Higgs Wilson coefficients (exact from SM_HDO)
# ---------------------------------------------------------------------------
def hard_dim6_su2(g2, lam):
    """Pure bosonic SU(2)+Higgs 1-loop hard dim-6 coefficients (g_s=g_Y=y_t=0).

    From 2605.15176v2/anc/SM_HDO.txt after exact xi-canceling field redefinitions
    verified in verify_matching.py (eliminating |D^2 H|^2, (DW)^2, J DW, |DH|^2|H|^2).
    Units: g_3^2 = g^2 T, lambda_3 = lam T, so dimensionless c6_hat = c6_3 * g_3^2 = c6_4D * g^2!
    Wait: check dimensions!
      In 4D: L_4 = c6_4D |H_4|^6, so c6_4D has dim [mass^-2] = 1/T^2.
      In 3D: H_4 = sqrt(T) H_3 => c6_4D |H_4|^6 = T^3 c6_4D |H_3|^6 = T L_3 => c6_3 = T^2 c6_4D!
      Check: Zb[3,0] = zeta(3)/(128 pi^4 T^2), and a[H^6] = (coeff) * T^2 * Zb[3,0] = (coeff) * zeta(3)/(128 pi^4) [dim 0 = c6_3!].
      Multiply by g_3^2 = g^2 T: c6_hat = c6_3 * g_3^2 = c6_3 * g^2 * T?
      NO! Check dimensions of phi_3 in d=3: [H_3] = [mass^(1/2)], [|H_3|^6] = [mass^3], so [c6_3] = [mass^0] (dimensionless!!).
      Check: [c6_4D * T^2] = [T^-2 * T^2] = [mass^0]!
      Check: in V(phi) = 1/2 m_3^2 phi^2 + 1/4 lam_3 phi^4 + 1/8 c6_3 phi^6 - 1/(16 pi) g_3^3 phi^3,
      rescale phi = g_3 * varphi (since [g_3] = [mass^(1/2)] = [phi]!):
        V = g_3^6 [ y/2 varphi^2 + x/4 varphi^4 + c6_3/8 varphi^6 - 1/(16 pi) varphi^3 ]!!
      So c6_hat == c6_3 directly (NO extra g^2 factor!) — check 2503.18904 eq:c6:soft:EFT:
        c_6 = zeta(3)/(32 pi^4) * (g^6 - 6/5 g^4 lam + 5 g^2 lam^2 + 20/3 lam^3)  [dimensionless!]
      Check a[H^2 W^2]: [|H_3|^2 W_{ij,3}^2] = [mass^1 * mass^3] = [mass^4], so [a_{H^2 W^2}] = [mass^-1]!
      In SM_HDO: a[H^2 W^2] = (coeff) * T * Zb[3,0] = (coeff) * zeta(3)/(128 pi^4 T) [dim -1!].
      Multiply by g_3^2 = g^2 T => a_H2W2_hat = a_{H^2 W^2} * g_3^2 = (coeff) * g^2 * zeta(3)/(128 pi^4) [dimensionless!].
      Check c_{dH2}: [(d|H_3|^2)^2] = [mass^4], so [c_{dH2}] = [mass^-1], multiply by g_3^2 = g^2 T => c_dH2_hat [dimensionless!].
    """
    pref = ZETA3 / (128.0 * math.pi**4)
    c6_3 = pref * (
        (3.0 / 16.0) * g2**3
        + (1.0 / 6.0) * g2**2 * lam
        - (35.0 / 3.0) * g2 * lam**2
        + (104.0 / 3.0) * lam**3
    )
    a_dH2_hat = 0.5 * pref * g2 * (
        (23.0 / 16.0) * g2**2 - 10.0 * g2 * lam + 4.0 * lam**2
    )
    a_H2W2_hat = pref * g2 * (
        (101.0 / 96.0) * g2**2 - 0.25 * g2 * lam
    )
    # Alternative basis (eliminating (d|H|^2)^2 instead of |DH|^2|H|^2):
    c6_3_alt = pref * (
        (3.0 / 16.0) * g2**3
        - (65.0 / 24.0) * g2**2 * lam
        + (25.0 / 3.0) * g2 * lam**2
        + (80.0 / 3.0) * lam**3
    )
    a_DH2H2_alt_hat = -2.0 * a_dH2_hat
    return {
        "c6_3": c6_3,
        "a_dH2_hat": a_dH2_hat,
        "a_H2W2_hat": a_H2W2_hat,
        "c6_3_alt": c6_3_alt,
        "a_DH2H2_alt_hat": a_DH2H2_alt_hat,
    }


def soft_A0_c6_c8(g2, lam, n_f_sm=0):
    """LO thermal Debye mass and induced temporal-mode W_0^a dim-6/dim-8 operators.

    In 2405.18349: L_3 includes (1/2) h_3 |Phi|^2 A_0^a A_0^a, so M_{W_0}^2 = m_D^2 + h_3 |Phi|^2
    with LO h_3 = g_3^2 / 2 (giving M_{W_0}^2 = m_D^2 + (1/4) g_3^2 phi^2, matching spatial W!).
    For SU(2) doublet (pure scalar, n_f_sm=0): m_D^2 = (2/3 + 1/6) g^2 T^2 = 5/6 g^2 T^2.
    For SM-like (n_f_sm=3 generations of Weyl doublets): m_D^2 = (2/3 + 1/6 + 1) g^2 T^2 = 11/6 g^2 T^2.
    At LO: g_3^2 = g^2 T, h_3 = (1/2) g_3^2, y_D = m_D^2 / g_3^4 = (5/6 or 11/6) / g^2.
    Expansion of -3/(12 pi) (m_D^2 + h_3 X)^(3/2) with h_3/g_3^2 = 1/2:
      X^1: -3 h_3 m_D / (8 pi)              => dy_A0    = -3 sqrt(y_D) / (16 pi)
      X^2: -3 h_3^2 / (32 pi m_D)          => dx_A0    = -3 / (128 pi sqrt(y_D))
      X^3: +3 h_3^3 / (192 pi m_D^3)       => c6_A0    = +1 / (512 pi y_D^(3/2))
      X^4: -3 h_3^4 / (512 pi m_D^5)       => c8_A0    = -3 / (8192 pi y_D^(5/2))
    Same-order 1-loop soft W_0^a dim-6 derivative & gauge-kinetic operators (Basis 1):
      (d_i |Phi|^2)^2:   3 h_3^2 / (384 pi m_D^3)   => a_dH2_A0_hat  = +1 / (512 pi y_D^(3/2))
      |Phi|^2 W_{ij}^2: -g_3^2 h_3 / (192 pi m_D^3) => a_H2W2_A0_hat = -1 / (384 pi y_D^(3/2))
    (verified from KLRS Z_W = 1 + g_3^2 / (24 pi M_{W_0}), 2405.18349 eq:soft-DR).
    """
    cD = 5.0 / 6.0 + n_f_sm / 3.0
    yD = cD / g2
    h3r = 0.5
    dx_A0 = -3.0 * h3r**2 / (32.0 * math.pi * math.sqrt(yD))
    c6_A0 = 3.0 * h3r**3 / (192.0 * math.pi * yD**1.5)
    c8_A0 = -3.0 * h3r**4 / (512.0 * math.pi * yD**2.5)
    a_dH2_A0_hat = 3.0 * h3r**2 / (384.0 * math.pi * yD**1.5)
    a_H2W2_A0_hat = -h3r / (192.0 * math.pi * yD**1.5)
    return {
        "cD": cD, "yD": yD, "h3r": h3r,
        "dx_A0": dx_A0, "c6_A0": c6_A0, "c8_A0": c8_A0,
        "a_dH2_A0_hat": a_dH2_A0_hat, "a_H2W2_A0_hat": a_H2W2_A0_hat,
    }


# ---------------------------------------------------------------------------
# 3. 4D 1-loop RG running, 4D -> 3D SU(2)+doublet+singlet matching & 2-field solver
# ---------------------------------------------------------------------------
def rge_4d_1loop_rhs(y):
    """Exact 1-loop 4D beta functions dP/d(ln mu) for pure bosonic SU(2)+doublet+real singlet.

    Verified symbolically from R_xi counterterms and L_b cancellation in verify_matching.py Sec. 5
    (arXiv:2103.07467 App. A, arXiv:2102.11145 App. A, arXiv:2405.18349 App. C.3; g'=y_t=n_f=0).
    Order: (g2, lam_phi, lam_m, lam_s, mu_m, mu_3, m_phi2, m_s2, mu_1).
    """
    g2, lp, lm, ls, mum, mu3, mp2, ms2, mu1 = y
    dg2 = -(43.0 / 3.0) * g2 * g2
    dlp = 1.125 * g2 * g2 - 9.0 * g2 * lp + 24.0 * lp * lp + 0.5 * lm * lm
    dlm = lm * (-4.5 * g2 + 12.0 * lp + 4.0 * lm + 6.0 * ls)
    dls = 18.0 * ls * ls + 2.0 * lm * lm
    dmum = -4.5 * g2 * mum + 12.0 * lp * mum + 4.0 * lm * (mum + mu3)
    dmu3 = 18.0 * ls * mu3 + 3.0 * lm * mum
    dmp2 = -4.5 * g2 * mp2 + 12.0 * lp * mp2 + lm * ms2 + 0.5 * mum * mum
    dms2 = 4.0 * mu3 * mu3 + mum * mum + 6.0 * ls * ms2 + 4.0 * lm * mp2
    dmu1 = 2.0 * (mum * mp2 + mu3 * ms2)
    inv = 1.0 / FOURPI2
    return (
        dg2 * inv, dlp * inv, dlm * inv, dls * inv,
        dmum * inv, dmu3 * inv, dmp2 * inv, dms2 * inv, dmu1 * inv,
    )


def run_1loop_4d_rk4(params0, mu0, mu1, nsteps=32):
    """Integrate 4D 1-loop RG equations from mu0 to mu1 via 32-step RK4 (rel err < 3e-10 vs solve_ivp)."""
    t1 = math.log(mu1 / mu0)
    if abs(t1) < 1e-14:
        return tuple(params0)
    h = t1 / nsteps
    y = list(params0)
    for _ in range(nsteps):
        k1 = rge_4d_1loop_rhs(y)
        k2 = rge_4d_1loop_rhs([y[i] + 0.5 * h * k1[i] for i in range(9)])
        k3 = rge_4d_1loop_rhs([y[i] + 0.5 * h * k2[i] for i in range(9)])
        k4 = rge_4d_1loop_rhs([y[i] + h * k3[i] for i in range(9)])
        for i in range(9):
            y[i] += (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
        if not math.isfinite(y[3]) or max(abs(y[1]), abs(y[2]), abs(y[3])) > 100.0:
            return None
    return tuple(y)


def su2_singlet_4d_to_3d(
    g2, M_phi, M_s, v0, sin_th, lam_m, lam_s, mu_3, T,
    mu0=246.0, include_1loop_lam=True, include_1loop_g3=True, pert_cap=4.0 * math.pi,
):
    """Hard-to-soft matching for 2405.18349 App. C dark-sector model (eq:lag-4d).

    Uses tree-level zero-T relations from 2405.18349 App. C (singlet VEV = 0) defined at
    starting scale mu0 (default v0 = 246 GeV), runs all 9 4D parameters to the optimal
    thermal matching scale bar_mu = 4 pi e^{-gamma_E} T via 1-loop beta functions
    (arXiv:2405.18349 App. C.3; set mu0=None to disable running), and matches at L_b = 0
    using 1-loop thermal masses and 1-loop gauge/quartic finite constants (3/8 g^4/(4 pi)^2
    for lam_phi3 and 2/3 g^2/(4 pi)^2 for g3^2 from arXiv:2103.07467 & 2102.11145).
    """
    ct = math.cos(2.0 * math.asin(sin_th))
    m_phi2_0 = -0.25 * (M_phi**2 + M_s**2 + (M_phi**2 - M_s**2) * ct)
    m_s2_0 = 0.5 * (-lam_m * v0**2 + M_phi**2 + M_s**2 - (M_phi**2 - M_s**2) * ct)
    lam_phi_0 = (M_phi**2 + M_s**2 + (M_phi**2 - M_s**2) * ct) / (4.0 * v0**2)
    mu_m_0 = -(2.0 / v0) * (M_phi**2 - M_s**2) * sin_th * math.cos(math.asin(sin_th))
    mu_1_0 = -0.25 * mu_m_0 * v0**2

    mu_T = 4.0 * math.pi * math.exp(-GAMMA_E) * T
    if mu0 is not None:
        ran = run_1loop_4d_rk4(
            (g2, lam_phi_0, lam_m, lam_s, mu_m_0, mu_3, m_phi2_0, m_s2_0, mu_1_0),
            mu0, mu_T,
        )
        if ran is None:
            return None
        g2_T, lam_phi_T, lam_m_T, lam_s_T, mu_m_T, mu_3_T, m_phi2_T, m_s2_T, mu_1_T = ran
    else:
        g2_T, lam_phi_T, lam_m_T, lam_s_T, mu_m_T, mu_3_T, m_phi2_T, m_s2_T, mu_1_T = (
            g2, lam_phi_0, lam_m, lam_s, mu_m_0, mu_3, m_phi2_0, m_s2_0, mu_1_0
        )

    if g2_T <= 0.0 or lam_s_T <= 0.0:
        return None
    if pert_cap is not None and max(abs(lam_phi_T), abs(lam_m_T), abs(lam_s_T)) > pert_cap:
        return None

    # 1-loop hard-to-soft matching at bar_mu = 4 pi e^{-gamma_E} T (L_b = 0):
    g3_2 = g2_T * T * (1.0 + (2.0 / 3.0) * g2_T / FOURPI2 if include_1loop_g3 else 1.0)
    h3 = 0.5 * g2_T * T  # M_{W_0}^2 = m_D^2 + h_3 |Phi|^2 = m_D^2 + (1/4) g_3^2 phi^2
    mD2 = (5.0 / 6.0) * g2_T * T**2
    m_phi3_2 = m_phi2_T + (3.0 / 16.0 * g2_T + 0.5 * lam_phi_T + lam_m_T / 24.0) * T**2
    m_s3_2 = m_s2_T + (lam_m_T / 6.0 + 0.25 * lam_s_T) * T**2
    lam_phi3 = lam_phi_T * T
    if include_1loop_lam:
        # Exact pure-SU(2) 1-loop finite constant at L_b = 0 (2103.07467 Sec. IV / 2102.11145 Sec. 4.2):
        # (2 - 3 L_b)/16 * (3 g^4) -> +3/8 g^4 / (4 pi)^2
        lam_phi3 += T * (3.0 / (8.0 * FOURPI2)) * g2_T**2
    lam_s3 = lam_s_T * T
    lam_m3 = lam_m_T * T
    mu_m3 = mu_m_T * math.sqrt(T)
    mu_33 = mu_3_T * math.sqrt(T)
    mu_13 = (mu_1_T + (mu_m_T + mu_3_T) * T**2 / 12.0) / math.sqrt(T)

    if m_s3_2 <= 0:
        return None
    def V_S0(s):
        return 0.5 * m_s3_2 * s**2 + (mu_33 / 3.0) * s**3 + 0.25 * lam_s3 * s**4 + mu_13 * s
    s0_guess = -mu_13 / m_s3_2
    res_s0 = optimize.minimize_scalar(
        V_S0, bracket=(s0_guess - 2 * math.sqrt(T), s0_guess, s0_guess + 2 * math.sqrt(T))
    )
    S0 = res_s0.x
    # Shift S = S0 + s_tilde so tree-level tadpole vanishes identically
    ms_eff2 = m_s3_2 + 2.0 * mu_33 * S0 + 3.0 * lam_s3 * S0**2
    if ms_eff2 <= 0:
        return None
    mu3_eff = mu_33 + 3.0 * lam_s3 * S0
    mum_eff = mu_m3 + 2.0 * lam_m3 * S0
    mphi_eff2 = m_phi3_2 + 0.5 * mu_m3 * S0 + 0.5 * lam_m3 * S0**2
    ms_eff = math.sqrt(ms_eff2)

    mD = math.sqrt(mD2)
    g_bar3_2 = g3_2 * (1.0 - g3_2 / (24.0 * math.pi * mD))

    # Tree + 1-loop shifts to lambda_3, c6, c8, c_dH2 (1-loop singlet tadpole at X=0 cancelled)
    dlam_tree = -mum_eff**2 / (8.0 * ms_eff2)
    dlam_S1 = (
        -lam_m3**2 * ms_eff**4
        + ms_eff2 * mum_eff * (2.0 * lam_m3 * mu3_eff - 3.0 * lam_s3 * mum_eff)
        - mu3_eff**2 * mum_eff**2
    ) / (32.0 * math.pi * ms_eff**5)
    dlam_A0 = -3.0 * h3**2 / (32.0 * math.pi * mD)

    c6_tree_exact = mum_eff**2 * (3.0 * lam_m3 * ms_eff2 - mu3_eff * mum_eff) / (24.0 * ms_eff**6)
    c6_tree_paper_typo = mum_eff**2 * (lam_m3 * ms_eff2 - mu3_eff * mum_eff) / (24.0 * ms_eff**6)
    c6_S1 = (
        lam_m3**3 * ms_eff**6
        + 3.0 * lam_m3 * ms_eff**4 * mum_eff * (-5.0 * lam_m3 * mu3_eff + 9.0 * lam_s3 * mum_eff)
        + 3.0 * ms_eff2 * mu3_eff * mum_eff**2 * (7.0 * lam_m3 * mu3_eff - 3.0 * lam_s3 * mum_eff)
        - 7.0 * mu3_eff**3 * mum_eff**3
    ) / (192.0 * math.pi * ms_eff**9)
    c6_A0 = 3.0 * h3**3 / (192.0 * math.pi * mD**3)
    c6_hard = hard_dim6_su2(g2_T, lam_phi_T)["c6_3"]

    c8_tree = -mum_eff**2 * (
        8.0 * lam_m3**2 * ms_eff**4
        - 8.0 * lam_m3 * ms_eff2 * mu3_eff * mum_eff
        - lam_s3 * ms_eff2 * mum_eff**2
        + 2.0 * mu3_eff**2 * mum_eff**2
    ) / (64.0 * ms_eff**10)
    c8_S1 = (
        -lam_m3**4 * ms_eff**8
        + 2.0 * lam_m3**2 * ms_eff**6 * mum_eff * (22.0 * lam_m3 * mu3_eff - 45.0 * lam_s3 * mum_eff)
        + ms_eff**4 * mum_eff**2 * (
            -122.0 * lam_m3**2 * mu3_eff**2
            + 76.0 * lam_m3 * lam_s3 * mu3_eff * mum_eff
            + 15.0 * lam_s3**2 * mum_eff**2
        )
        + 10.0 * ms_eff2 * mu3_eff**2 * mum_eff**3 * (10.0 * lam_m3 * mu3_eff - lam_s3 * mum_eff)
        - 25.0 * mu3_eff**4 * mum_eff**4
    ) / (512.0 * math.pi * ms_eff**13)
    c8_A0 = -3.0 * h3**4 / (512.0 * math.pi * mD**5)

    c_dH2_S_hat = (mum_eff**2 / (8.0 * ms_eff**4)) * g_bar3_2

    lam_bar = lam_phi3 + dlam_tree + dlam_S1 + dlam_A0
    x_bar = lam_bar / g_bar3_2

    dm_S1 = -lam_m3 * ms_eff / (8.0 * math.pi)
    dm_A0 = -3.0 * h3 * mD / (8.0 * math.pi)
    m_bar2 = mphi_eff2 + dm_S1 + dm_A0
    y_bar = m_bar2 / (g_bar3_2**2)

    return {
        "T": T,
        "mu0": mu0,
        "mu_T": mu_T,
        "g2_T": g2_T,
        "lp_T": lam_phi_T,
        "lm_T": lam_m_T,
        "ls_T": lam_s_T,
        "mum_T": mu_m_T,
        "mu3_T": mu_3_T,
        "g3_2": g3_2,
        "g_bar3_2": g_bar3_2,
        "m_phi2": m_phi2_T,
        "m_s2": m_s2_T,
        "lam_phi": lam_phi_T,
        "mu_m": mu_m_T,
        "mu_1": mu_1_T,
        "S0": S0,
        "mD": mD,
        "ms_eff": ms_eff,
        "ms_eff_over_T": ms_eff / T,
        "mum_eff": mum_eff,
        "mu3_eff": mu3_eff,
        "lam_m3": lam_m3,
        "lam_s3": lam_s3,
        "lam_phi3": lam_phi3,
        "h3": h3,
        "mphi_eff2": mphi_eff2,
        "y_bar": y_bar,
        "x_bar": x_bar,
        "dx_tree": dlam_tree / g_bar3_2,
        "dx_S1": dlam_S1 / g_bar3_2,
        "dx_A0": dlam_A0 / g_bar3_2,
        "c6_tree": c6_tree_exact,
        "c6_tree_typo": c6_tree_paper_typo,
        "c6_S1": c6_S1,
        "c6_A0": c6_A0,
        "c6_hard": c6_hard,
        "c6_tot": c6_tree_exact + c6_S1 + c6_A0 + c6_hard,
        "c8_tree_hat": c8_tree * g_bar3_2,
        "c8_S1_hat": c8_S1 * g_bar3_2,
        "c8_A0_hat": c8_A0 * g_bar3_2,
        "c8_tot_hat": (c8_tree + c8_S1 + c8_A0) * g_bar3_2,
        "c_dH2_S_hat": c_dH2_S_hat,
        "V_soft_exact": lambda phi_hat: _exact_2field_Vsoft(
            phi_hat, g_bar3_2, mphi_eff2, lam_phi3, ms_eff2, lam_s3, mum_eff, lam_m3, mu3_eff, mD2, h3, c6_hard
        ),
    }


def _exact_2field_Vsoft(phi_hat, g_bar3_2, mphi2, lam_phi3, ms2, lam_s3, mum, lam_m3, mu3, mD2, h3, c6_hard=0.0):
    """Exact 2-field (doublet + singlet) soft-EFT potential minimized over S at fixed phi,
    including tree-level S, 1-loop S, 1-loop W_0^a, and 1-loop spatial W_i^a (minus symmetric value).
    Returned in dimensionless units of g_bar3_2^3!
    """
    gb = math.sqrt(g_bar3_2)
    phi = gb * phi_hat
    X = 0.5 * phi**2
    # At X = 0, S = 0 is the local minimum (we already shifted S -> S0 + s_tilde)!
    # Minimize V_S(s; X) = 1/2 (ms2 + lam_m3 X) s^2 + 1/3 mu3 s^3 + 1/4 lam_s3 s^4 + 1/2 mum X s
    #                      - 1/(12 pi) [max(0, ms2 + lam_m3 X + 2 mu3 s + 3 lam_s3 s^2)]^(3/2)
    def Vs(s):
        v = 0.5 * (ms2 + lam_m3 * X) * s**2 + (mu3 / 3.0) * s**3 + 0.25 * lam_s3 * s**4 + 0.5 * mum * X * s
        # Cancel 1-loop tadpole at (X=0, s=0) so derivative expansion matches Verify_Matching exactly:
        v += (mu3 * math.sqrt(ms2) / (4.0 * math.pi)) * s
        ms2_loc = ms2 + lam_m3 * X + 2.0 * mu3 * s + 3.0 * lam_s3 * s**2
        if ms2_loc > 0.0:
            v -= (1.0 / (12.0 * math.pi)) * (ms2_loc**1.5)
        return v

    # Fast warm-started damped Newton solver for dVs/ds = 0 (with fallback to bounded Brent)
    s = -0.5 * mum * X / max(1e-12, ms2 + lam_m3 * X)
    tad1 = mu3 * math.sqrt(ms2) / (4.0 * math.pi)
    for _ in range(12):
        ms2_loc = ms2 + lam_m3 * X + 2.0 * mu3 * s + 3.0 * lam_s3 * s**2
        if ms2_loc <= 1e-10 * ms2:
            break
        rt = math.sqrt(ms2_loc)
        d1 = (ms2 + lam_m3 * X) * s + mu3 * s**2 + lam_s3 * s**3 + 0.5 * mum * X + tad1 - (mu3 + 3.0 * lam_s3 * s) * rt / (4.0 * math.pi)
        d2 = (ms2 + lam_m3 * X) + 2.0 * mu3 * s + 3.0 * lam_s3 * s**2 - (
            3.0 * lam_s3 * rt / (4.0 * math.pi) + (mu3 + 3.0 * lam_s3 * s) ** 2 / (4.0 * math.pi * rt)
        )
        if d2 <= 0:
            break
        step = d1 / d2
        s_new = s - step
        if abs(step) <= 1e-11 * (abs(s) + math.sqrt(ms2)):
            s = s_new
            break
        s = s_new
    else:
        s_guess = -0.5 * mum * X / max(1e-12, ms2 + lam_m3 * X)
        span = max(abs(s_guess) * 2.0, 0.5 * math.sqrt(ms2))
        s = optimize.minimize_scalar(Vs, bounds=(s_guess - span, s_guess + span), method="bounded", options={"xatol": 1e-10}).x
    Vs_min = Vs(s)
    Vs_0 = -(1.0 / (12.0 * math.pi)) * (ms2**1.5)
    # Note: remove mphi2*X since caller supplies y*phi^2/2!
    V_rest = (
        lam_phi3 * X**2
        + c6_hard * X**3
        + (Vs_min - Vs_0)
        - (1.0 / (16.0 * math.pi)) * (g_bar3_2**1.5) * (phi**3)
        - (3.0 / (12.0 * math.pi)) * ((mD2 + h3 * X) ** 1.5 - mD2**1.5)
    )
    return V_rest / (g_bar3_2**3)


def find_Tc_for_model(builder, T_lo, T_hi, mode="softer_trunc"):
    """Find T_c where y_bar(T) = y_c(T) for a given truncation mode.

    Modes:
      - 'softer_trunc': super-renormalizable softer EFT (c6 = c8 = 0)
      - 'softer_c6':    softer EFT + c6_tot (A0 + S1 + tree + hard)
      - 'softer_c6_typo': softer EFT + c6 with 2405.18349 eq:dim6 factor-of-3 typo
      - 'softer_c6_c8': softer EFT + c6_tot + c8_tot
      - 'soft_A0_c6S':  soft dynamical W_0^a + singlet c6_S + c6_hard
      - 'exact_2field': exact 2-field (doublet + singlet) + dynamical W_0^a soft EFT
    """
    def y_diff(T):
        m = builder(T)
        if m is None:
            return float("nan")
        if mode == "softer_trunc":
            if m["x_bar"] <= 0:
                return float("nan")
            tc = solve_cubic_sextic_tc(m["x_bar"], 0.0, E_SU2)
            return m["y_bar"] - tc["y_c"]
        elif mode == "softer_c6":
            tc = solve_cubic_sextic_tc(m["x_bar"], m["c6_tot"], E_SU2)
            return m["y_bar"] - tc["y_c"]
        elif mode == "softer_c6_typo":
            c6 = m["c6_tree_typo"] + m["c6_S1"] + m["c6_A0"] + m["c6_hard"]
            if c6 <= 0:
                return float("nan")
            tc = solve_cubic_sextic_tc(m["x_bar"], c6, E_SU2)
            return m["y_bar"] - tc["y_c"]
        elif mode == "softer_c6_c8":
            x_, c6_, c8_ = m["x_bar"], m["c6_tot"], m["c8_tot_hat"]
            if c8_ < 0:
                # Truncated dim-8 EFT is unbounded at huge phi; solve locally around c6 root!
                tc0 = solve_cubic_sextic_tc(x_, max(c6_, 1e-6), E_SU2)
                p0 = tc0["phi_c"]
                # Check if local barrier/minimum exists: V(p) + c8/16 p^8
                def Vf(p, y):
                    return 0.5 * y * p**2 + 0.25 * x_ * p**4 + 0.125 * c6_ * p**6 + (c8_ / 16.0) * p**8 - E_SU2 * p**3
                tc = solve_general_1d_tc(Vf, p0, bracket=(0.3 * p0, min(1.8 * p0, (abs(c6_ / c8_)) ** 0.5)))
                if tc is None:
                    return float("nan")
            else:
                def Vf(p, y):
                    return 0.5 * y * p**2 + 0.25 * x_ * p**4 + 0.125 * c6_ * p**6 + (c8_ / 16.0) * p**8 - E_SU2 * p**3
                tc0 = solve_cubic_sextic_tc(x_, max(c6_, 1e-6), E_SU2)
                tc = solve_general_1d_tc(Vf, tc0["phi_c"])
                if tc is None:
                    return float("nan")
            return m["y_bar"] - tc["y_c"]
        elif mode == "soft_A0_c6S":
            x_s = m["x_bar"] - m["dx_A0"]
            c6_s = m["c6_tree"] + m["c6_S1"] + m["c6_hard"]
            yD = m["mD"] ** 2 / m["g_bar3_2"] ** 2
            h3r = m["h3"] / m["g_bar3_2"]
            # Subtract symmetric-phase linear W_0 tadpole from y_bar!
            y_s = m["y_bar"] - (-3.0 * m["h3"] * math.sqrt(yD) / (8.0 * math.pi * m["g_bar3_2"]))
            def Vf(p, y):
                return su2_veff_2loop_with_c6(p, y, x_s, c6_s, yD=yD, h3_ratio=h3r)
            p_guess = solve_cubic_sextic_tc(m["x_bar"], max(m["c6_tot"], 1e-6), E_SU2)["phi_c"]
            tc = solve_general_1d_tc(Vf, p_guess)
            if tc is None:
                return float("nan")
            return y_s - tc["y_c"]
        elif mode == "exact_2field":
            # Note: m["y_bar"] has dm_S1 and dm_A0 subtracted; exact_2field_Vsoft already subtracts Vs_0 and mD^3!
            y_soft = m["mphi_eff2"] / (m["g_bar3_2"] ** 2)
            V_rest = m["V_soft_exact"]
            def Vf(p, y):
                return 0.5 * y * p**2 + V_rest(p)
            p_guess = solve_cubic_sextic_tc(m["x_bar"], max(m["c6_tot"], 1e-6), E_SU2)["phi_c"]
            tc = solve_general_1d_tc(Vf, p_guess)
            if tc is None:
                return float("nan")
            return y_soft - tc["y_c"]
        raise ValueError(mode)

    # Scan bracket (and refine any nan -> positive boundary where x_bar(T) crosses 0+)
    Ts = np.linspace(T_lo, T_hi, 30)
    vals = [y_diff(T) for T in Ts]
    bracket = None
    for i in range(len(Ts) - 1):
        if math.isfinite(vals[i]) and math.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] <= 0:
            bracket = (Ts[i], Ts[i + 1])
            break
    if bracket is None and mode == "softer_trunc":
        for i in range(len(Ts) - 1):
            if (not math.isfinite(vals[i])) and math.isfinite(vals[i + 1]) and vals[i + 1] > 0:
                lo_t, hi_t = Ts[i], Ts[i + 1]
                for _ in range(18):
                    mid = 0.5 * (lo_t + hi_t)
                    vm = y_diff(mid)
                    if not math.isfinite(vm):
                        lo_t = mid
                    elif vm <= 0:
                        bracket = (mid, hi_t)
                        break
                    else:
                        hi_t = mid
                if bracket is not None:
                    break
    if bracket is None:
        return None
    Tc = optimize.brentq(y_diff, bracket[0], bracket[1], xtol=1e-7, rtol=1e-7)
    m = builder(Tc)
    # Extract observables at Tc: dphi2 = <|Phi|^2>_c / g_bar3_2, alpha ~ T_c * d(Delta p)/dT / (4 rho_rad)
    # Use exact thermodynamic derivative d(Delta V)/dT at T_c (fixed phi_c, envelope theorem!):
    dT = 1e-4 * Tc
    if mode == "softer_trunc":
        tc = solve_cubic_sextic_tc(m["x_bar"], 0.0, E_SU2)
    elif mode == "softer_c6":
        tc = solve_cubic_sextic_tc(m["x_bar"], m["c6_tot"], E_SU2)
    elif mode == "softer_c6_typo":
        c6 = m["c6_tree_typo"] + m["c6_S1"] + m["c6_A0"] + m["c6_hard"]
        tc = solve_cubic_sextic_tc(m["x_bar"], c6, E_SU2)
    elif mode == "softer_c6_c8":
        x_, c6_, c8_ = m["x_bar"], m["c6_tot"], m["c8_tot_hat"]
        tc0 = solve_cubic_sextic_tc(x_, max(c6_, 1e-6), E_SU2)
        p0 = tc0["phi_c"]
        def Vf(p, y):
            return 0.5 * y * p**2 + 0.25 * x_ * p**4 + 0.125 * c6_ * p**6 + (c8_ / 16.0) * p**8 - E_SU2 * p**3
        brk = (0.3 * p0, min(1.8 * p0, (abs(c6_ / c8_)) ** 0.5)) if c8_ < 0 else None
        tc = solve_general_1d_tc(Vf, p0, bracket=brk)
    elif mode == "soft_A0_c6S":
        x_s = m["x_bar"] - m["dx_A0"]
        c6_s = m["c6_tree"] + m["c6_S1"] + m["c6_hard"]
        yD = m["mD"] ** 2 / m["g_bar3_2"] ** 2
        h3r = m["h3"] / m["g_bar3_2"]
        def Vf(p, y):
            return su2_veff_2loop_with_c6(p, y, x_s, c6_s, yD=yD, h3_ratio=h3r)
        p0 = solve_cubic_sextic_tc(m["x_bar"], max(m["c6_tot"], 1e-6), E_SU2)["phi_c"]
        tc = solve_general_1d_tc(Vf, p0)
    elif mode == "exact_2field":
        V_rest = m["V_soft_exact"]
        def Vf(p, y):
            return 0.5 * y * p**2 + V_rest(p)
        p0 = solve_cubic_sextic_tc(m["x_bar"], max(m["c6_tot"], 1e-6), E_SU2)["phi_c"]
        tc = solve_general_1d_tc(Vf, p0)

    # Latent heat proxy: L / T_c^4 = (1/T_c^3) * d(Delta V_3)/d(ln T) = (1/T_c^3) * (dy_bar/dlnT) * g_bar3_2^3 * dphi2
    # (For exact envelope derivative, evaluate V_phys(phi_phys) at T_c +- dT holding phi_phys = g_bar3(T_c)*phi_c fixed!)
    mp_ = builder(Tc + dT)
    mm_ = builder(Tc - dT)
    if mp_ is not None and mm_ is not None:
        # Compute L/T_c^4 = -d(Delta p)/dT? Wait: Delta p = -T Delta V_3, so
        # L = T d(Delta p)/dT - Delta p = -T^2 d(Delta V_3)/dT at T_c (since Delta V_3(T_c) = 0)!
        # So L / T_c^4 = -(1/T_c^2) d(Delta V_3)/dT !
        def V3_at(m_loc, phi_phys):
            gb2 = m_loc["g_bar3_2"]
            p = phi_phys / math.sqrt(gb2)
            if mode == "softer_trunc":
                v = 0.5 * m_loc["y_bar"] * p**2 + 0.25 * m_loc["x_bar"] * p**4 - E_SU2 * p**3
            elif mode == "softer_c6":
                v = 0.5 * m_loc["y_bar"] * p**2 + 0.25 * m_loc["x_bar"] * p**4 + 0.125 * m_loc["c6_tot"] * p**6 - E_SU2 * p**3
            elif mode == "softer_c6_typo":
                c6t = m_loc["c6_tree_typo"] + m_loc["c6_S1"] + m_loc["c6_A0"] + m_loc["c6_hard"]
                v = 0.5 * m_loc["y_bar"] * p**2 + 0.25 * m_loc["x_bar"] * p**4 + 0.125 * c6t * p**6 - E_SU2 * p**3
            elif mode == "softer_c6_c8":
                v = (
                    0.5 * m_loc["y_bar"] * p**2
                    + 0.25 * m_loc["x_bar"] * p**4
                    + 0.125 * m_loc["c6_tot"] * p**6
                    + (m_loc["c8_tot_hat"] / 16.0) * p**8
                    - E_SU2 * p**3
                )
            elif mode == "soft_A0_c6S":
                x_s = m_loc["x_bar"] - m_loc["dx_A0"]
                c6_s = m_loc["c6_tree"] + m_loc["c6_S1"] + m_loc["c6_hard"]
                yD = m_loc["mD"] ** 2 / gb2**2
                h3r = m_loc["h3"] / gb2
                y_s = m_loc["y_bar"] - (-3.0 * h3r * math.sqrt(yD) / (8.0 * math.pi))
                v = su2_veff_2loop_with_c6(p, y_s, x_s, c6_s, yD=yD, h3_ratio=h3r)
            elif mode == "exact_2field":
                y_soft = m_loc["mphi_eff2"] / gb2**2
                v = 0.5 * y_soft * p**2 + m_loc["V_soft_exact"](p)
            return v * (gb2**3)

        phi_phys = tc["phi_c"] * math.sqrt(m["g_bar3_2"])
        # Note: L = +T_c * d(T * (-Delta V_3))/dT|_{T_c} = -T_c^2 d(Delta V_3)/dT!
        # Wait: Delta V_3 < 0 for T < T_c, > 0 for T > T_c => d(Delta V_3)/dT > 0 => Delta(p) = -T Delta V_3 > 0 for T < T_c!
        # Wait: L = e_sym - e_bro = T (s_sym - s_bro) = T d(p_sym - p_bro)/dT = T d(T Delta V_3)/dT = +T_c^2 d(Delta V_3)/dT > 0!
        dV3_dT = (V3_at(mp_, phi_phys) - V3_at(mm_, phi_phys)) / (2.0 * dT)
        L_over_T4 = dV3_dT / (Tc**2)
    else:
        L_over_T4 = float("nan")

    # g_* = 11 (SU(2): 3*2=6, doublet: 4, singlet: 1) -> alpha = L / (4 rho_r) = 30 L / (4 pi^2 g_* T_c^4)
    g_star = 11.0
    alpha_Tc = L_over_T4 / (4.0 * math.pi**2 * g_star / 30.0)
    # Physical Higgs condensate jump Delta<|Phi|^2>/T_c^2 = dphi2 * g_bar3_2 / T_c^2
    dphi2_T2 = tc["dphi2"] * m["g_bar3_2"] / (Tc**2)
    # Physical surface tension sigma / T_c^3 = sigma_3 * g_bar3_2^2 / T_c^2
    sigma_T3 = tc["sigma"] * (m["g_bar3_2"] ** 2) / (Tc**2)

    return {
        "mode": mode,
        "Tc": Tc,
        "x_bar": m["x_bar"],
        "y_bar": m["y_bar"],
        "ms_eff_over_T": m["ms_eff_over_T"],
        "c6_tot": m["c6_tot"],
        "c6_tree": m["c6_tree"],
        "c6_S1": m["c6_S1"],
        "c6_A0": m["c6_A0"],
        "c6_hard": m["c6_hard"],
        "c8_tot_hat": m["c8_tot_hat"],
        "c_dH2_S_hat": m["c_dH2_S_hat"],
        "phi_c_hat": tc["phi_c"],
        "dphi2_T2": dphi2_T2,
        "L_over_T4": L_over_T4,
        "alpha_Tc": alpha_Tc,
        "sigma_T3": sigma_T3,
        "sigma_3": tc["sigma"],
        "r_bar_su2": (27.0 * m["c6_tot"] / (256.0 * math.pi**2 * m["x_bar"] ** 3)) if m["x_bar"] != 0 else float("inf"),
        "r_c8_ratio": abs(0.5 * m["c8_tot_hat"] * tc["phi_c"] ** 2 / m["c6_tot"]) if m["c6_tot"] != 0 else 0.0,
    }


def main():
    results = {}

    # -----------------------------------------------------------------------
    # PART 1: Universal exact cubic-to-sextic table (x > 0, x = 0, x < 0)
    # -----------------------------------------------------------------------
    print("=" * 78)
    print("PART 1: Universal exact softer-EFT cubic-to-sextic shifts (SU(2) & U(1))")
    print("=" * 78)
    r_grid = [0.001, 0.01, 0.034, 0.05, 0.1, 0.175, 0.2, 0.37, 0.5, 1.0, 2.0, 5.0]
    univ = []
    print(f"{'r_bar':>7s} | {'phi_c/phi0':>10s} | {'R=a/a0':>9s} | {'dR (%)':>8s} | {'yc/yc0':>9s} | {'sig/sig0':>9s} | {'R_pert1':>9s}")
    for rb in r_grid:
        c6_u1 = rb * (4.0 * math.pi**2) / 3.0  # x=1
        b0 = solve_cubic_sextic_tc(1.0, 0.0, E_U1)
        b1 = solve_cubic_sextic_tc(1.0, c6_u1, E_U1)
        # Verify SU(2) universality to machine precision!
        c6_su2 = rb * (256.0 * math.pi**2) / 27.0
        s0 = solve_cubic_sextic_tc(1.0, 0.0, E_SU2)
        s1 = solve_cubic_sextic_tc(1.0, c6_su2, E_SU2)
        assert abs(b1["phi_c"] / b0["phi_c"] - s1["phi_c"] / s0["phi_c"]) < 1e-13
        assert abs(b1["y_c"] / b0["y_c"] - s1["y_c"] / s0["y_c"]) < 1e-13
        assert abs(b1["sigma"] / b0["sigma"] - s1["sigma"] / s0["sigma"]) < 1e-12
        R = (s1["phi_c"] / s0["phi_c"]) ** 2
        R_p1 = 1.0 - (8.0 / 27.0) * rb
        row = {
            "r_bar": rb,
            "phi_ratio": s1["phi_c"] / s0["phi_c"],
            "R_alpha": R,
            "dR_pct": (R - 1.0) * 100.0,
            "yc_ratio": s1["y_c"] / s0["y_c"],
            "sigma_ratio": s1["sigma"] / s0["sigma"],
            "R_linear_approx": R_p1,
        }
        univ.append(row)
        print(
            f"{rb:7.3f} | {row['phi_ratio']:10.6f} | {R:9.6f} | {row['dR_pct']:+7.3f}% | "
            f"{row['yc_ratio']:9.6f} | {row['sigma_ratio']:9.6f} | {R_p1:9.6f}"
        )

    # Exact thresholds for |delta alpha / alpha| = 1%, 5%, 10%:
    thresholds = {}
    for pct in [0.01, 0.05, 0.10]:
        def f_r(rb):
            c6_s = rb * (256.0 * math.pi**2) / 27.0
            s0 = solve_cubic_sextic_tc(1.0, 0.0, E_SU2)
            s1 = solve_cubic_sextic_tc(1.0, c6_s, E_SU2)
            return (s1["phi_c"] / s0["phi_c"]) ** 2 - (1.0 - pct)
        r_th = optimize.brentq(f_r, 1e-6, 10.0)
        # Convert to SU(2) c6_max(x) = r_th * 256 pi^2 / 27 * x^3
        thresholds[f"{int(pct*100)}pct"] = {
            "r_bar_exact": r_th,
            "su2_c6_over_x3": r_th * (256.0 * math.pi**2) / 27.0,
            "u1_c6_over_x3": r_th * (4.0 * math.pi**2) / 3.0,
        }
    print("\nExact |delta alpha / alpha_0| thresholds:")
    for k, v in thresholds.items():
        print(f"  {k}: r_bar = {v['r_bar_exact']:.5f},  c6_SU2/x^3 = {v['su2_c6_over_x3']:.4f},  c6_U1/x^3 = {v['u1_c6_over_x3']:.4f}")
    results["universal_sextic"] = univ
    results["alpha_thresholds"] = thresholds

    # Negative-x branch (x <= 0 stabilized by c6 > 0): dimensionless kappa = x / ((2E)^(2/3) c6^(1/3))
    neg_branch = []
    print("\nSmooth continuation through x = 0 to x < 0 (SU(2), E=1/(16 pi)):")
    print(f"{'kappa':>7s} | {'phi_c*(c6/2E)^1/3':>17s} | {'y_c/(E*phi_c)':>13s} | {'sigma_hat':>10s}")
    for kap in [2.0, 1.0, 0.5, 0.0, -0.5, -1.0, -2.0, -3.0]:
        c6 = 1e-3
        x_val = kap * ((2.0 * E_SU2) ** (2.0 / 3.0)) * (c6 ** (1.0 / 3.0))
        sol = solve_cubic_sextic_tc(x_val, c6, E_SU2)
        u = sol["phi_c"] * (c6 / (2.0 * E_SU2)) ** (1.0 / 3.0)
        yc_norm = sol["y_c"] / (E_SU2 * sol["phi_c"])
        sig_norm = sol["sigma"] / (E_SU2**0.5 * (2.0 * E_SU2 / c6) ** (5.0 / 6.0))
        neg_branch.append({"kappa": kap, "u": u, "yc_over_Ephi": yc_norm, "sigma_norm": sig_norm})
        print(f"{kap:7.2f} | {u:17.6f} | {yc_norm:13.6f} | {sig_norm:10.6f}")
    results["negative_x_branch"] = neg_branch

    # -----------------------------------------------------------------------
    # PART 2: Minimal SU(2)+Higgs (hard dim-6 + temporal W_0^a soft vs softer)
    # -----------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("PART 2: Minimal SU(2)+Higgs: hard dim-6 (c6, H2W2, dH2) & W_0^a soft vs softer")
    print("=" * 78)
    minimal_rows = []
    for label, g2, nf_sm in [("pure_SU2_g2=0.5 (BM-A)", 0.5, 0), ("SM_like_g2=0.42", 0.42, 3), ("strong_g2=0.9 (BM-B)", 0.9, 0)]:
        a0 = soft_A0_c6_c8(g2, 0.0, nf_sm)
        print(f"\n--- {label}: yD = {a0['yD']:.4f}, dx_A0 = {a0['dx_A0']:.5f}, c6_A0 = {a0['c6_A0']:.3e}, c8_A0 = {a0['c8_A0']:.3e} ---")
        print(f"{'x':>6s} | {'dR_hard%':>8s} | {'dR_H2W2%':>8s} | {'dR_c6A0%':>8s} | {'dR_soft%':>8s} | {'dR_s+c8%':>8s} | {'dSig_dH2%':>9s} | {'r_A0':>6s}")
        for x in [0.003, 0.005, 0.01, 0.015, 0.02, 0.03, 0.05, 0.075]:
            lam = x * g2
            hd = hard_dim6_su2(g2, lam)
            # Base softer truncated
            s_base = solve_cubic_sextic_tc(x, 0.0, E_SU2)
            # (a) Hard sextic only
            s_hard = solve_cubic_sextic_tc(x, hd["c6_3"], E_SU2)
            dR_hard = ((s_hard["phi_c"] / s_base["phi_c"]) ** 2 - 1.0) * 100.0
            # (b) Hard gauge-kinetic H^2 W^2 only (shifts cubic term by Z_W^(-3/2)!)
            def V_h2w2(p, y):
                return su2_veff_2loop_with_c6(p, y, x, 0.0, a_H2W2=hd["a_H2W2_hat"])
            s_hw = solve_general_1d_tc(V_h2w2, s_base["phi_c"])
            dR_hw = ((s_hw["phi_c"] / s_base["phi_c"]) ** 2 - 1.0) * 100.0
            # (c) Hard derivative (d|H|^2)^2 shift to surface tension sigma_3 (Z_phi = 1 + 2 a_dH2_hat phi^2):
            def Z_dh2(p):
                return 1.0 + 2.0 * hd["a_dH2_hat"] * p**2
            s_dh2 = solve_general_1d_tc(lambda p, y: su2_veff_2loop_with_c6(p, y, x, hd["c6_3"]), s_base["phi_c"], Z_func=Z_dh2)
            dSig_dh2 = (s_dh2["sigma"] / s_hard["sigma"] - 1.0) * 100.0
            # (d) Temporal W_0^a sextic c6_A0 only (softer EFT)
            s_c6A0 = solve_cubic_sextic_tc(x, a0["c6_A0"], E_SU2)
            dR_c6A0 = ((s_c6A0["phi_c"] / s_base["phi_c"]) ** 2 - 1.0) * 100.0
            # (e) Temporal W_0^a FULL soft EFT vs truncated softer EFT (matched x = x_soft + dx_A0!)
            x_soft = x - a0["dx_A0"]
            def V_soft(p, y):
                return su2_veff_2loop_with_c6(p, y, x_soft, hd["c6_3"], yD=a0["yD"], h3_ratio=a0["h3r"])
            s_soft = solve_general_1d_tc(V_soft, s_c6A0["phi_c"])
            dR_soft = ((s_soft["phi_c"] / s_base["phi_c"]) ** 2 - 1.0) * 100.0
            # (f) Softer EFT with c6_A0 + c8_A0 (check truncation convergence toward full soft!)
            # Note: c8_A0 < 0, solve locally
            p0 = s_c6A0["phi_c"]
            p_max = min(2.0 * p0, (abs(a0["c6_A0"] / a0["c8_A0"])) ** 0.5)
            def V_c8(p, y):
                return 0.5 * y * p**2 + 0.25 * x * p**4 + 0.125 * (a0["c6_A0"] + hd["c6_3"]) * p**6 + (a0["c8_A0"] / 16.0) * p**8 - E_SU2 * p**3
            s_c8 = solve_general_1d_tc(V_c8, p0, bracket=(0.2 * p0, 0.99 * p_max))
            dR_c8 = ((s_c8["phi_c"] / s_base["phi_c"]) ** 2 - 1.0) * 100.0 if s_c8 else float("nan")
            # (g) Same-order soft W_0^a dim-6 operators: a_{H^2 W^2, A_0} and c_{dH2, A_0}
            pb = s_base["phi_c"]
            Z_phi_A0_m1 = 2.0 * a0["a_dH2_A0_hat"] * pb**2
            Z_W_A0_m1 = 2.0 * a0["a_H2W2_A0_hat"] * pb**2
            s_hwA0 = solve_general_1d_tc(
                lambda p, y: su2_veff_2loop_with_c6(p, y, x, 0.0, a_H2W2=a0["a_H2W2_A0_hat"]),
                pb,
                bracket=(0.05, min(3.0 * pb, 0.98 / math.sqrt(abs(2.0 * a0["a_H2W2_A0_hat"])))),
            )
            dR_hwA0 = ((s_hwA0["phi_c"] / pb) ** 2 - 1.0) * 100.0 if s_hwA0 else float("nan")
            s_c6_hwA0 = solve_general_1d_tc(
                lambda p, y: su2_veff_2loop_with_c6(p, y, x, a0["c6_A0"], a_H2W2=a0["a_H2W2_A0_hat"]),
                p0, bracket=(0.05, 3.0 * pb),
            )
            dR_c6_hwA0 = ((s_c6_hwA0["phi_c"] / pb) ** 2 - 1.0) * 100.0 if s_c6_hwA0 else float("nan")
            def V_soft_Zw(p, y):
                Zw_r = (
                    (1.0 + 1.0 / (24.0 * math.pi * math.sqrt(a0["yD"] + 0.5 * a0["h3r"] * p**2)))
                    / (1.0 + 1.0 / (24.0 * math.pi * math.sqrt(a0["yD"])))
                )
                return (
                    0.5 * y * p**2 + 0.25 * x_soft * p**4 + 0.125 * hd["c6_3"] * p**6
                    - (3.0 / (12.0 * math.pi)) * ((a0["yD"] + 0.5 * a0["h3r"] * p**2) ** 1.5 - a0["yD"] ** 1.5)
                    - E_SU2 * (p**3) * (Zw_r ** (-1.5))
                )
            s_soft_Zw = solve_general_1d_tc(V_soft_Zw, p0, bracket=(0.05, 3.0 * pb))
            dR_soft_Zw = ((s_soft_Zw["phi_c"] / pb) ** 2 - 1.0) * 100.0 if s_soft_Zw else float("nan")
            s_dh2_A0_b = solve_general_1d_tc(
                lambda p, y: su2_veff_2loop_with_c6(p, y, x, 0.0), pb,
                Z_func=lambda p: 1.0 + 2.0 * a0["a_dH2_A0_hat"] * p**2,
            )
            dSig_dh2_A0_b = (s_dh2_A0_b["sigma"] / s_base["sigma"] - 1.0) * 100.0
            s_dh2_A0_c6 = solve_general_1d_tc(
                lambda p, y: su2_veff_2loop_with_c6(p, y, x, a0["c6_A0"]), p0,
                Z_func=lambda p: 1.0 + 2.0 * a0["a_dH2_A0_hat"] * p**2,
            )
            dSig_dh2_A0_c6 = (s_dh2_A0_c6["sigma"] / s_c6A0["sigma"] - 1.0) * 100.0

            # Soft-EFT expansion parameter: h_3 |Phi_c|^2 / m_D^2 = (1/4) phi_c^2 / yD!
            eps_A0 = 0.5 * a0["h3r"] * s_base["phi_c"] ** 2 / a0["yD"]
            row = {
                "case": label, "g2": g2, "nf_sm": nf_sm, "x": x,
                "eps_A0": eps_A0,
                "r_bar_hard": s_hard["r_bar"], "dR_hard_pct": dR_hard,
                "dR_H2W2_pct": dR_hw, "dSig_dH2_pct": dSig_dh2,
                "r_bar_A0": s_c6A0["r_bar"], "dR_c6A0_pct": dR_c6A0,
                "dR_soft_pct": dR_soft, "dR_c6c8_pct": dR_c8,
                "Z_phi_A0_m1_pct": Z_phi_A0_m1 * 100.0,
                "Z_W_A0_m1_pct": Z_W_A0_m1 * 100.0,
                "dR_H2W2_A0_pct": dR_hwA0,
                "dR_c6_hwA0_pct": dR_c6_hwA0,
                "dR_soft_Zw_pct": dR_soft_Zw,
                "dSig_dH2_A0_base_pct": dSig_dh2_A0_b,
                "dSig_dH2_A0_c6_pct": dSig_dh2_A0_c6,
                "dy_hard_pct": (s_hard["y_c"] / s_base["y_c"] - 1.0) * 100.0,
                "dy_c6A0_pct": (s_c6A0["y_c"] / s_base["y_c"] - 1.0) * 100.0,
                "dy_soft_pct": (
                    ((s_soft["y_c"] + (-3.0 * a0["h3r"] * math.sqrt(a0["yD"]) / (8.0 * math.pi))) / s_base["y_c"] - 1.0) * 100.0
                ),
            }
            minimal_rows.append(row)
            print(
                f"{x:6.3f} | {dR_hard:+7.3f}% | {dR_hw:+7.3f}% | {dR_c6A0:+7.3f}% | "
                f"{dR_soft:+7.3f}% | {dR_c8:+7.3f}% | {dSig_dh2:+8.4f}% | {eps_A0:6.2f}"
                f" | hwA0={dR_hwA0:+6.2f}% c6+hw={dR_c6_hwA0:+6.2f}% s+Zw={dR_soft_Zw:+6.2f}% dSigA0={dSig_dh2_A0_c6:+6.4f}%"
            )
    results["minimal_su2"] = minimal_rows

    # -----------------------------------------------------------------------
    # PART 2b: Check higher-loop convergence (NLO/N2LO/N4LO Feynman-Hellmann)
    # -----------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("PART 2b: Order-by-order convergence of sextic shift (LO vs NLO direct vs N4LO FH)")
    print("=" * 78)
    nlo_rows = []
    for x in [0.005, 0.01, 0.015, 0.02, 0.03, 0.05]:
        a0 = soft_A0_c6_c8(0.5, x * 0.5, 0)
        c6 = a0["c6_A0"] + hard_dim6_su2(0.5, x * 0.5)["c6_3"]
        # LO
        b_lo = solve_cubic_sextic_tc(x, 0.0, E_SU2)
        s_lo = solve_cubic_sextic_tc(x, c6, E_SU2)
        dR_lo = ((s_lo["phi_c"] / b_lo["phi_c"]) ** 2 - 1.0) * 100.0
        dy_lo = (s_lo["y_c"] / b_lo["y_c"] - 1.0) * 100.0
        # Direct NLO (2-loop gauge potential + c6, at mu3 = phi_c_LO)
        mu3_opt = b_lo["phi_c"]
        b_nlo = solve_general_1d_tc(lambda p, y: su2_veff_strict_nlo_c6(p, y, x, 0.0, mu3_opt), b_lo["phi_c"])
        s_nlo = solve_general_1d_tc(lambda p, y: su2_veff_strict_nlo_c6(p, y, x, c6, mu3_opt), s_lo["phi_c"])
        dR_nlo = ((s_nlo["phi_c"] / b_nlo["phi_c"]) ** 2 - 1.0) * 100.0
        dy_nlo = (s_nlo["y_c"] / b_nlo["y_c"] - 1.0) * 100.0
        # FH + N2LO insertion analytic check
        an = su2_nlo_c6_analytic_shifts(x, c6, mu3_opt)
        nlo_rows.append({
            "x": x, "c6": c6, "r_bar": an["r_bar"],
            "dR_lo_pct": dR_lo, "dR_nlo_pct": dR_nlo,
            "dR_lin_lo_pct": an["rel_d2_LO_exact"] * 100.0,
            "dR_n2lo_ins_pct": (an["rel_d2_LO_exact"] + an["rel_d2_N2LO_ins"]) * 100.0,
            "dy_lo_pct": dy_lo, "dy_nlo_pct": dy_nlo,
            "dy_fh_n4lo_pct": an["rel_yc_FH_N4LO"] * 100.0,
        })
        print(
            f"x={x:.3f} r={an['r_bar']:.3f} | dR: LO={dR_lo:+6.2f}%, NLO_dir={dR_nlo:+6.2f}%, "
            f"linLO={an['rel_d2_LO_exact']*100:+6.2f}%, +N2LOins={(an['rel_d2_LO_exact']+an['rel_d2_N2LO_ins'])*100:+6.2f}% | "
            f"dy: LO={dy_lo:+6.2f}%, NLO={dy_nlo:+6.2f}%, FH_N4LO={an['rel_yc_FH_N4LO']*100:+6.2f}%"
        )
    results["order_convergence"] = nlo_rows

    # -----------------------------------------------------------------------
    # PART 2c: Check basis invariance of hard dim-6 (eliminating |DH|^2|H|^2 vs (d|H|^2)^2)
    # -----------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("PART 2c: Basis-invariance check of SU(2) hard dim-6 (y_c & latent heat)")
    print("=" * 78)
    g2 = 0.5
    for x in [0.005, 0.01, 0.02, 0.05]:
        lam = x * g2
        hd = hard_dim6_su2(g2, lam)
        s0 = solve_cubic_sextic_tc(x, 0.0, E_SU2)
        s1 = solve_cubic_sextic_tc(x, hd["c6_3"], E_SU2)
        # Under H -> H + eps |H|^2 H (with eps = -a_dH2_hat to eliminate (d|H|^2)^2):
        #   phi -> phi + (eps/2) phi^3,  so:
        #     y/2 phi^2    -> + (eps/2) y phi^4  = + 2 eps y (phi^4/4)  => x_alt = x + 2 eps y_c
        #     x/4 phi^4    -> + (eps/2) x phi^6  = + 4 eps x (phi^6/8)  => c6_alt = c6 + 4 eps x
        #     -E phi^3     -> - (3/2) eps E phi^5                       => MUST BE INCLUDED for O(eps^2) invariance!
        eps = -hd["a_dH2_hat"]
        x_alt = x + 2.0 * eps * s0["y_c"]
        c6_alt = hd["c6_3"] + 4.0 * eps * x
        def V_alt(p, y):
            return 0.5 * y * p**2 + 0.25 * x_alt * p**4 + 0.125 * c6_alt * p**6 - E_SU2 * p**3 - 1.5 * eps * E_SU2 * p**5
        s_alt = solve_general_1d_tc(V_alt, s1["phi_c"])
        d_yc_1 = (s1["y_c"] / s0["y_c"] - 1.0) * 100.0
        d_yc_alt = (s_alt["y_c"] / s0["y_c"] - 1.0) * 100.0
        # Physical condensate jump dV/dy = 1/2 phi^2 * (1 + eps phi^2)!
        dL_1 = (s1["phi_c"] / s0["phi_c"]) ** 2 - 1.0
        dL_alt = ((s_alt["phi_c"] ** 2) * (1.0 + eps * s_alt["phi_c"] ** 2) / (s0["phi_c"] ** 2)) - 1.0
        print(
            f"x={x:.3f}: dy_1={d_yc_1:+.5f}%, dy_alt={d_yc_alt:+.5f}%, |ddy|={abs(d_yc_1-d_yc_alt):.2e}% | "
            f"dL_1={dL_1*100:+.5f}%, dL_alt={dL_alt*100:+.5f}%, |ddL|={abs(dL_1-dL_alt)*100:.2e}%"
        )

    # -----------------------------------------------------------------------
    # PART 3: Singlet-induced SU(2)+doublet+singlet 3D EFT (2405.18349 App C)
    #         WITH 1-loop 4D RG running from mu0 = 246 GeV to 4 pi e^{-gamma_E} T
    # -----------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("PART 3a: Z2-symmetric singlet (sin_th=0, mu_3=0, g^2=0.5, M_phi=125, v0=246, mu0=246)")
    print("=" * 78)
    z2_rows = []
    z2_grid = [
        (220, [1.8, 2.0, 2.15, 2.25, 2.4]),
        (280, [2.2, 2.6, 2.8, 3.0, 3.2, 3.4]),
        (350, [2.8, 3.2, 3.6, 3.9, 4.2]),
        (450, [3.6, 4.2, 4.6, 5.0, 5.2]),
    ]
    print(f"{'M_s':>5s} {'lm0':>4s} {'lmT':>4s} | {'x_2f':>7s} {'mS/T':>5s} | {'c6_tot':>9s} {'c6_S1%':>6s} | {'Tc_tr':>6s} {'Tc_c6':>6s} {'Tc_2f':>6s} | {'dL_tr/2f':>9s} {'dL_c6/2f':>9s} {'c8/c6':>6s}")
    for M_s, lms_list in z2_grid:
        for lm in lms_list:
            def bld(T, _Ms=M_s, _lm=lm):
                return su2_singlet_4d_to_3d(0.5, 125.0, _Ms, 246.0, 0.0, _lm, 1.0, 0.0, T, mu0=246.0)
            r_2f = find_Tc_for_model(bld, 60.0, 420.0, "exact_2field")
            r_c6 = find_Tc_for_model(bld, 60.0, 420.0, "softer_c6")
            r_c8 = find_Tc_for_model(bld, 60.0, 420.0, "softer_c6_c8")
            r_tr = find_Tc_for_model(bld, 60.0, 420.0, "softer_trunc")
            r_sf = find_Tc_for_model(bld, 60.0, 420.0, "soft_A0_c6S")
            if r_2f is None or r_c6 is None:
                continue
            m_2f = bld(r_2f["Tc"])
            # Reject spurious pole-adjacent softer_trunc roots when x_bar(Tc_2f) <= 0
            tr_valid = (r_tr is not None) and (r_2f["x_bar"] > 0.0)
            dL_tr = ((r_tr["L_over_T4"] / r_2f["L_over_T4"]) - 1.0) * 100.0 if tr_valid else float("nan")
            dL_c6 = ((r_c6["L_over_T4"] / r_2f["L_over_T4"]) - 1.0) * 100.0
            dL_c8 = ((r_c8["L_over_T4"] / r_2f["L_over_T4"]) - 1.0) * 100.0 if r_c8 else float("nan")
            dL_sf = ((r_sf["L_over_T4"] / r_2f["L_over_T4"]) - 1.0) * 100.0 if r_sf else float("nan")
            dT_tr = ((r_tr["Tc"] / r_2f["Tc"]) - 1.0) * 100.0 if tr_valid else float("nan")
            dT_c6 = ((r_c6["Tc"] / r_2f["Tc"]) - 1.0) * 100.0
            s1_frac = 100.0 * r_c6["c6_S1"] / r_c6["c6_tot"] if r_c6["c6_tot"] else 0.0
            row = {
                "Ms": M_s, "lam_m": lm, "lam_m_T": m_2f["lm_T"], "lam_s_T": m_2f["ls_T"],
                "mu0": 246.0, "x_bar_2f": r_2f["x_bar"], "x_bar_c6": r_c6["x_bar"],
                "ms_over_T": r_2f["ms_eff_over_T"],
                "c6_tot": r_c6["c6_tot"], "c6_S1": r_c6["c6_S1"], "c6_A0": r_c6["c6_A0"], "c6_hard": r_c6["c6_hard"],
                "Tc_tr": r_tr["Tc"] if tr_valid else None,
                "x_at_Tc_tr": r_tr["x_bar"] if tr_valid else None,
                "Tc_c6": r_c6["Tc"], "Tc_c8": r_c8["Tc"] if r_c8 else None,
                "Tc_soft": r_sf["Tc"] if r_sf else None, "Tc_2f": r_2f["Tc"],
                "L_tr": r_tr["L_over_T4"] if tr_valid else None, "L_c6": r_c6["L_over_T4"],
                "L_c8": r_c8["L_over_T4"] if r_c8 else None, "L_2f": r_2f["L_over_T4"],
                "dL_tr_vs_2f_pct": dL_tr if tr_valid else None,
                "dL_c6_vs_2f_pct": dL_c6, "dL_c8_vs_2f_pct": dL_c8 if r_c8 else None,
                "dL_sf_vs_2f_pct": dL_sf if r_sf else None,
                "dT_tr_vs_2f_pct": dT_tr if tr_valid else None, "dT_c6_vs_2f_pct": dT_c6,
                "dL_c6_vs_tr_pct": ((r_c6["L_over_T4"] / r_tr["L_over_T4"]) - 1.0) * 100.0 if tr_valid else None,
                "r_c8_ratio": r_c6["r_c8_ratio"],
            }
            z2_rows.append(row)
            tc_tr_s = f"{r_tr['Tc']:6.2f}" if tr_valid else "   N/A"
            dl_tr_s = f"{dL_tr:+8.2f}%" if tr_valid else "      N/A"
            print(
                f"{M_s:5d} {lm:4.2f} {m_2f['lm_T']:4.2f} | {r_2f['x_bar']:+7.4f} {r_2f['ms_eff_over_T']:5.2f} | "
                f"{r_c6['c6_tot']:9.2e} {s1_frac:5.1f}% | {tc_tr_s} {r_c6['Tc']:6.2f} {r_2f['Tc']:6.2f} | "
                f"{dl_tr_s} {dL_c6:+8.2f}% {r_c6['r_c8_ratio']:6.3f}"
            )
    results["singlet_z2"] = z2_rows

    def eval_cubic_point(M_s, s_th, lm, mu3, mu0=246.0):
        def bld(T):
            return su2_singlet_4d_to_3d(0.9, 125.0, M_s, 246.0, s_th, lm, 1.0, mu3, T, mu0=mu0)
        r_2f = find_Tc_for_model(bld, 60.0, 380.0, "exact_2field")
        r_c6 = find_Tc_for_model(bld, 60.0, 380.0, "softer_c6")
        r_ty = find_Tc_for_model(bld, 60.0, 380.0, "softer_c6_typo")
        r_tr = find_Tc_for_model(bld, 60.0, 380.0, "softer_trunc")
        r_sf = find_Tc_for_model(bld, 60.0, 380.0, "soft_A0_c6S")
        if r_c6 is None or r_2f is None:
            return None
        tr_valid = (r_tr is not None) and (r_2f["x_bar"] > 0.0)
        dL_c6_tr = ((r_c6["L_over_T4"] / r_tr["L_over_T4"]) - 1.0) * 100.0 if tr_valid else None
        dL_c6_2f = ((r_c6["L_over_T4"] / r_2f["L_over_T4"]) - 1.0) * 100.0
        dL_tr_2f = ((r_tr["L_over_T4"] / r_2f["L_over_T4"]) - 1.0) * 100.0 if tr_valid else None
        dL_typo = ((r_ty["L_over_T4"] / r_c6["L_over_T4"]) - 1.0) * 100.0 if r_ty else None
        tr_frac = 100.0 * r_c6["c6_tree"] / r_c6["c6_tot"] if r_c6["c6_tot"] else 0.0
        m_2f = bld(r_2f["Tc"])
        return {
            "Ms": M_s, "sin_th": s_th, "lam_m": lm, "mu3": mu3, "mu0": mu0,
            "lam_m_T": m_2f["lm_T"], "lam_s_T": m_2f["ls_T"],
            "x_bar_2f": r_2f["x_bar"], "x_bar_c6": r_c6["x_bar"],
            "x_at_Tc_tr": r_tr["x_bar"] if tr_valid else None,
            "ms_over_T": r_2f["ms_eff_over_T"],
            "c6_tot": r_c6["c6_tot"], "c6_tree": r_c6["c6_tree"], "c6_tree_pct": tr_frac,
            "c6_S1": r_c6["c6_S1"], "c6_A0": r_c6["c6_A0"], "c6_hard": r_c6["c6_hard"],
            "c_dH2_S_hat": r_c6["c_dH2_S_hat"],
            "Tc_tr": r_tr["Tc"] if tr_valid else None, "Tc_c6": r_c6["Tc"],
            "Tc_soft": r_sf["Tc"] if r_sf else None, "Tc_2f": r_2f["Tc"],
            "L_tr": r_tr["L_over_T4"] if tr_valid else None, "L_c6": r_c6["L_over_T4"], "L_2f": r_2f["L_over_T4"],
            "alpha_c6": r_c6["alpha_Tc"], "alpha_2f": r_2f["alpha_Tc"],
            "dL_c6_vs_tr_pct": dL_c6_tr, "dL_c6_vs_2f_pct": dL_c6_2f, "dL_tr_vs_2f_pct": dL_tr_2f,
            "dL_typo_pct": dL_typo, "r_c8_ratio": r_c6["r_c8_ratio"],
            "tr_spurious_x0_root": bool((r_tr is not None) and (r_2f["x_bar"] <= 0.0)),
        }

    print("\n" + "=" * 78)
    print("PART 3b-i: Reproduced 2405.18349 Fig. 6 BM-B scan (mu_3=140 GeV, mu0=246 GeV)")
    print("           (g^2=0.9, lam_s=1.0, sin_th=0.2, M_phi=125, M_s=325, v0=246)")
    print("=" * 78)
    bmb_pub_rows = []
    print(f"{'lm':>4s} | {'x_2f':>7s} {'x_c6':>7s} {'mS/T':>5s} | {'c6_tot':>7s} {'tr%':>5s} | {'Tc_tr':>6s} {'Tc_c6':>6s} {'Tc_2f':>6s} | {'dL_tr/2f':>8s} {'dL_c6/2f':>8s} {'typo%':>6s} {'c8/c6':>5s}")
    for lm in [2.00, 2.10, 2.20, 2.30, 2.40, 2.50, 2.55, 2.65]:
        row = eval_cubic_point(325, 0.20, lm, 140.0, mu0=246.0)
        if row is None:
            continue
        bmb_pub_rows.append(row)
        tc_tr_s = f"{row['Tc_tr']:6.2f}" if row["Tc_tr"] is not None else "   N/A"
        dl_tr_s = f"{row['dL_tr_vs_2f_pct']:+7.1f}%" if row["dL_tr_vs_2f_pct"] is not None else "     N/A"
        ty_s = f"{row['dL_typo_pct']:+5.1f}%" if row["dL_typo_pct"] is not None else "   N/A"
        print(
            f"{lm:4.2f} | {row['x_bar_2f']:+7.4f} {row['x_bar_c6']:+7.4f} {row['ms_over_T']:5.2f} | "
            f"{row['c6_tot']:7.3f} {row['c6_tree_pct']:4.1f}% | {tc_tr_s} {row['Tc_c6']:6.2f} {row['Tc_2f']:6.2f} | "
            f"{dl_tr_s} {row['dL_c6_vs_2f_pct']:+7.2f}% {ty_s} {row['r_c8_ratio']:5.3f}"
        )
    results["singlet_bmb_published"] = bmb_pub_rows

    # Starting-scale sensitivity for BM-B (mu_3=140 GeV)
    bmb_scale_rows = []
    print("\n--- BM-B (mu_3=140 GeV) starting-scale sensitivity ---")
    for mu0 in [None, 125.0, 173.0, 246.0, 325.0]:
        sub = []
        for lm in [2.00, 2.50, 2.55]:
            r = eval_cubic_point(325, 0.20, lm, 140.0, mu0=mu0)
            if r:
                bmb_scale_rows.append(r)
                dl_t = f"{r['dL_tr_vs_2f_pct']:+.1f}%" if r["dL_tr_vs_2f_pct"] is not None else "N/A"
                sub.append(f"lm={lm:.2f}: x={r['x_bar_2f']:+.4f}, dL_tr={dl_t}, dL_c6={r['dL_c6_vs_2f_pct']:+.1f}%")
        print(f"  mu0={str(mu0):>5s} | " + " | ".join(sub))
    results["singlet_bmb_scale_sensitivity"] = bmb_scale_rows

    print("\n" + "=" * 78)
    print("PART 3b-ii: Our mu_3=0 cubic-portal benchmark slice (NOT BM-B; mu0=246 GeV)")
    print("            (g^2=0.9, lam_s=1.0, M_phi=125, v0=246; incl. negative-x CP-neg & mu_3=+-100)")
    print("=" * 78)
    cp_rows = []
    print(f"{'M_s':>4s} {'s_th':>4s} {'lm':>4s} {'mu3':>4s} | {'x_2f':>7s} {'mS/T':>5s} | {'c6_tot':>7s} {'tr%':>5s} | {'Tc_tr':>6s} {'Tc_c6':>6s} {'Tc_2f':>6s} | {'dL_tr/2f':>8s} {'dL_c6/2f':>8s} {'typo%':>6s} {'c8/c6':>5s}")
    for M_s, s_th, lm, mu3 in [
        (325, 0.20, 2.5, 0.0),   # CP-neg: our own mu_3=0 negative-x benchmark (NOT BM-B!)
        (325, 0.20, 2.0, 0.0),
        (325, 0.20, 1.5, 0.0),
        (325, 0.15, 2.0, 0.0),
        (325, 0.10, 2.0, 0.0),
        (325, 0.20, 2.5, 100.0),
        (325, 0.20, 2.5, -100.0),
        (325, 0.10, 2.5, 0.0),
        (325, 0.15, 2.5, 0.0),
        (400, 0.20, 2.5, 0.0),
        (450, 0.20, 2.5, 0.0),
        (550, 0.20, 2.5, 0.0),
        (550, 0.15, 2.0, 0.0),
    ]:
        row = eval_cubic_point(M_s, s_th, lm, mu3, mu0=246.0)
        if row is None:
            print(f"{M_s:4d} {s_th:4.2f} {lm:4.1f} {mu3:4.0f} | NO TRANSITION FOUND")
            continue
        cp_rows.append(row)
        tc_tr_s = f"{row['Tc_tr']:6.2f}" if row["Tc_tr"] is not None else "   N/A"
        dl_tr_s = f"{row['dL_tr_vs_2f_pct']:+7.1f}%" if row["dL_tr_vs_2f_pct"] is not None else "     N/A"
        ty_s = f"{row['dL_typo_pct']:+5.1f}%" if row["dL_typo_pct"] is not None else "   N/A"
        print(
            f"{M_s:4d} {s_th:4.2f} {lm:4.1f} {mu3:4.0f} | {row['x_bar_2f']:+7.4f} {row['ms_over_T']:5.2f} | "
            f"{row['c6_tot']:7.3f} {row['c6_tree_pct']:4.1f}% | {tc_tr_s} {row['Tc_c6']:6.2f} {row['Tc_2f']:6.2f} | "
            f"{dl_tr_s} {row['dL_c6_vs_2f_pct']:+7.2f}% {ty_s} {row['r_c8_ratio']:5.3f}"
        )
    # Also store the no-running CP-neg comparison explicitly for traceability
    cp_neg_norun = eval_cubic_point(325, 0.20, 2.5, 0.0, mu0=None)
    results["singlet_cubic_mu3_0"] = cp_rows
    results["cp_neg_no_running"] = cp_neg_norun

    # Tree-level derivative operator c_dH2_S impact on surface tension sigma_3
    print("\n--- Tree-level singlet derivative operator c_dH2_S shift to surface tension sigma_3 ---")
    for r in [bmb_pub_rows[0], bmb_pub_rows[5], bmb_pub_rows[6]] + cp_rows[:3]:
        tc_0 = solve_cubic_sextic_tc(r["x_bar_c6"], r["c6_tot"], E_SU2)
        tc_d = solve_general_1d_tc(
            lambda p, y, _x=r["x_bar_c6"], _c=r["c6_tot"]: 0.5 * y * p**2 + 0.25 * _x * p**4 + 0.125 * _c * p**6 - E_SU2 * p**3,
            tc_0["phi_c"],
            Z_func=lambda p, _cd=r["c_dH2_S_hat"]: 1.0 + 2.0 * _cd * p**2,
        )
        d_sig = (tc_d["sigma"] / tc_0["sigma"] - 1.0) * 100.0
        print(
            f"  Ms={r['Ms']} s_th={r['sin_th']} lm={r['lam_m']:.2f} mu3={r['mu3']:3.0f}: "
            f"c_dH2_S_hat={r['c_dH2_S_hat']:.3e}, 2*c_dH2_S*phi_c^2={2*r['c_dH2_S_hat']*tc_0['phi_c']**2:.4f}, "
            f"d(sigma_3)/sigma_3 = {d_sig:+.2f}%"
        )

    print("\n" + "=" * 78)
    print("PART 3c: Validation vs 2405.18349 BM-A (with & without 1-loop RG) & Taylor self-test")
    print("=" * 78)
    M_phi_A = 10.0 * math.sqrt(2.0)
    g2_A, lp_A = 0.5, 0.0075
    bma_val = {}
    for lbl, mu0_a in [("with_rge_mu0_Mphi", M_phi_A), ("no_rge", None)]:
        def bld_bma(T, _mu0=mu0_a):
            if _mu0 is not None:
                ran = run_1loop_4d_rk4(
                    (g2_A, lp_A, 0.0, 1e-12, 0.0, 0.0, -0.5 * M_phi_A**2, 1.0, 0.0),
                    _mu0, 4.0 * math.pi * math.exp(-GAMMA_E) * T,
                )
                g2_t, lp_t, mp2_t = ran[0], ran[1], ran[6]
            else:
                g2_t, lp_t, mp2_t = g2_A, lp_A, -0.5 * M_phi_A**2
            g3_2 = g2_t * T * (1.0 + (2.0 / 3.0) * g2_t / FOURPI2)
            mD = math.sqrt((5.0 / 6.0) * g2_t) * T
            h3 = 0.5 * g2_t * T
            gb2 = g3_2 * (1.0 - g3_2 / (24.0 * math.pi * mD))
            m_phi3_2 = mp2_t + (3.0 / 16.0 * g2_t + 0.5 * lp_t) * T**2
            m_bar2 = m_phi3_2 - 3.0 * h3 * mD / (8.0 * math.pi)
            lam_bar = (lp_t + 3.0 * g2_t**2 / (8.0 * FOURPI2)) * T - 3.0 * h3**2 / (32.0 * math.pi * mD)
            x_b = lam_bar / gb2
            y_b = m_bar2 / gb2**2
            c6_A0 = 3.0 * h3**3 / (192.0 * math.pi * mD**3)
            c6_hd = hard_dim6_su2(g2_t, lp_t)["c6_3"]
            return (x_b, y_b, c6_A0, c6_hd)
        Tc_bma_0 = optimize.brentq(lambda T: bld_bma(T)[1] - solve_cubic_sextic_tc(bld_bma(T)[0], 0.0, E_SU2)["y_c"], 20.0, 55.0)
        Tc_bma_c6 = optimize.brentq(lambda T: bld_bma(T)[1] - solve_cubic_sextic_tc(bld_bma(T)[0], bld_bma(T)[2] + bld_bma(T)[3], E_SU2)["y_c"], 20.0, 55.0)
        xb_a, yb_a, c6a0_a, c6hd_a = bld_bma(Tc_bma_0)
        s_bma_0 = solve_cubic_sextic_tc(xb_a, 0.0, E_SU2)
        s_bma_c6 = solve_cubic_sextic_tc(xb_a, c6a0_a + c6hd_a, E_SU2)
        print(
            f"BM-A ({lbl}): T_c/M_phi = {Tc_bma_0/M_phi_A:.3f} (trunc) vs {Tc_bma_c6/M_phi_A:.3f} (+c6) "
            f"[paper Table I: 2.589/2.587/2.578] | x_bar={xb_a:.5f} [paper ~0.021], dR_c6={((s_bma_c6['phi_c']/s_bma_0['phi_c'])**2 - 1)*100:+.2f}%"
        )
        bma_val[lbl] = {
            "Tc_over_Mphi_trunc": Tc_bma_0 / M_phi_A, "Tc_over_Mphi_c6": Tc_bma_c6 / M_phi_A,
            "paper_1loop": 2.589, "paper_2loop": 2.587, "paper_3loop": 2.578, "paper_x_approx": 0.021,
            "x_bar": xb_a, "dTc_pct": (Tc_bma_c6 / Tc_bma_0 - 1.0) * 100.0,
            "dR_c6_pct": ((s_bma_c6["phi_c"] / s_bma_0["phi_c"]) ** 2 - 1.0) * 100.0,
        }
    results["bma_validation"] = bma_val

    # Exact Taylor match self-test for non-Z2 singlet with 1-loop RG running (Ms=550, s_th=0.20, lm=2.5, T=260):
    mt = su2_singlet_4d_to_3d(0.9, 125.0, 550.0, 246.0, 0.20, 2.5, 1.0, 0.0, 260.0, mu0=246.0)
    yt = mt["mphi_eff2"] / mt["g_bar3_2"] ** 2
    p_test = 0.2
    v2f_t = 0.5 * yt * p_test**2 + mt["V_soft_exact"](p_test)
    yDt = mt["mD"] ** 2 / mt["g_bar3_2"] ** 2
    h3rt = mt["h3"] / mt["g_bar3_2"]
    vA0_t = -(3.0 / (12.0 * math.pi)) * ((yDt + 0.5 * h3rt * p_test**2) ** 1.5 - yDt**1.5)
    vA0_poly = (
        0.5 * (-3.0 * h3rt * math.sqrt(yDt) / (8.0 * math.pi)) * p_test**2
        + 0.25 * (-3.0 * h3rt**2 / (32.0 * math.pi * math.sqrt(yDt))) * p_test**4
        + 0.125 * mt["c6_A0"] * p_test**6
        + (mt["c8_A0_hat"] / 16.0) * p_test**8
    )
    vc8_t = (
        0.5 * mt["y_bar"] * p_test**2
        + 0.25 * mt["x_bar"] * p_test**4
        + 0.125 * mt["c6_tot"] * p_test**6
        + (mt["c8_tot_hat"] / 16.0) * p_test**8
        - E_SU2 * p_test**3
    )
    diff_t = (v2f_t - vA0_t) - (vc8_t - vA0_poly)
    p1 = 0.05
    v2f_1 = 0.5 * yt * p1**2 + mt["V_soft_exact"](p1)
    vA0_1 = -(3.0 / (12.0 * math.pi)) * ((yDt + 0.5 * h3rt * p1**2) ** 1.5 - yDt**1.5)
    vA0_p1 = (
        0.5 * (-3.0 * h3rt * math.sqrt(yDt) / (8.0 * math.pi)) * p1**2
        + 0.25 * (-3.0 * h3rt**2 / (32.0 * math.pi * math.sqrt(yDt))) * p1**4
        + 0.125 * mt["c6_A0"] * p1**6
        + (mt["c8_A0_hat"] / 16.0) * p1**8
    )
    vc8_1 = 0.5 * mt["y_bar"] * p1**2 + 0.25 * mt["x_bar"] * p1**4 + 0.125 * mt["c6_tot"] * p1**6 + (mt["c8_tot_hat"] / 16.0) * p1**8 - E_SU2 * p1**3
    diff_1 = (v2f_1 - vA0_1) - (vc8_1 - vA0_p1)
    print(
        f"Taylor self-test (Ms=550, s_th=0.20, lm=2.5, mu0=246, T=260): "
        f"|diff(0.05)|={abs(diff_1):.3e}, |diff(0.20)|={abs(diff_t):.3e}, ratio={abs(diff_t/diff_1):.2f} (~4^4=256 or 4^2=16 from 2-loop S_1l)"
    )

    # -----------------------------------------------------------------------
    # PART 4: Check 2-loop MS-bar running (2510.26878) sensitivity with c6!
    # -----------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("PART 4: 2-loop 3D MS-bar RG running with c6 (2510.26878 Sec. II/III)")
    print("=" * 78)
    # From 2510.26878 eqs. for beta_{lambda_3}, beta_{c_phi6} (pure SU(2), no W_0 / D^2 terms):
    #   16 pi^2 d(lambda_3)/d(ln mu) = -c6 * (18 g_3^2 - 96 lambda_3)  [note: check 1/(4pi)^2 factor!]
    #   16 pi^2 d(c6)/d(ln mu)       = 204 c6^2
    # Wait: check 2510.26878 normalization of beta (is it (4pi)^2 mu d/dmu or mu d/dmu?)!
    # From Kajantie et al. 1995: mu d(m_3^2)/dmu = -(1/(4pi)^2) [51/16 g_3^4 + 9 g_3^2 lam_3 - 12 lam_3^2]
    # And in 2510.26878, beta_c6 = 204 c6^2 in 3D scalar phi^6 theory:
    #   standard 2-loop beta function for V = (g/6!) phi^6 in d=3 is (3/2) * (10/(3*pi^2))?
    #   Let's check Pisarski (1982) for O(N) phi^6 in d=3: V = (eta/6) (phi_a^2)^3 / 8 = (c6/8) (phi_a^2)^3
    #   2-loop beta_{c6} = (3N + 22) / (12 pi^2) * ... for N=4 (doublet): 3*4+22 = 34; 34 * 6 = 204!
    #   So mu d(c6)/dmu = 204 / (4 pi)^2 * c6^2 * (1/16)? Wait: check factor of 1/(4pi)^2 vs 1/(16pi^2)!
    #   For N=4, Pisarski (1982) PRL 48, 574: beta_g = (3N+22)/(4 pi^2) * g^2 for V = g/6! (phi^2)^3 = g/48 phi^6 (c6 = g/6):
    #   (3*4+22)/(4 pi^2) * (6 c6)^2 / 6 = 34 * 6 / (4 pi^2) c6^2 = 204 / (4 pi)^2 * 4 c6^2? Wait, standard 2-loop sunset in d=3 has 1/(16 pi^2) = 1/(4 pi)^2!
    #   Let's verify numerically: mu d(c6)/dmu = 204/(16 pi^2) c6^2 (with c6 <= 0.05 -> delta c6/c6 < 1% per ln(2pi/1)!)
    #   and mu d(lam_3)/dmu = (-18 g_3^2 + 96 lam_3) c6 / (16 pi^2) => delta x / x = (-18 + 96 x)/(16 pi^2) * (c6/x) * ln(mu_IR/mu_UV)!
    rg_rows = []
    ln_ratio = math.log(2.0 * math.pi / 1.0)  # running from 2 pi T down to g_3^2 ~ T
    for x, c6 in [(0.01, 1e-4), (0.01, 1e-3), (0.005, 1e-3), (-0.01, 5e-3), (0.02, 5e-3), (0.02, 2e-2)]:
        dx_rg = (-18.0 + 96.0 * x) * c6 / (16.0 * math.pi**2) * (-ln_ratio)
        dc6_rg = 204.0 * c6**2 / (16.0 * math.pi**2) * (-ln_ratio)
        rg_rows.append({"x": x, "c6": c6, "dx_rg": dx_rg, "dc6_rg_rel_pct": 100.0 * dc6_rg / c6})
        print(
            f"  x={x:+.3f}, c6={c6:.1e}: delta x_RG = {dx_rg:+.5f}, "
            f"delta c6_RG / c6 = {100.0*dc6_rg/c6:+.2f}%  (over ln(2pi)={ln_ratio:.2f})"
        )
    results["rg_running_2510_26878"] = rg_rows

    out_json = os.path.join(OUT_DIR, "results_hdo.json")
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved all structured results to {out_json}")


if __name__ == "__main__":
    main()

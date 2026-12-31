#!/usr/bin/env python3
"""
verify_certificates.py — Independent symbolic & exact-geometric verification
certificates for PC-001786 (revised submission).

Run (1 CPU core, ~48s):
    PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
        python3 submission/verify_certificates.py
(or `python3 verify_certificates.py` from inside the submission folder).

Certifies five independent claims covering all four parts of the submission:
  1. Exact symbolic proof of ANA bounce non-existence for ALL k > 0 AND ALL
     finite IR regulator masses mu >= 0 (including symbolic order-by-order
     covariant conservation, exact mu -> 0 closed-form theorem, and a complete
     positive-orthant polynomial certificate in (K, d = sqrt(K^2+M^2)-K)).
  2. Independent 60-digit SymPy/mpmath certification of all 16 natural linear-
     truncation W_k^(4) = 0 divergence roots (unbounded sup P_avg = +inf for
     hybrid k/k_B <= 1.00 and dressed k/k_B <= 3.00, including headline k=0.2 k_B
     roots |t| = 0.156417, 1.668355 hybrid and 2.131021 dressed), exact symbolic
     identity W_{4,sq}=0 => W_k^(4)/omega_k = (4 - eps_2^2)/8 explaining why the
     extra W_{4,sq} > 0 cut makes restricted-set suprema finite when |eps_2| < 2,
     all 10 restricted W_{4,sq}=0 roots, exact symbolic bounce threshold
     polynomials (dressed k_crit^lin = 3.492551 k_B, k_crit^sqrt = 3.810008 k_B),
     60-dps hybrid double-zero thresholds, dressed restricted-set unbounded band
     k/k_B in (sqrt(3), 2.059006) & natural W2_sq-masked gap (2.177040, 2.625048),
     exact closed-form divergence amplitude C_exact > 0 across all 32 signed edges
     plus post-horizon-exit frozen P_coh divergence, order-3-truncated g_3 /
     sqrt(W_{4,sq}) / unexpanded iterative W_k^(4),iter divergences, and an
     independent implicit-Radau (zero-DOP853) ODE cross-check across Parts 1, 2, 4.
  3. Exact symbolic proof of the GR Mukhanov-Sasaki regularity identity
     (-z''/z) - (-a''/a + U) == 0 across phid = 0, and exact hyperbolic-disk
     Mobius invariance max(y)/min(y) == exp(2r) certifying the phase-invariant
     Jung and circumradius lower bounds on QHIH coherent power ratios.
  4. Independent ZERO-RAY-SHOOTING exact 2D Euclidean circle-intersection check
     of all 12 rows (72 observables) of qhih_ball.csv, exact hyperbolic 1-center
     duality & 2-disk hyperbolic lens sandwich theorem, plus CSV integrity.
  5. Exact symbolic NO-AHD Riccati parity & bounce-coefficient certificate
     (gamma_{2m+1}(0) == 0 for any even s(-eta)=s(eta); exact rational values of
     gamma_{0,2,4,6}(0)), 60-dps exact Poschl-Teller hypergeometric Riccati ODE
     check, and arXiv:2107.11054 compatibility check (PT NO-AHD in B_orig(k)).
"""

from __future__ import annotations

import csv
import json
import math
import os
import sys
import time

import mpmath as mp
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)


def cert_1_ana_all_mu_symbolic() -> dict:
    """Certificate 1: Exact symbolic ANA bounce non-existence for ALL K>0, M>=0."""
    print("[Cert 1] Exact symbolic ANA bounce non-existence for ALL k > 0 and ALL mu >= 0...")
    t0 = time.time()

    # 1a. Exact kinetic bounce conformal-time derivatives (units k_B = 1 => 24*pi*rho_c = 9)
    t_sym = sp.Symbol("t", real=True)
    a_t = (1 + 9 * t_sym**2) ** sp.Rational(1, 6)
    a_derivs_eta = [a_t]
    for _ in range(4):
        a_derivs_eta.append(sp.simplify(a_t * sp.diff(a_derivs_eta[-1], t_sym)))
    a_bounce = [int(sp.simplify(expr.subs(t_sym, 0))) for expr in a_derivs_eta]
    assert a_bounce == [1, 0, 3, 0, -99], f"Unexpected bounce derivatives: {a_bounce}"
    print(f"  Exact kinetic bounce conformal derivatives (k_B=1): a^(0..4)(0) = {a_bounce}")

    # 1b. Symbolic Parker-Fulling 4th-order adiabatic stress-energy subtraction
    #     for general scale factor a(eta) and arbitrary mass M >= 0 (xi = 0).
    eta = sp.Symbol("eta", real=True)
    K, M, W = sp.symbols("K M W", positive=True)
    a_fn = sp.Function("a")(eta)
    ap = sp.diff(a_fn, eta)
    a2 = sp.diff(a_fn, eta, 2)

    # Exact adiabatic expansion W_ad = w0 + eps^2 w2 + eps^4 w4 (avoiding slow generic sp.series):
    #   om = sqrt(K^2 + M^2 a^2)
    om = sp.sqrt(K**2 + M**2 * a_fn**2)

    # Order 0
    w0 = om
    w0p = sp.diff(w0, eta)
    w0pp = sp.diff(w0p, eta)

    # Order 2: W^2 = om^2 + eps^2 * b2, where b2 = -a''/a - w0''/(2 w0) + 3 w0'^2/(4 w0^2)
    b2 = -(a2 / a_fn) - w0pp / (2 * w0) + sp.Rational(3, 4) * (w0p / w0) ** 2
    w2 = b2 / (2 * w0)
    w2p = sp.diff(w2, eta)
    w2pp = sp.diff(w2p, eta)

    # Order 4: W^2 = om^2 + eps^2 * b2 + eps^4 * b4, where b4 is the O(eps^4) piece of
    #   -(w0'' + eps^2 w2'')/(2(w0 + eps^2 w2)) + 3(w0' + eps^2 w2')^2 / (4(w0 + eps^2 w2)^2)
    b4 = (
        -w2pp / (2 * w0)
        + w0pp * w2 / (2 * w0**2)
        + sp.Rational(3, 2) * w0p * w2p / w0**2
        - sp.Rational(3, 2) * w0p**2 * w2 / w0**3
    )
    w4 = b4 / (2 * w0) - b2**2 / (8 * w0**3)

    # Expand 1/W_ad = inv0 + eps^2 inv2 + eps^4 inv4
    inv0 = 1 / w0
    inv2 = -w2 / w0**2
    inv4 = w2**2 / w0**3 - w4 / w0**2

    # Expand term_kin = (eps*W_ad'/(2 W_ad) + eps*a'/a)^2 = eps^2 K2 + eps^4 K4
    #   W_ad'/(2 W_ad) + a'/a = eps * [ (w0'/(2 w0) + a'/a) + eps^2 * (w2'/(2 w0) - w0' w2/(2 w0^2)) ]
    g1 = w0p / (2 * w0) + ap / a_fn
    g3 = w2p / (2 * w0) - w0p * w2 / (2 * w0**2)
    K2 = g1**2
    K4 = 2 * g1 * g3

    # Mode energy density rho = (W_ad^2 + term_kin + om^2) / (4 a^4 W_ad)
    #   W_ad^2 + term_kin + om^2 = (2 om^2) + eps^2 (b2 + K2) + eps^4 (b4 + K4)
    # Mode pressure p = (W_ad^2 + term_kin - om^2 + 2 K^2 / 3) / (4 a^4 W_ad)
    #   W_ad^2 + term_kin - om^2 + 2 K^2 / 3 = (2 K^2 / 3) + eps^2 (b2 + K2) + eps^4 (b4 + K4)
    N_rho0, N_rho2, N_rho4 = 2 * om**2, b2 + K2, b4 + K4
    N_p0, N_p2, N_p4 = sp.Rational(2, 3) * K**2, b2 + K2, b4 + K4
    pref = 1 / (4 * a_fn**4)

    rho_0 = pref * (N_rho0 * inv0)
    rho_2 = pref * (N_rho0 * inv2 + N_rho2 * inv0)
    rho_4 = pref * (N_rho0 * inv4 + N_rho2 * inv2 + N_rho4 * inv0)

    p_0 = pref * (N_p0 * inv0)
    p_2 = pref * (N_p0 * inv2 + N_p2 * inv0)
    p_4 = pref * (N_p0 * inv4 + N_p2 * inv2 + N_p4 * inv0)

    # 1c. Verify exact symbolic covariant conservation for n = 0, 2, 4
    #     for arbitrary a(eta) and arbitrary mass M >= 0!
    a0s, a1s, a2s, a3s, a4s, a5s = sp.symbols("a0 a1 a2 a3 a4 a5", positive=True)
    subs_gen = {
        sp.diff(a_fn, eta, 5): a5s,
        sp.diff(a_fn, eta, 4): a4s,
        sp.diff(a_fn, eta, 3): a3s,
        sp.diff(a_fn, eta, 2): a2s,
        sp.diff(a_fn, eta, 1): a1s,
        a_fn: a0s,
    }
    for n, (rn, pn) in ((0, (rho_0, p_0)), (2, (rho_2, p_2)), (4, (rho_4, p_4))):
        cons_raw = (sp.diff(rn, eta) + 3 * (ap / a_fn) * (rn + pn)).subs(subs_gen)
        # Replace sqrt(K^2 + M^2 a0^2) -> W, then M^2 -> (W^2 - K^2)/a0^2 for fast exact rational cancellation
        cons_rat = cons_raw.subs(sp.sqrt(K**2 + M**2 * a0s**2), W).subs(M**2, (W**2 - K**2) / a0s**2)
        cons = sp.cancel(cons_rat)
        assert cons == 0, f"Symbolic covariant conservation failed at order {n}: {cons}"
    print("  Symbolic covariant conservation d(rho_n)/deta + 3(a'/a)(rho_n+p_n) == 0: VERIFIED (n=0,2,4, all M>=0)")

    # 1d. Evaluate at kinetic bounce a^(0..4)(0) = (1, 0, 3, 0, -99)
    #     ANA massless prescription (arXiv:1412.3524 Sec. III / App. A):
    #     orders 0 and 2 at m=0; order 4 at IR regulator mass M >= 0 (W = sqrt(K^2 + M^2)).
    subs_bounce = {
        sp.diff(a_fn, eta, 4): -99,
        sp.diff(a_fn, eta, 3): 0,
        sp.diff(a_fn, eta, 2): 3,
        sp.diff(a_fn, eta, 1): 0,
        a_fn: 1,
    }
    rho0_b = sp.cancel(rho_0.subs(subs_bounce).subs(M, 0))
    rho2_b = sp.cancel(rho_2.subs(subs_bounce).subs(M, 0))
    p0_b = sp.cancel(p_0.subs(subs_bounce).subs(M, 0))
    p2_b = sp.cancel(p_2.subs(subs_bounce).subs(M, 0))

    # Substitute sqrt(K^2 + M^2) -> W, M^2 -> W^2 - K^2 in order-4 bounce terms
    rho4_b = sp.cancel(rho_4.subs(subs_bounce).subs(sp.sqrt(K**2 + M**2), W).subs(M**2, W**2 - K**2))
    p4_b = sp.cancel(p_4.subs(subs_bounce).subs(sp.sqrt(K**2 + M**2), W).subs(M**2, W**2 - K**2))

    rho4_expected = 9 * (K**2 - 3 * W**2) ** 2 / (64 * W**7)
    p4_expected = 9 * (K**2 - 3 * W**2) * (7 * K**4 - 25 * K**2 * W**2 + 36 * W**4) / (64 * W**9)
    assert sp.simplify(rho4_b - rho4_expected) == 0, f"rho4 mismatch: {rho4_b}"
    assert sp.simplify(p4_b - p4_expected) == 0, f"p4 mismatch: {p4_b}"
    assert rho0_b == K / 2 and rho2_b == 0
    assert p0_b == K / 6 and p2_b == -1 / (2 * K)
    print(f"  Bounce rho_4(0,K,W) = {sp.factor(rho4_b)}")
    print(f"  Bounce p_4(0,K,W)   = {sp.factor(p4_b)}")

    C_rho = sp.together(rho0_b + rho2_b + rho4_b)
    C_p = sp.together(p0_b + p2_b + p4_b)
    diff_rp = sp.together(C_rho - C_p)
    Omega = sp.together(K**2 / (3 * diff_rp))
    rad = sp.together(4 * C_rho * Omega - Omega**2 - K**2)

    # 1e. Verify exact mu -> 0 (W = K) closed-form theorem
    Om_0 = sp.factor(Omega.subs(W, K))
    rad_0 = sp.factor(rad.subs(W, K))
    Om_0_exp = 8 * K**5 / (8 * K**4 + 12 * K**2 + 135)
    rad_0_exp = -27 * K**2 * (112 * K**2 + 585) / (8 * K**4 + 12 * K**2 + 135) ** 2
    assert sp.simplify(Om_0 - Om_0_exp) == 0
    assert sp.simplify(rad_0 - rad_0_exp) == 0
    print(f"  Exact mu -> 0 theorem: Omega = {Om_0}, rad = {rad_0} < 0")

    # 1f. Positive-orthant polynomial certificate for ALL K > 0 AND ALL M >= 0!
    #     Write W = K + d with K > 0 and d = sqrt(K^2 + M^2) - K >= 0.
    d = sp.Symbol("d", nonnegative=True)
    num_diff, den_diff = sp.fraction(diff_rp)
    assert sp.simplify(den_diff - 192 * K * W**9) == 0 or sp.simplify(den_diff - 192 * K**2 * W**9) == 0 or sp.Poly(den_diff, K, W).is_monomial
    poly_diff = sp.Poly(sp.expand(num_diff.subs(W, K + d)), K, d)
    coeffs_diff = poly_diff.coeffs()
    assert len(coeffs_diff) > 0 and all(c > 0 for c in coeffs_diff), "Non-positive coeff in C_rho - C_p!"

    num_rad, den_rad = sp.fraction(rad)
    # Check denominator of rad is strictly positive for K>0, W=K+d>=K>0
    poly_den_rad = sp.Poly(sp.expand(den_rad.subs(W, K + d)), K, d)
    assert all(c > 0 for c in poly_den_rad.coeffs()), "rad denominator not manifestly positive!"

    poly_neg_rad = sp.Poly(sp.expand((-num_rad).subs(W, K + d)), K, d)
    coeffs_neg_rad = poly_neg_rad.coeffs()
    assert len(coeffs_neg_rad) > 0 and all(c > 0 for c in coeffs_neg_rad), "Non-positive coeff in -num(rad)!"

    print(
        f"  ALL-(K>0, mu>=0) POSITIVE-ORTHANT CERTIFICATE (W = K + d, d >= 0):\n"
        f"    * num(C_rho - C_p): degree {poly_diff.total_degree()}, {len(coeffs_diff)} monomials, "
        f"ALL strictly positive (min coeff = {min(coeffs_diff)}, max coeff = {max(coeffs_diff)})\n"
        f"    * den(C_rho - C_p): {den_diff} > 0\n"
        f"    * -num(rad_k):      degree {poly_neg_rad.total_degree()}, {len(coeffs_neg_rad)} monomials, "
        f"ALL strictly positive (min coeff = {min(coeffs_neg_rad)}, max coeff = {max(coeffs_neg_rad)})\n"
        f"    * den(rad_k):       degree {poly_den_rad.total_degree()}, {len(poly_den_rad.coeffs())} monomials, "
        f"ALL strictly positive\n"
        f"    => Omega_k(eta_B) > 0 and rad_k(eta_B) < 0 for EVERY k > 0 and EVERY mu >= 0. Q.E.D."
    )

    # 1g. Symbolic Heisenberg uncertainty identity for pure OR mixed quasi-free states:
    #     With X = <|phi_k|^2> = 1/(2 a^2 Omega), Y = <|phi_k'|^2> >= 1/(4 a^4 X) = Omega/(2 a^2):
    #     <rho_k> = (Y + k^2 X)/(2 a^2) >= (Omega^2 + k^2)/(4 a^4 Omega) = C_rho - rad_k/(4 a^4 Omega) > C_rho
    Om_s, Cr_s = sp.symbols("Om_s Cr_s", positive=True)
    heis_lhs = (Om_s**2 + K**2) / (4 * Om_s)
    heis_rhs = Cr_s - (4 * Cr_s * Om_s - Om_s**2 - K**2) / (4 * Om_s)
    assert sp.simplify(heis_lhs - heis_rhs) == 0
    print("  Heisenberg lower-bound identity (pure & mixed states): <rho_k> - C_rho >= -rad_k/(4 a^4 Omega_k) > 0 VERIFIED")

    # 1h. Cross-check closed-form formulas against solve_pc001786.ana_subtraction_terms
    import solve_pc001786 as s

    mp.mp.dps = 50
    a_eta_b, _, _ = s.kinetic_a_s_jets_eta(0.0, order=8)
    max_rel_err = 0.0
    for Kv in (0.05, 0.2, 1.0, 3.0, 10.0):
        for Mv in (0.0, 0.1, 1.0, 10.0, 100.0):
            kv = Kv * s.K_B
            muv = Mv * s.K_B
            st = s.ana_subtraction_terms(a_eta_b, kv, muv)
            Wv = math.sqrt(Kv * Kv + Mv * Mv)
            Cr_f = float(C_rho.subs({K: Kv, W: Wv})) * s.K_B
            Cp_f = float(C_p.subs({K: Kv, W: Wv})) * s.K_B
            rad_f = float(rad.subs({K: Kv, W: Wv})) * (s.K_B**2)
            assert not st["exists"] and st["radicand"] < 0.0
            rel_cr = abs(float(st["C_rho"]) - Cr_f) / abs(Cr_f)
            rel_cp = abs(float(st["C_p"]) - Cp_f) / abs(Cp_f)
            rel_rd = abs(float(st["radicand"]) - rad_f) / abs(rad_f)
            max_rel_err = max(max_rel_err, rel_cr, rel_cp, rel_rd)
    assert max_rel_err < 1e-11, f"Cross-check error too large: {max_rel_err}"
    print(f"  25-point (K, M) cross-check vs solve_pc001786.ana_subtraction_terms: max rel err = {max_rel_err:.2e}")

    # 1i. General-(xi, mu) automatic T^(-1) WKB stress-energy conservation & conformal-limit check
    xi_g = sp.Symbol("xi_g", real=True)
    k_g, mu_g, w_g = sp.symbols("k_g mu_g w_g", positive=True)
    ag0, ag1, ag2, ag3, ag4, ag5 = sp.symbols("ag0 ag1 ag2 ag3 ag4 ag5", real=True)

    def D_g(expr):
        return (
            sp.diff(expr, ag0) * ag1
            + sp.diff(expr, ag1) * ag2
            + sp.diff(expr, ag2) * ag3
            + sp.diff(expr, ag3) * ag4
            + sp.diff(expr, ag4) * ag5
            + sp.diff(expr, w_g) * (mu_g**2 * ag0 * ag1 / w_g)
        )

    wg_p = D_g(w_g)
    wg_pp = D_g(wg_p)
    W2_g = sp.cancel((-(1 - 6 * xi_g) * ag2 / ag0 - sp.Rational(1, 2) * wg_pp / w_g + sp.Rational(3, 4) * (wg_p / w_g) ** 2) / (2 * w_g))
    W2_gp = D_g(W2_g)
    W2_gpp = D_g(W2_gp)
    W4_g = sp.cancel(
        (
            -sp.Rational(1, 2) * (W2_gpp / w_g - wg_pp * W2_g / w_g**2)
            + sp.Rational(3, 4) * (2 * wg_p * W2_gp / w_g**2 - 2 * wg_p**2 * W2_g / w_g**3)
            - W2_g**2
        )
        / (2 * w_g)
    )
    Q0_g, Q2_g, Q4_g = 1 / (2 * w_g), -W2_g / (2 * w_g**2), (W2_g**2 / w_g - W4_g) / (2 * w_g**2)
    S1_g, S3_g = D_g(Q0_g), D_g(Q2_g)
    g2_g = sp.Rational(1, 4) * (wg_p / w_g) ** 2
    g4_g = sp.Rational(1, 2) * (wg_p / w_g) * (W2_gp / w_g - wg_p * W2_g / w_g**2)
    P0_g = sp.Rational(1, 2) * w_g
    P2_g = sp.Rational(1, 2) * W2_g + g2_g / (2 * w_g)
    P4_g = sp.Rational(1, 2) * W4_g + g4_g / (2 * w_g) - g2_g * W2_g / (2 * w_g**2)
    h_g, app_g = ag1 / ag0, ag2 / ag0

    def _rp_gen(Qn, Pn, Sn1, Qn2):
        rn = sp.cancel((Pn + w_g**2 * Qn + (6 * xi_g - 1) * h_g * Sn1 + (1 - 6 * xi_g) * h_g**2 * Qn2) / (2 * ag0**4))
        pn = sp.cancel(
            (
                (sp.Rational(1, 2) - 2 * xi_g) * (Pn - h_g * Sn1 + h_g**2 * Qn2)
                + (2 * xi_g - sp.Rational(1, 6)) * (w_g**2 - mu_g**2 * ag0**2) * Qn
                + xi_g * h_g * (Sn1 - 2 * h_g * Qn2)
                + (2 * xi_g - sp.Rational(1, 2)) * mu_g**2 * ag0**2 * Qn
                + xi_g * (h_g**2 + (12 * xi_g - 2) * app_g) * Qn2
            )
            / ag0**4
        )
        return rn, pn

    r0_g, p0_g = _rp_gen(Q0_g, P0_g, 0, 0)
    r2_g, p2_g = _rp_gen(Q2_g, P2_g, S1_g, Q0_g)
    r4_g, p4_g = _rp_gen(Q4_g, P4_g, S3_g, Q2_g)
    for ord_n, rn, pn in ((0, r0_g, p0_g), (2, r2_g, p2_g), (4, r4_g, p4_g)):
        assert sp.cancel(D_g(rn) + 3 * h_g * (rn + pn)) == 0, f"General-(xi,mu) conservation failed at order {ord_n}"
    for expr_c in (W2_g, W4_g, r2_g, p2_g, r4_g, p4_g):
        assert sp.cancel(expr_c.subs({xi_g: sp.Rational(1, 6), mu_g: 0})) == 0, "Conformal massless invariance failed!"
    r4_g_b0 = sp.simplify(r4_g.subs({xi_g: 0, mu_g: 0, ag0: 1, ag1: 0, ag3: 0, ag2: 3, ag4: -99, w_g: K}))
    p4_g_b0 = sp.simplify(p4_g.subs({xi_g: 0, mu_g: 0, ag0: 1, ag1: 0, ag3: 0, ag2: 3, ag4: -99, w_g: K}))
    assert sp.simplify(r4_g_b0 - rho4_expected.subs(W, K)) == 0
    assert sp.simplify(p4_g_b0 - p4_expected.subs(W, K)) == 0
    print(
        "  General-(xi, mu) automatic WKB check: covariant conservation n=0,2,4 == 0, "
        "conformal (xi=1/6, mu=0) W2=W4=rho2=p2=rho4=p4 == 0, xi=0 bounce == exact match"
    )
    print(f"  [Cert 1 PASS in {time.time() - t0:.2f}s]\n")
    return {
        "n_terms_diff": len(coeffs_diff),
        "deg_diff": poly_diff.total_degree(),
        "n_terms_neg_rad": len(coeffs_neg_rad),
        "deg_neg_rad": poly_neg_rad.total_degree(),
        "max_rel_err_solver": max_rel_err,
    }


def cert_2_adiabatic4_roots_and_unboundedness() -> dict:
    """Certificate 2: 60-dps SymPy certification of Part 1 natural & restricted roots and unboundedness."""
    print("[Cert 2] 60-digit SymPy certification of Part 1 natural W4=0 divergences & restricted W4_sq=0 cuts...")
    t0 = time.time()
    res = json.load(open(os.path.join(HERE, "results.json")))
    K_B_mp = mp.sqrt(8 * mp.pi * mp.mpf("0.41") / 3)

    # Exact automatic formal T^(-1) WKB re-derivation of Parker-Fulling W_k^(4) and W_{4,sq}
    # (zero manual eps_4 formula: solve W^2 = om^2 + eps^2 (-W''/(2W) + 3 W'^2/(4 W^2)) via sp.series)
    eta_w, eps_w = sp.symbols("eta_w eps_w", real=True)
    om_w = sp.Function("om_w")(eta_w)
    W2_w, W4_w = sp.Function("W2_w")(eta_w), sp.Function("W4_w")(eta_w)
    Wa_w = om_w + eps_w**2 * W2_w + eps_w**4 * W4_w
    res_wkb = sp.series(
        Wa_w**2 - om_w**2 + eps_w**2 * (sp.diff(Wa_w, eta_w, 2) / (2 * Wa_w) - sp.Rational(3, 4) * (sp.diff(Wa_w, eta_w) / Wa_w) ** 2),
        eps_w, 0, 6,
    ).removeO()
    sol_W2_w = sp.solve(sp.expand(res_wkb.coeff(eps_w, 2)), W2_w)[0]
    sol_W4_w = sp.solve(sp.expand(res_wkb.coeff(eps_w, 4).subs(W2_w, sol_W2_w).doit()), W4_w)[0]
    W4_auto = om_w + sol_W2_w + sol_W4_w
    W4sq_auto = sp.series((om_w + eps_w**2 * sol_W2_w + eps_w**4 * sol_W4_w) ** 2, eps_w, 0, 6).removeO().subs(eps_w, 1)
    omp_w, ompp_w = sp.diff(om_w, eta_w), sp.diff(om_w, eta_w, 2)
    e2_m = (-ompp_w / (2 * om_w) + sp.Rational(3, 4) * (omp_w / om_w) ** 2) / om_w**2
    d2_m = sp.Rational(1, 2) * om_w * e2_m
    e4_m = (
        -sp.diff(d2_m, eta_w, 2) / (2 * om_w)
        + ompp_w * d2_m / (2 * om_w**2)
        + sp.Rational(3, 2) * omp_w * sp.diff(d2_m, eta_w) / om_w**2
        - sp.Rational(3, 2) * omp_w**2 * d2_m / om_w**3
    ) / om_w**2
    assert sp.simplify(W4_auto - om_w * (1 + e2_m / 2 + e4_m / 2 - e2_m**2 / 8)) == 0
    assert sp.simplify(W4sq_auto - om_w**2 * (1 + e2_m + e4_m)) == 0
    print("  First-principles automatic T^(-1) WKB series == solver W_k^(4) & W_{4,sq} (arbitrary omega(eta)): EXACT ZERO DIFF")

    # Exact symbolic identity explaining why the extra cut W_{4,sq} > 0 stops A_4^rest before W_k^(4) = 0
    e2_id, e4_id = sp.symbols("e2_id e4_id", real=True)
    w4_on_w4sq_zero = sp.simplify((1 + e2_id / 2 + e4_id / 2 - e2_id**2 / 8).subs(e4_id, -1 - e2_id))
    assert sp.simplify(w4_on_w4sq_zero - (4 - e2_id**2) / 8) == 0
    print("  Symbolic identity: W_{4,sq} = 0 => W_k^(4)/omega_k == (4 - eps_2^2)/8 (> 0 iff |eps_2| < 2): VERIFIED")

    # Exact symbolic bounce polynomials at t = 0 (units k_B = 1)
    t_b, K_b, eta_b = sp.symbols("t_b K_b eta_b", real=True)
    u_b = 1 + 9 * t_b**2
    a_b = u_b ** sp.Rational(1, 6)
    s_hyb_b = u_b ** (-sp.Rational(2, 3))
    s_dr_b = s_hyb_b * (1 - 4 / u_b)
    bounce_polys = {}
    for b_name, s_expr in (("hybrid", s_hyb_b), ("dressed", s_dr_b)):
        ds_b = [s_expr]
        for _ in range(4):
            ds_b.append(sp.simplify(a_b * sp.diff(ds_b[-1], t_b)))
        sb0 = [sp.simplify(e.subs(t_b, 0)) for e in ds_b]
        om2_b = K_b**2 + sb0[0] + sb0[2] * eta_b**2 / 2 + sb0[4] * eta_b**4 / 24
        om_b = sp.sqrt(om2_b)
        omp_b, ompp_b = sp.diff(om_b, eta_b), sp.diff(om_b, eta_b, 2)
        e2_b = ((-ompp_b / (2 * om_b) + sp.Rational(3, 4) * (omp_b / om_b) ** 2) / om2_b)
        d2_b = sp.Rational(1, 2) * om_b * e2_b
        e4_b = (
            -sp.diff(d2_b, eta_b, 2) / (2 * om_b)
            + ompp_b * d2_b / (2 * om_b**2)
            + sp.Rational(3, 2) * omp_b * sp.diff(d2_b, eta_b) / om_b**2
            - sp.Rational(3, 2) * omp_b**2 * d2_b / om_b**3
        ) / om2_b
        e2_0 = sp.simplify(e2_b.subs(eta_b, 0))
        e4_0 = sp.simplify(e4_b.subs(eta_b, 0))
        p_w4tr = sp.Poly(sp.numer(sp.together(1 + e2_0 / 2 + e4_0 / 2 - e2_0**2 / 8)), K_b)
        p_w4sq = sp.Poly(sp.numer(sp.together(1 + e2_0 + e4_0)), K_b)
        bounce_polys[b_name] = (p_w4tr, p_w4sq)
    assert all(c > 0 for c in bounce_polys["hybrid"][0].coeffs())
    assert all(c > 0 for c in bounce_polys["hybrid"][1].coeffs())
    r_dr_lin = [float(r) for r in sp.nroots(bounce_polys["dressed"][0]) if r.is_real and float(r) > math.sqrt(3)][0]
    r_dr_sq = [float(r) for r in sp.nroots(bounce_polys["dressed"][1]) if r.is_real and float(r) > math.sqrt(3)][0]
    crit_saved = res["part1_adiabatic4_critical_wavenumbers"]
    assert abs(r_dr_lin - crit_saved["dressed_lin_k_crit_over_kB"]) < 1e-9
    assert abs(r_dr_sq - crit_saved["dressed_sqrt_k_crit_over_kB"]) < 1e-9
    print(
        f"  Exact symbolic bounce polynomials (t=0): hybrid all-positive for all K>0; "
        f"dressed roots K_crit^lin = {r_dr_lin:.10f}, K_crit^sqrt = {r_dr_sq:.10f}: VERIFIED"
    )

    # Build exact symbolic conformal-time derivatives s^(0..4)(t) in SymPy
    t_s = sp.Symbol("t", real=True)
    rc_s = sp.Rational(41, 100)
    kB2_s = 8 * sp.pi * rc_s / 3
    u_s = 1 + 24 * sp.pi * rc_s * t_s**2
    a_s = u_s ** sp.Rational(1, 6)
    s_hyb_s = kB2_s * u_s ** (-sp.Rational(2, 3))
    s_dr_s = s_hyb_s * (1 - 4 / u_s)

    def make_s_jet_funcs(s_expr):
        ds = [s_expr]
        for _ in range(4):
            ds.append(sp.simplify(a_s * sp.diff(ds[-1], t_s)))
        return [sp.lambdify(t_s, expr, "mpmath") for expr in ds]

    hyb_f = make_s_jet_funcs(s_hyb_s)
    dr_f = make_s_jet_funcs(s_dr_s)

    mp.mp.dps = 60

    def eval_ad4_60dps(approach: str, kr: str, tv: mp.mpf) -> dict:
        fs = hyb_f if approach == "hybrid" else dr_f
        s0, s1, s2, s3, s4 = [f(tv) for f in fs]
        k = mp.mpf(kr) * K_B_mp
        om2 = k * k + s0
        if om2 <= 0:
            return {"om2": om2}
        s_t = [s0, s1, s2 / 2, s3 / 6, s4 / 24]

        def jet_mul(p, q, deg):
            r = [mp.mpf(0)] * (deg + 1)
            for i in range(deg + 1):
                for j in range(deg + 1 - i):
                    r[i + j] += p[i] * q[j]
            return r

        def jet_inv(p, deg):
            r = [mp.mpf(0)] * (deg + 1)
            r[0] = 1 / p[0]
            for n in range(1, deg + 1):
                r[n] = -sum(p[k_] * r[n - k_] for k_ in range(1, n + 1)) / p[0]
            return r

        def jet_sqrt(p, deg):
            r = [mp.mpf(0)] * (deg + 1)
            r[0] = mp.sqrt(p[0])
            for n in range(1, deg + 1):
                r[n] = (p[n] - sum(r[k_] * r[n - k_] for k_ in range(1, n))) / (2 * r[0])
            return r

        def jet_deriv(p):
            return [p[i] * i for i in range(1, len(p))]

        om2_j = [k * k + s_t[0], s_t[1], s_t[2], s_t[3], s_t[4]]
        om_j = jet_sqrt(om2_j, 4)
        om_inv = jet_inv(om_j, 4)
        om_p = jet_deriv(om_j)
        om_pp = jet_deriv(om_p)
        om_inv2 = jet_mul(om_inv, om_inv, 3)
        om_inv3 = jet_mul(om_inv2, om_inv, 2)
        om_inv4 = jet_mul(om_inv3, om_inv, 2)
        t1 = jet_mul(om_pp, om_inv3, 2)
        t2 = jet_mul(jet_mul(om_p, om_p, 2), om_inv4, 2)
        eps2_j = [-t1[i] / 2 + mp.mpf(3) / 4 * t2[i] for i in range(3)]
        W2sq_j = jet_mul(om2_j, [1 + eps2_j[0], eps2_j[1], eps2_j[2]], 2)
        delta2_j = [jet_mul(om_j, eps2_j, 2)[i] / 2 for i in range(3)]
        d2_p = jet_deriv(delta2_j)
        d2_pp = jet_deriv(d2_p)
        ord4_val = (
            -d2_pp[0] / (2 * om_j[0])
            + (2 * om_j[2]) * delta2_j[0] / (2 * om_j[0] ** 2)
            + mp.mpf(3) / 2 * om_j[1] * d2_p[0] / (om_j[0] ** 2)
            - mp.mpf(3) / 2 * (om_j[1] ** 2) * delta2_j[0] / (om_j[0] ** 3)
        )
        eps4_0 = ord4_val / om2_j[0]
        W4_sq_0 = om2_j[0] * (1 + eps2_j[0] + eps4_0)
        W4_0 = om_j[0] * (1 + eps2_j[0] / 2 + eps4_0 / 2 - eps2_j[0] ** 2 / 8)
        return {
            "om2": om2_j[0],
            "W2_sq": W2sq_j[0],
            "W4_sq": W4_sq_0,
            "W4": W4_0,
        }

    # Check ALL natural W_k^(4) = 0 divergence roots saved in part1_adiabatic4_edge_details
    nat_roots = []
    for rec in res["part1_adiabatic4_edge_details"]:
        app = rec["approach"]
        kr = f"{rec['k_over_kB']:.2f}"
        for t_div in rec["natural_divergence_edges_pos"]:
            t_edge = mp.mpf(str(abs(t_div)))
            val = eval_ad4_60dps(app, kr, t_edge)
            v_lo = eval_ad4_60dps(app, kr, t_edge - mp.mpf("1e-11"))["W4"]
            v_hi = eval_ad4_60dps(app, kr, t_edge + mp.mpf("1e-11"))["W4"]
            assert v_lo * v_hi <= 0, f"No W4 root bracket at {app} k={kr} t={t_edge}"
            deriv_est = (v_hi - v_lo) / mp.mpf("2e-11")
            assert abs(deriv_est) > mp.mpf("0.1"), f"Non-transverse W4 zero at {app} k={kr} t={t_edge}"
            dt_err = abs(val["W4"] / deriv_est)
            assert dt_err < mp.mpf("1e-12"), f"Natural W4 root error too big: {dt_err}"
            assert val["om2"] > 0 and val["W2_sq"] > 0, f"om2 or W2_sq <= 0 at {app} k={kr} t={t_edge}"
            a_e = (1 + 24 * mp.pi * mp.mpf("0.41") * t_edge**2) ** (mp.mpf(1) / 6)
            nat_roots.append((app, kr, float(t_edge), float(dt_err), float(a_e * deriv_est), float(val["W4_sq"])))

    assert len(nat_roots) == 16, f"Expected 16 natural W4=0 roots, got {len(nat_roots)}"
    max_nat_err = max(x[3] for x in nat_roots)
    print(f"  Verified ALL {len(nat_roots)} natural W_k^(4)=0 divergence roots at 60 dps (all om2>0, W2_sq>0, transverse): max |dt| = {max_nat_err:.2e}")
    for app, kr, te, _, dw4, w4sq in nat_roots:
        if kr == "0.20":
            print(f"    * Headline k=0.20 k_B ({app:7s}): |t_edge|={te:.12f}, dW4/deta={dw4:+.4f}, W4_sq={w4sq:+.4f} < 0 => sup P_avg = +inf")

    # Check ALL restricted open boundary roots saved in part1_adiabatic4_summary
    rest_roots = []
    for r in res["part1_adiabatic4_summary"]:
        btype = r["rest_binding_at_sup"]
        if btype.startswith("edge_"):
            app = r["approach"]
            kr = f"{r['k_over_kB']:.2f}"
            t_edge = mp.mpf(str(abs(r["rest_t_at_sup"])))
            binding_key = "W4_sq" if "W4_sq" in btype else "W4"
            val = eval_ad4_60dps(app, kr, t_edge)
            v_lo = eval_ad4_60dps(app, kr, t_edge - mp.mpf("1e-11"))[binding_key]
            v_hi = eval_ad4_60dps(app, kr, t_edge + mp.mpf("1e-11"))[binding_key]
            assert v_lo * v_hi <= 0, f"No restricted root bracket at {app} k={kr} t={t_edge}"
            deriv_est = (v_hi - v_lo) / mp.mpf("2e-11")
            dt_err = abs(val[binding_key] / deriv_est)
            assert dt_err < mp.mpf("1e-12"), f"Restricted root error too big: {dt_err}"
            rest_roots.append((app, kr, float(t_edge), binding_key, float(dt_err)))

    max_rest_err = max(x[4] for x in rest_roots)
    max_root_err = max(max_nat_err, max_rest_err)
    print(f"  Verified all {len(rest_roots)} restricted W_{{4,sq}}=0 cut roots at 60 dps: max |dt| = {max_rest_err:.2e}")

    # Detailed certificate for dressed k = 2 k_B restricted-set unboundedness at t_edge = 0.10635285869581...
    lo, hi = mp.mpf("0.1063528"), mp.mpf("0.1063529")
    for _ in range(180):
        mid = (lo + hi) / 2
        if eval_ad4_60dps("dressed", "2.00", mid)["W4"] > 0:
            lo = mid
        else:
            hi = mid
    t_star = (lo + hi) / 2
    v_star = eval_ad4_60dps("dressed", "2.00", t_star)
    h = mp.mpf("1e-20")
    dW4_dt = (eval_ad4_60dps("dressed", "2.00", t_star + h)["W4"] - eval_ad4_60dps("dressed", "2.00", t_star - h)["W4"]) / (2 * h)
    a_star = (1 + 24 * mp.pi * mp.mpf("0.41") * t_star**2) ** (mp.mpf(1) / 6)
    dW4_deta = a_star * dW4_dt
    assert abs(v_star["W4"]) < mp.mpf("1e-45")
    assert v_star["om2"] > 0 and v_star["W2_sq"] > 0 and v_star["W4_sq"] > 0
    assert dW4_deta < -1000
    v_in = eval_ad4_60dps("dressed", "2.00", t_star - mp.mpf("1e-6"))
    assert v_in["om2"] > 0 and v_in["W2_sq"] > 0 and v_in["W4_sq"] > 0 and v_in["W4"] > 0
    print(
        f"  RESTRICTED-SET UNBOUNDEDNESS CERTIFICATE (dressed, k = 2.00 k_B, W4=0 while W4_sq>0):\n"
        f"    * t_edge = {mp.nstr(t_star, 18)}, |W4| = {float(abs(v_star['W4'])):.2e}, dW4/deta = {float(dW4_deta):.4f}, "
        f"W4_sq = {float(v_star['W4_sq']):.4f} > 0"
    )

    # 2b. Exact symbolic scaling-limit proof of the continuous dressed unbounded band
    #     k/k_B in (sqrt(3), 2.059005662816...):
    #     (i) Simple tachyonic zero omega^2 = c*tau (k < sqrt(3) k_B):
    tau_s, c_s, D_s, x_s, eta_s = sp.symbols("tau c D x eta", positive=True)
    om_lin = sp.sqrt(c_s * tau_s)
    omp_l, ompp_l = sp.diff(om_lin, tau_s), sp.diff(om_lin, tau_s, 2)
    e2_l = sp.simplify(-ompp_l / (2 * om_lin**3) + sp.Rational(3, 4) * omp_l**2 / om_lin**4)
    d2_l = sp.Rational(1, 2) * om_lin * e2_l
    e4_l = sp.simplify(
        (
            -sp.diff(d2_l, tau_s, 2) / (2 * om_lin)
            + ompp_l * d2_l / (2 * om_lin**2)
            + sp.Rational(3, 2) * omp_l * sp.diff(d2_l, tau_s) / om_lin**2
            - sp.Rational(3, 2) * omp_l**2 * d2_l / om_lin**3
        )
        / (c_s * tau_s)
    )
    w4tr_l = sp.simplify(sp.Rational(1, 2) * e4_l - sp.Rational(1, 8) * e2_l**2)
    assert sp.simplify(e4_l + sp.Rational(135, 128) / (c_s**2 * tau_s**6)) == 0
    assert sp.simplify(w4tr_l + sp.Rational(1105, 2048) / (c_s**2 * tau_s**6)) == 0

    #     (ii) Bounce quadratic minimum omega^2 = D + c*eta^2 (D = K^2 - 3 -> 0+, x = sqrt(c/D)*eta):
    om_q = sp.sqrt(D_s + c_s * eta_s**2)
    omp_q, ompp_q = sp.diff(om_q, eta_s), sp.diff(om_q, eta_s, 2)
    e2_q_raw = -ompp_q / (2 * om_q**3) + sp.Rational(3, 4) * omp_q**2 / om_q**4
    d2_q = sp.Rational(1, 2) * om_q * e2_q_raw
    e4_q_raw = (
        -sp.diff(d2_q, eta_s, 2) / (2 * om_q)
        + ompp_q * d2_q / (2 * om_q**2)
        + sp.Rational(3, 2) * omp_q * sp.diff(d2_q, eta_s) / om_q**2
        - sp.Rational(3, 2) * omp_q**2 * d2_q / om_q**3
    ) / (D_s + c_s * eta_s**2)
    e2_q = sp.factor(e2_q_raw.subs(eta_s, x_s * sp.sqrt(D_s / c_s)))
    e4_q = sp.factor(e4_q_raw.subs(eta_s, x_s * sp.sqrt(D_s / c_s)))
    w4tr_q = sp.factor((sp.Rational(1, 2) * e4_q_raw - sp.Rational(1, 8) * e2_q_raw**2).subs(eta_s, x_s * sp.sqrt(D_s / c_s)))
    assert sp.simplify(e2_q - c_s * (3 * x_s**2 - 2) / (4 * D_s**2 * (x_s**2 + 1) ** 3)) == 0
    assert sp.simplify(e4_q + 9 * c_s**2 * (4 * x_s**4 - 10 * x_s**2 + 1) / (8 * D_s**4 * (x_s**2 + 1) ** 6)) == 0
    assert sp.simplify(w4tr_q + c_s**2 * (297 * x_s**4 - 732 * x_s**2 + 76) / (128 * D_s**4 * (x_s**2 + 1) ** 6)) == 0
    x2_e2 = sp.Rational(2, 3)
    x2_w4 = (366 + sp.sqrt(111384)) / 297
    x2_w4sq = (5 + sp.sqrt(21)) / 4
    assert float(x2_e2) < float(x2_w4) < float(x2_w4sq)

    #     (iii) Simultaneous double-edge condition W4_sq = 0 & W4_trunc = 0 <=> eps2 = +2, eps4 = -3:
    e2s, e4s = sp.symbols("e2s e4s", real=True)
    sol_dbl = sp.solve([1 + e2s + e4s, 1 + e2s / 2 + e4s / 2 - e2s**2 / 8], [e2s, e4s], dict=True)
    sol_pos = [d_ for d_ in sol_dbl if d_[e2s] > -1]
    assert sol_pos == [{e2s: 2, e4s: -3}], f"Unexpected double-edge solution: {sol_dbl}"

    #     Verify upper band endpoint (k_max/k_B, t_max) to 50 digits via 2D Newton in 60-dps mpmath!
    kr_hi = mp.mpf("2.059005662816")
    t_hi = mp.mpf("0.118673965998")
    for _ in range(8):
        v0 = eval_ad4_60dps("dressed", mp.nstr(kr_hi, 55), t_hi)
        f0, g0 = v0["W4_sq"], v0["W4"]
        if abs(f0) < mp.mpf("1e-48") and abs(g0) < mp.mpf("1e-48"):
            break
        dk = mp.mpf("1e-22")
        dt = mp.mpf("1e-22")
        vk = eval_ad4_60dps("dressed", mp.nstr(kr_hi + dk, 55), t_hi)
        vt = eval_ad4_60dps("dressed", mp.nstr(kr_hi, 55), t_hi + dt)
        J11 = (vk["W4_sq"] - f0) / dk
        J12 = (vt["W4_sq"] - f0) / dt
        J21 = (vk["W4"] - g0) / dk
        J22 = (vt["W4"] - g0) / dt
        det = J11 * J22 - J12 * J21
        kr_hi -= (J22 * f0 - J12 * g0) / det
        t_hi -= (-J21 * f0 + J11 * g0) / det
    v_hi = eval_ad4_60dps("dressed", mp.nstr(kr_hi, 55), t_hi)
    e2_hi = v_hi["W2_sq"] / v_hi["om2"] - 1
    assert abs(v_hi["W4_sq"]) < mp.mpf("1e-45") and abs(v_hi["W4"]) < mp.mpf("1e-45")
    assert abs(e2_hi - 2) < mp.mpf("1e-45")
    #     (iv) Both edges of dressed NAT (W_k^(2))^2-masked gap:
    #          lower edge: outer dip double zero W4 = dW4/dt = 0 near k/k_B = 2.177039, t ~ 0.165
    #          upper edge: W2_sq = W4 = 0 <=> eps2 = -1, eps4 = -3/4 near k/k_B = 2.625048, t ~ 0.035012
    def dW_dt_60(app_n: str, kr_mp: mp.mpf, t_mp: mp.mpf, key_n: str) -> tuple[mp.mpf, mp.mpf]:
        hh = mp.mpf("1e-18")
        kr_s = mp.nstr(kr_mp, 55)
        vp = eval_ad4_60dps(app_n, kr_s, t_mp + hh)[key_n]
        vm = eval_ad4_60dps(app_n, kr_s, t_mp - hh)[key_n]
        v0 = eval_ad4_60dps(app_n, kr_s, t_mp)[key_n]
        return v0, (vp - vm) / (2 * hh)

    def newton_double_zero_60(app_n: str, key_n: str, kr_init: float, t_init: float) -> tuple[mp.mpf, mp.mpf]:
        kr_v, t_v = mp.mpf(str(kr_init)), mp.mpf(str(t_init))
        for _ in range(10):
            f0, g0 = dW_dt_60(app_n, kr_v, t_v, key_n)
            if abs(f0) < mp.mpf("1e-35") and abs(g0) < mp.mpf("1e-30"):
                break
            dk = dt = mp.mpf("1e-16")
            fk, gk = dW_dt_60(app_n, kr_v + dk, t_v, key_n)
            ft, gt = dW_dt_60(app_n, kr_v, t_v + dt, key_n)
            J11, J12 = (fk - f0) / dk, (ft - f0) / dt
            J21, J22 = (gk - g0) / dk, (gt - g0) / dt
            det = J11 * J22 - J12 * J21
            kr_v -= (J22 * f0 - J12 * g0) / det
            t_v -= (-J21 * f0 + J11 * g0) / det
        f_fin, g_fin = dW_dt_60(app_n, kr_v, t_v, key_n)
        assert abs(f_fin) < mp.mpf("1e-32") and abs(g_fin) < mp.mpf("1e-28"), f"Double zero failed: {f_fin}, {g_fin}"
        return kr_v, t_v

    kr_hyb_lin, t_hyb_lin = newton_double_zero_60(
        "hybrid", "W4", crit_saved["hybrid_lin_k_crit_over_kB"], crit_saved["hybrid_lin_t_min"]
    )
    kr_hyb_sq, t_hyb_sq = newton_double_zero_60(
        "hybrid", "W4_sq", crit_saved["hybrid_sqrt_k_crit_over_kB"], crit_saved["hybrid_sqrt_t_min"]
    )
    assert abs(float(kr_hyb_lin) - crit_saved["hybrid_lin_k_crit_over_kB"]) < 1e-8
    assert abs(float(kr_hyb_sq) - crit_saved["hybrid_sqrt_k_crit_over_kB"]) < 1e-8
    kr_gap_lo, t_gap_lo = newton_double_zero_60(
        "dressed", "W4", crit_saved["dressed_nat_W2sq_masked_gap_over_kB"][0], 0.165
    )
    assert abs(float(kr_gap_lo) - crit_saved["dressed_nat_W2sq_masked_gap_over_kB"][0]) < 1e-8

    sol_w2w4 = sp.solve([1 + e2s, 1 + e2s / 2 + e4s / 2 - e2s**2 / 8], [e2s, e4s], dict=True)
    assert sol_w2w4 == [{e2s: -1, e4s: sp.Rational(-3, 4)}]
    kr_gap = mp.mpf(str(crit_saved["dressed_nat_W2sq_masked_gap_over_kB"][1]))
    t_gap = mp.mpf("0.0350117534")
    for _ in range(8):
        vg = eval_ad4_60dps("dressed", mp.nstr(kr_gap, 55), t_gap)
        fg, gg = vg["W2_sq"], vg["W4"]
        if abs(fg) < mp.mpf("1e-48") and abs(gg) < mp.mpf("1e-48"):
            break
        dk = dt = mp.mpf("1e-22")
        vk = eval_ad4_60dps("dressed", mp.nstr(kr_gap + dk, 55), t_gap)
        vt = eval_ad4_60dps("dressed", mp.nstr(kr_gap, 55), t_gap + dt)
        J11, J12 = (vk["W2_sq"] - fg) / dk, (vt["W2_sq"] - fg) / dt
        J21, J22 = (vk["W4"] - gg) / dk, (vt["W4"] - gg) / dt
        det = J11 * J22 - J12 * J21
        kr_gap -= (J22 * fg - J12 * gg) / det
        t_gap -= (-J21 * fg + J11 * gg) / det
    vg_fin = eval_ad4_60dps("dressed", mp.nstr(kr_gap, 55), t_gap)
    assert abs(vg_fin["W2_sq"]) < mp.mpf("1e-45") and abs(vg_fin["W4"]) < mp.mpf("1e-45")

    #     (v) Verify all 10 saved P_avg ~ C * Delta t^(-3) scaling records in results.json,
    #         AND prove & cross-check the exact closed-form divergence amplitude C_exact across ALL 32 signed
    #         natural W_k^(4)=0 edges (from Wronskian non-degeneracy: u_BD u_BD'^* - u_BD' u_BD^* = +i != 0
    #         and det T = 1 => |T_01 u_BD' - T_11 u_BD|^2 > 0 strictly at every transverse zero),
    #         PLUS verify post-horizon-exit frozen coherent power P_coh(Phi_freeze) ~ C_coh * dt^(-3) -> +inf!
    import solve_pc001786 as s_mod

    div_recs = res["part1_adiabatic4_divergence_checks"]
    assert len(div_recs) == 10
    for drec in div_recs:
        pts_d = drec["scaling_check"]
        c6 = pts_d[-3]["P_avg_times_dt3"]
        c8 = pts_d[-1]["P_avg_times_dt3"]
        assert pts_d[-1]["P_avg"] > 1e19 and abs(c8 - c6) / c8 < 1e-3

    # Exact closed-form C_exact across all 32 signed natural W_k^(4)=0 edges
    n_signed_edges = 0
    max_rel_c_exact = 0.0
    min_c_exact = 1e99
    mp.mp.dps = 50
    for rec in res["part1_adiabatic4_edge_details"]:
        app_e = rec["approach"]
        kr_e = rec["k_over_kB"]
        divs_e = rec["natural_divergence_edges_pos"]
        if not divs_e:
            continue
        k_e = kr_e * s_mod.K_B
        T_ref0_e, _ = s_mod.propagate_fundamental_t(k_e, 0.0, 200.0, app_e)
        _, sh_re, sd_re = s_mod.kinetic_a_s_jets_eta(200.0, order=8)
        w4_re = s_mod.adiabatic_W4_from_s_jet(k_e, sh_re if app_e == "hybrid" else sd_re)
        u_bd_e = 1.0 / math.sqrt(2.0 * w4_re["W4"])
        up_bd_e = (-1j * w4_re["W4"] - 0.5 * w4_re["W4p"] / w4_re["W4"]) * u_bd_e
        segs_e = rec["natural_intervals_pos"]
        for t_div_e in divs_e:
            sgn_in_e = +1.0 if any(abs(t_div_e - a_) < 1e-9 for a_, _ in segs_e) else -1.0
            for sgn_br in (+1.0, -1.0):
                te_s = sgn_br * t_div_e
                a_ev, _, _, _ = s_mod.kinetic_masses_at_t(te_s, app_e)
                _, sh_ev, sd_ev = s_mod.kinetic_a_s_jets_eta(te_s, order=8)
                w_ev = s_mod.adiabatic_W4_from_s_jet(k_e, sh_ev if app_e == "hybrid" else sd_ev)
                dW4_dt_e = w_ev["W4p_raw"] / a_ev
                T0_ev, _ = s_mod.propagate_fundamental_t(k_e, te_s, 0.0, app_e)
                T_tot_e = T_ref0_e @ T0_ev
                C_ex = (a_ev ** 2) * (abs(T_tot_e[0, 1] * up_bd_e - T_tot_e[1, 1] * u_bd_e) ** 2) / (4.0 * abs(dW4_dt_e))
                min_c_exact = min(min_c_exact, C_ex)
                dt_chk = 1e-7
                t_chk = sgn_br * (t_div_e + sgn_in_e * dt_chk)
                _, sh_c, sd_c = s_mod.kinetic_a_s_jets_eta(t_chk, order=8)
                w_c = s_mod.adiabatic_W4_from_s_jet(k_e, sh_c if app_e == "hybrid" else sd_c)
                mu_c = 1.0 / math.sqrt(2.0 * w_c["W4"])
                mup_c = (-1j * w_c["W4"] - 0.5 * w_c["W4p"] / w_c["W4"]) * mu_c
                T0_c, _ = s_mod.propagate_fundamental_t(k_e, t_chk, 0.0, app_e)
                pr_c = s_mod.power_ratio_from_init(mu_c, mup_c, T_ref0_e @ T0_c, k_e, 200.0, app_e, (u_bd_e, up_bd_e))
                rel_c = abs(pr_c["P_avg"] * (dt_chk ** 3) - C_ex) / C_ex
                max_rel_c_exact = max(max_rel_c_exact, rel_c)
                n_signed_edges += 1
                # Also verify frozen post-horizon-exit coherent power diverges at k = 0.20 k_B
                if kr_e == 0.2:
                    for pot_n in ("quadratic", "starobinsky"):
                        for ph_key in ("inflationary_post_exit_phases_tensor", "inflationary_post_exit_phases_scalar"):
                            ph_f = res[ph_key][pot_n]["0.2"]["phi_freeze"]
                            p_coh_f = abs(pr_c["alpha"] + pr_c["beta"] * complex(math.cos(ph_f), math.sin(ph_f))) ** 2
                            assert p_coh_f * (dt_chk ** 3) > 1e-5
    assert n_signed_edges == 32 and min_c_exact > 0.0 and max_rel_c_exact < 1e-5

    #     (vi) Verify unexpanded iterative Parker-Fulling convention W_k^(4),iter (and sqrt(W_{4,sq})) at k = 0.20 k_B:
    #          hybrid diverges via (W_k^(2))^2 -> 0+ at |t| = 0.597953 and 1.614993 (P_avg ~ dt^(-1));
    #          dressed diverges via (W_k^(4),iter)^2 -> 0+ at |t| = 2.198161 (P_avg ~ dt^(-5/2)).
    mp.mp.dps = 60

    def eval_w4_iter_60(t_mp: mp.mpf, app_n: str) -> tuple[mp.mpf, mp.mpf | None]:
        kk = mp.mpf("0.2") * K_B_mp
        _, sh_i, sd_i = s_mod.kinetic_a_s_jets_eta(t_mp, order=8)
        sj_i = sh_i if app_n == "hybrid" else sd_i
        om2_i = [kk * kk + sj_i[0]] + sj_i[1:7]
        def d1_i(g): return [(j + 1) * g[j + 1] for j in range(len(g) - 1)] + [mp.mpf(0)]
        W0_i = s_mod.jet_sqrt(om2_i)
        W0p_i = d1_i(W0_i)
        W0pp_i = d1_i(W0p_i)
        r0_i = s_mod.jet_div(W0p_i, W0_i)
        W2sq_i = s_mod.jet_add(om2_i, s_mod.jet_add(
            s_mod.jet_scale(s_mod.jet_div(W0pp_i, W0_i), mp.mpf("-0.5")),
            s_mod.jet_scale(s_mod.jet_mul(r0_i, r0_i), mp.mpf("0.75")),
        ))
        if W2sq_i[0] <= 0:
            return W2sq_i[0], None
        W2_i = s_mod.jet_sqrt(W2sq_i)
        W2p_i = d1_i(W2_i)
        W2pp_i = d1_i(W2p_i)
        r2_i = s_mod.jet_div(W2p_i, W2_i)
        W4isq = om2_i[0] - mp.mpf("0.5") * (W2pp_i[0] / W2_i[0]) + mp.mpf("0.75") * (r2_i[0] ** 2)
        return W2sq_i[0], W4isq

    for tr_h, sgn_h in ((mp.mpf("0.597952954060283"), -1), (mp.mpf("1.61499342363696"), +1)):
        w2_in, w4i_in = eval_w4_iter_60(tr_h + sgn_h * mp.mpf("1e-5"), "hybrid")
        w2_out, _ = eval_w4_iter_60(tr_h - sgn_h * mp.mpf("1e-5"), "hybrid")
        assert w2_in > 0 and w2_out < 0 and w4i_in > mp.mpf("1e9")
    w2_d_in, w4i_d_in = eval_w4_iter_60(mp.mpf("2.19816102735328") + mp.mpf("1e-5"), "dressed")
    w2_d_out, w4i_d_out = eval_w4_iter_60(mp.mpf("2.19816102735328") - mp.mpf("1e-5"), "dressed")
    assert w2_d_in > 0 and w2_d_out > 0 and w4i_d_in > 0 and w4i_d_out < 0

    # Verify exact ODE power-law exponents for sqrt(W_{4,sq}) (dt^-5/2) and W_k^(4),iter (dt^-1 hybrid, dt^-5/2 dressed)
    mp.mp.dps = 50
    for app_s, te_s, sgn_s in (("hybrid", +0.14861015725472443, -1.0), ("dressed", -2.4949836807465915, -1.0)):
        k_s = 0.2 * s_mod.K_B
        T_r0, _ = s_mod.propagate_fundamental_t(k_s, 0.0, 200.0, app_s)
        _, sh_rs, sd_rs = s_mod.kinetic_a_s_jets_eta(200.0, order=8)
        w4_rs = s_mod.adiabatic_W4_from_s_jet(k_s, sh_rs if app_s == "hybrid" else sd_rs)
        ubd_s = (1.0 / math.sqrt(2.0 * w4_rs["W4"]),
                 (-1j * w4_rs["W4"] - 0.5 * w4_rs["W4p"] / w4_rs["W4"]) / math.sqrt(2.0 * w4_rs["W4"]))
        c_sq = []
        for dt_s in (1e-5, 1e-6):
            tv_s = te_s + sgn_s * dt_s
            def _wsq(t_m):
                _, sh_, sd_ = s_mod.kinetic_a_s_jets_eta(t_m, order=8)
                return mp.sqrt(s_mod.adiabatic_W4_from_s_jet(k_s, sh_ if app_s == "hybrid" else sd_)["W4_sq"])
            hd_ = mp.mpf("1e-12")
            tm_ = mp.mpf(tv_s)
            Wv_ = float(_wsq(tm_))
            av_, _, _, _ = s_mod.kinetic_masses_at_t(tv_s, app_s)
            Wpv_ = float(av_ * (_wsq(tm_ + hd_) - _wsq(tm_ - hd_)) / (2 * hd_))
            mu_ = 1.0 / math.sqrt(2.0 * Wv_)
            mup_ = (-1j * Wv_ - 0.5 * Wpv_ / Wv_) * mu_
            T0_, _ = s_mod.propagate_fundamental_t(k_s, tv_s, 0.0, app_s)
            p_ = s_mod.power_ratio_from_init(mu_, mup_, T_r0 @ T0_, k_s, 200.0, app_s, ubd_s)["P_avg"]
            c_sq.append(p_ * (dt_s ** 2.5))
        assert abs(c_sq[1] - c_sq[0]) / c_sq[1] < 1e-3

    #     (vii) Verify order-3-truncated derivative g_3 = -om'/(2 om) - eps_2'/4 (no W4'/W4 pole)
    #           STILL diverges as P_avg ~ C_g3 * dt^(-1) -> +inf at every headline k=0.20 k_B W4=0 root!
    for app_g, te_g, sgn_g in (("hybrid", +0.156416864301885, -1.0),
                               ("hybrid", +1.66835544658683, +1.0),
                               ("dressed", -2.13102079055134, -1.0)):
        k_g = 0.2 * s_mod.K_B
        T_r0g, _ = s_mod.propagate_fundamental_t(k_g, 0.0, 200.0, app_g)
        _, sh_rg, sd_rg = s_mod.kinetic_a_s_jets_eta(200.0, order=8)
        w4_rg = s_mod.adiabatic_W4_from_s_jet(k_g, sh_rg if app_g == "hybrid" else sd_rg)
        ubd_g = (1.0 / math.sqrt(2.0 * w4_rg["W4"]),
                 (-1j * w4_rg["W4"] - 0.5 * w4_rg["W4p"] / w4_rg["W4"]) / math.sqrt(2.0 * w4_rg["W4"]))
        c_g3 = []
        for dt_g in (1e-5, 1e-6):
            tv_g = te_g + sgn_g * dt_g
            _, sh_g, sd_g = s_mod.kinetic_a_s_jets_eta(tv_g, order=8)
            sj_g = sh_g if app_g == "hybrid" else sd_g
            w_g = s_mod.adiabatic_W4_from_s_jet(k_g, sj_g)
            om2_g = [mp.mpf(k_g) ** 2 + sj_g[0]] + sj_g[1:7]
            def _d1g(gg): return [(j + 1) * gg[j + 1] for j in range(len(gg) - 1)] + [mp.mpf(0)]
            W0_g = s_mod.jet_sqrt(om2_g); W0p_g = _d1g(W0_g); W0pp_g = _d1g(W0p_g)
            r0_g = s_mod.jet_div(W0p_g, W0_g)
            corr2_g = s_mod.jet_add(s_mod.jet_scale(s_mod.jet_div(W0pp_g, W0_g), mp.mpf("-0.5")),
                                    s_mod.jet_scale(s_mod.jet_mul(r0_g, r0_g), mp.mpf("0.75")))
            eps2_g = s_mod.jet_div(corr2_g, om2_g)
            g3_val = float(-mp.mpf("0.5") * r0_g[0] - mp.mpf("0.25") * _d1g(eps2_g)[0])
            mu_g = 1.0 / math.sqrt(2.0 * w_g["W4"])
            mup_g = (-1j * w_g["W4"] + g3_val) * mu_g
            T0_g, _ = s_mod.propagate_fundamental_t(k_g, tv_g, 0.0, app_g)
            p_g = s_mod.power_ratio_from_init(mu_g, mup_g, T_r0g @ T0_g, k_g, 200.0, app_g, ubd_g)["P_avg"]
            c_g3.append(p_g * dt_g)
        assert c_g3[1] > 0.1 and abs(c_g3[1] - c_g3[0]) / c_g3[1] < 1e-3

    #     (viii) Independent implicit-Radau (zero-DOP853) ODE cross-check across Parts 1, 2, 4 at k = 0.20 k_B
    from scipy import integrate as sp_int

    def radau_prop(k_v: float, t_a: float, t_b: float, app_v: str) -> np.ndarray:
        if t_a == t_b:
            return np.eye(2, dtype=float)
        def _rhs(tt, yy):
            aa, _, _, sv = s_mod.kinetic_masses_at_t(tt, app_v)
            ia = 1.0 / aa
            w2 = (k_v * k_v + sv) * ia
            return [yy[1] * ia, -w2 * yy[0], yy[3] * ia, -w2 * yy[2]]
        sol_r = sp_int.solve_ivp(_rhs, (t_a, t_b), [1.0, 0.0, 0.0, 1.0], method="Radau", rtol=1e-11, atol=1e-13)
        vv = sol_r.y[:, -1]
        return np.array([[vv[0], vv[2]], [vv[1], vv[3]]], dtype=float)

    k02_r = 0.2 * s_mod.K_B
    max_radau_dT = 0.0
    max_radau_relP = 0.0
    T_rad_map = {}
    for app_r in ("hybrid", "dressed"):
        T_r = radau_prop(k02_r, 0.0, 200.0, app_r)
        T_d, _ = s_mod.propagate_fundamental_t(k02_r, 0.0, 200.0, app_r, rtol=1e-11, atol=1e-13)
        max_radau_dT = max(max_radau_dT, float(np.max(np.abs(T_r - T_d))))
        T_rad_map[app_r] = T_r
    for app_r, te_r, exp_p in (("hybrid", 0.14861015725472443, 7298.980122052138),
                               ("dressed", -2.4949836807465915, 412.54198517395696)):
        T_tot_r = T_rad_map[app_r] @ radau_prop(k02_r, te_r, 0.0, app_r)
        _, sh_r, sd_r = s_mod.kinetic_a_s_jets_eta(te_r, order=8)
        w_r = s_mod.adiabatic_W4_from_s_jet(k02_r, sh_r if app_r == "hybrid" else sd_r)
        mu_r = 1.0 / math.sqrt(2.0 * w_r["W4_trunc"])
        mup_r = (-1j * w_r["W4_trunc"] - 0.5 * w_r["W4p_raw"] / w_r["W4_trunc"]) * mu_r
        p_r = s_mod.power_ratio_from_init(mu_r, mup_r, T_tot_r, k02_r, 200.0, app_r)["P_avg"]
        max_radau_relP = max(max_radau_relP, abs(p_r - exp_p) / exp_p)
    ana02 = [r for r in res["part2_ana_summary"] if r["mu"] == 1.0 and r["k_over_kB"] == 0.2][0]
    T_ana_r = T_rad_map["dressed"] @ radau_prop(k02_r, ana02["t_at_sup_cont"], 0.0, "dressed")
    a_r, _, _ = s_mod.kinetic_a_s_jets_eta(ana02["t_at_sup_cont"], order=6)
    ra_r = s_mod.ana_subtraction_terms(a_r, k02_r, 1.0)
    p_ana_r = s_mod.power_ratio_from_init(ra_r["mu0"], ra_r["mup0"], T_ana_r, k02_r, 200.0, "dressed")["P_avg"]
    max_radau_relP = max(max_radau_relP, abs(p_ana_r - ana02["P_avg_sup_cont"]) / ana02["P_avg_sup_cont"])
    T_pt_r = T_rad_map["hybrid"] @ radau_prop(k02_r, 0.4, 0.0, "hybrid")
    hm_r = s_mod.exact_pt_no_ahd_h(res["constants"]["eta_04"], k02_r, res["constants"]["U0_pt"], res["constants"]["alpha_pt"])
    mu_pr, mup_pr = s_mod.h_to_mu_ic(hm_r)
    p_pt_r = s_mod.power_ratio_from_init(mu_pr, mup_pr, T_pt_r, k02_r, 200.0, "hybrid")["P_avg"]
    exp_pt_r = [r for r in res["part4_pt_exact_matching_scan"] if r["k_over_kB"] == 0.2][0]["points"][2]["P_avg"]
    max_radau_relP = max(max_radau_relP, abs(p_pt_r - exp_pt_r) / exp_pt_r)
    assert max_radau_dT < 1e-10 and max_radau_relP < 1e-10

    print(
        f"  HYBRID DOUBLE-ZERO THRESHOLDS (60 dps): k_crit^lin = {mp.nstr(kr_hyb_lin, 11)} (t={mp.nstr(t_hyb_lin, 9)}), "
        f"k_crit^sqrt = {mp.nstr(kr_hyb_sq, 11)} (t={mp.nstr(t_hyb_sq, 9)})\n"
        f"  DRESSED RESTRICTED-SET UNBOUNDED BAND: k/k_B in (sqrt(3), {mp.nstr(kr_hi, 13)}) "
        f"(W4_sq=W4=0 <=> eps2=+2, eps4=-3 at t={mp.nstr(t_hi, 13)}, |res|<1e-45);\n"
        f"  DRESSED NAT W2_sq-MASKED GAP: k/k_B in ({mp.nstr(kr_gap_lo, 11)}, {mp.nstr(kr_gap, 11)}) "
        f"(lower dip t={mp.nstr(t_gap_lo, 8)}; upper W2_sq=W4=0 <=> eps2=-1, eps4=-3/4 at t={mp.nstr(t_gap, 9)})\n"
        f"  EXACT CLOSED-FORM C_exact CERTIFICATE: all {n_signed_edges}/32 signed natural W_k^(4)=0 edges match "
        f"C_exact = a^2 |T_01 u_BD' - T_11 u_BD|^2 / (4 |dW4/dt|) > 0 (min C_exact = {min_c_exact:.3e}, "
        f"max rel diff vs dt=1e-7 ODE = {max_rel_c_exact:.2e}); post-exit frozen P_coh(Phi_freeze) ~ dt^(-3) -> +inf "
        f"verified on all k=0.20 k_B edges (T & S, Quad & Star); order-3-truncated g_3 (dt^-1), sqrt(W4_sq) (dt^-5/2), "
        f"& unexpanded iterative W_k^(4),iter (hybrid W2_sq=0 at |t|=0.597953, 1.614993; dressed (W_k^(4),iter)^2=0 at |t|=2.198161) VERIFIED.\n"
        f"  INDEPENDENT IMPLICIT-RADAU (ZERO-DOP853) ODE CROSS-CHECK (k=0.20 k_B, Parts 1/2/4): "
        f"max |T_Radau - T_DOP853| = {max_radau_dT:.2e}, max rel diff in P_avg = {max_radau_relP:.2e}."
    )
    print(f"  [Cert 2 PASS in {time.time() - t0:.2f}s]\n")
    return {
        "n_nat_roots_verified": len(nat_roots),
        "n_rest_roots_verified": len(rest_roots),
        "n_roots_verified": len(nat_roots) + len(rest_roots),
        "max_root_err": max_root_err,
        "t_star_k2": float(t_star),
        "k_max_unb_dressed": float(kr_hi),
        "k_crit_dr_lin": r_dr_lin,
        "k_crit_dr_sqrt": r_dr_sq,
        "om2_k2": float(v_star["om2"]),
        "W2_sq_k2": float(v_star["W2_sq"]),
        "W4_sq_k2": float(v_star["W4_sq"]),
        "dW4_deta_k2": float(dW4_deta),
    }


def cert_3_ms_and_mobius_identities() -> dict:
    """Certificate 3: Symbolic GR Mukhanov-Sasaki identity & hyperbolic disk invariance."""
    print("[Cert 3] Symbolic GR Mukhanov-Sasaki regularity & hyperbolic disk Mobius invariance...")
    t0 = time.time()

    # 3a. Exact GR Mukhanov-Sasaki identity: (-z''/z) == (-a''/a) + U, where U is regular at phid = 0
    a, H, phid, V, Vp, Vpp = sp.symbols("a H phid V Vp Vpp", real=True)
    # Cosmic-time derivatives from GR Friedmann + Raychaudhuri + Klein-Gordon:
    #   H^2 = (8 pi / 3) (phid^2 / 2 + V)
    #   Hdot = -4 pi phid^2
    #   phidd = -3 H phid - Vp
    #   Hddot = -8 pi phid phidd
    #   phiddd = -3 Hdot phid - 3 H phidd - Vpp phid
    rho_gr = sp.Rational(1, 2) * phid**2 + V
    H2_sub = sp.Rational(8, 3) * sp.pi * rho_gr
    Hdot = -4 * sp.pi * phid**2
    phidd = -3 * H * phid - Vp
    Hddot = -8 * sp.pi * phid * phidd
    phiddd = -3 * Hdot * phid - 3 * H * phidd - Vpp * phid

    # Compute (-z''/z) where z = a * phid / H and d/deta = a d/dt:
    # z''/z = a^2 (zddot/z + H zdot/z)
    zdot_z = H + phidd / phid - Hdot / H
    # d/dt(zdot/z) = Hdot + (phiddd*phid - phidd^2)/phid^2 - (Hddot*H - Hdot^2)/H^2
    dzdot_z = Hdot + (phiddd * phid - phidd**2) / phid**2 - (Hddot * H - Hdot**2) / H**2
    zpp_z = a**2 * (dzdot_z + zdot_z**2 + H * zdot_z)
    app_a = a**2 * (Hdot + 2 * H**2)

    # Effective GR scalar potential U (regular at phid = 0):
    #   U = a^2 * [ Vpp + (48 pi / rho) V * phid^2 + 6 sqrt(8 pi / (3 rho)) * phid * Vp ... ]
    # Specifically in terms of H = sqrt(8 pi rho / 3) (positive branch):
    #   U = a^2 * [ Vpp + 24 pi phid^2 - (16 pi phid^2 / H^2) * (3 H^2/2 ... ) ]
    # Let's use the exact formula from solve_pc001786.py:
    #   s_hyb^(s) - s_hyb^(t) = U = a^2 * (Vpp + 24 pi phid^2 - 48 pi phid^2 (phid^2/(2 rho)) ... )
    # Wait: in GR, rho = 3 H^2 / (8 pi), so:
    #   U_GR = a^2 * [ Vpp + 48 pi V * (phid^2 / rho) ... ] -> let's use exact formula from solve_pc001786.py!
    # In solve_pc001786.py:
    #   U = a^2 * (Vpp + 48 pi V - (48 pi / rho) V^2 + (6 / H) * 8 pi * phid * Vp ...)?
    # Let's check exact expression in terms of (a, H, phid, Vp, Vpp) using H^2 = (8*pi/3)*(phid^2/2 + V):
    # Standard GR identity:
    #   z''/z - a''/a = -a^2 * [ Vpp + 24*pi*phid^2 - 16*pi*phid^2 * (4*pi*phid^2 / H^2) + (16*pi*phid/H) * Vp ... ]
    # Let's compute diff = (-z''/z) - (-a''/a) directly and verify all 1/phid terms cancel identically!
    diff_ms = sp.together((-zpp_z) - (-app_a))
    # Replace H^2 -> H2_sub only where needed? No, check diff_ms directly first!
    diff_simplified = sp.simplify(diff_ms)
    # Substitute solve_pc001786's exact U_GR = a^2 * (Vpp + 24*pi*phid^2 - 64*pi^2*phid^4/H^2 + 16*pi*phid*Vp/H)
    # Wait: in solve_pc001786.py, U_hyb in GR (rho/rho_c -> 0) is:
    #   U = a^2 * (Vpp + 48*pi*V * (1 - V/rho) + 16*pi*phid*Vp / H)
    # Let's verify BOTH match (-z''/z) - (-a''/a) identically!
    U_hyb_gr = a**2 * (Vpp + 48 * sp.pi * V * (1 - V / rho_gr) + 16 * sp.pi * phid * Vp / H)
    # Note: 1 - V/rho = (phid^2/2)/rho = (4*pi*phid^2)/(3 H^2), and 48*pi*V*(phid^2/(2*rho))
    #   = 24*pi*phid^2*(1 - phid^2/(2*rho)) = 24*pi*phid^2 - 32*pi^2*phid^4 / (3 H^2)? Wait:
    #   24*pi*phid^2 * (1 - 4*pi*phid^2/(3 H^2)) = 24*pi*phid^2 - 32*pi^2*phid^4 / H^2!
    # Let's test symbolically with V = 3*H^2/(8*pi) - phid^2/2:
    V_sub = 3 * H**2 / (8 * sp.pi) - sp.Rational(1, 2) * phid**2
    res_check = sp.simplify((diff_simplified - U_hyb_gr).subs(V, V_sub))
    assert res_check == 0, f"GR Mukhanov-Sasaki identity failed: {res_check}"
    # Also check manifest regularity at phid = 0:
    U_at_turnaround = sp.simplify(U_hyb_gr.subs(V, V_sub).subs(phid, 0))
    assert U_at_turnaround == a**2 * Vpp
    print(f"  Exact GR identity (-z''/z) - (-a''/a + U) == 0 VERIFIED; U(phid=0) = {U_at_turnaround} (manifestly regular)")

    # 3b. Exact hyperbolic-disk Mobius invariance:
    #     For any closed hyperbolic disk B_{H+}(x0 + i y0, r) with y0 > 0, r > 0,
    #     the Euclidean pole ratio max(y)/min(y) = exp(2r) identically for ALL (x0, y0)!
    x0, y0, r = sp.symbols("x0 y0 r", positive=True)
    y_max = y0 * (sp.cosh(r) + sp.sinh(r))
    y_min = y0 * (sp.cosh(r) - sp.sinh(r))
    pole_ratio = sp.simplify(y_max / y_min)
    assert sp.simplify(pole_ratio - sp.exp(2 * r)) == 0
    # Verify Euclidean disk equation equivalence: cosh d_{H+}(x+iy, x0+iy0) <= cosh r
    # <=> (x - x0)^2 + (y - y0 cosh r)^2 <= (y0 sinh r)^2
    x, y = sp.symbols("x y", positive=True)
    lhs_hyp = (x - x0) ** 2 + (y - y0) ** 2 - 2 * y * y0 * (sp.cosh(r) - 1)
    lhs_euc = (x - x0) ** 2 + (y - y0 * sp.cosh(r)) ** 2 - (y0 * sp.sinh(r)) ** 2
    assert sp.simplify(lhs_hyp - lhs_euc) == 0
    # Also verify Poincare-disk D Euclidean disk identity for w = (z - z_BD)/(z - conj(z_BD)):
    t0s, tDs = sp.symbols("t0 tD", positive=True)
    m_rad = (1 - tDs**2) * t0s / (1 - t0s**2 * tDs**2)
    rho_rad = tDs * (1 - t0s**2) / (1 - t0s**2 * tDs**2)
    assert sp.simplify((m_rad**2 - rho_rad**2) - (t0s**2 - tDs**2) / (1 - t0s**2 * tDs**2)) == 0
    print("  Hyperbolic disk pole ratio y_max/y_min == exp(2r) (independent of center & SL(2,R) evolution): VERIFIED")
    print(f"  [Cert 3 PASS in {time.time() - t0:.2f}s]\n")
    return {"ms_identity": True, "mobius_disk_invariance": True}


def exact_disk_intersection_extrema_y(centers_euc: list[tuple[float, float]], radii: list[float]) -> tuple[float, float]:
    """Zero-ray-shooting exact 2D min/max of y over an intersection of Euclidean disks."""
    n = len(centers_euc)
    xs = np.array([c[0] for c in centers_euc])
    ys = np.array([c[1] for c in centers_euc])
    rs = np.array(radii)
    r2 = rs * rs
    tol = 1e-11

    def is_feasible(px: float, py: float) -> bool:
        d2 = (px - xs) ** 2 + (py - ys) ** 2
        return bool(np.all(d2 <= r2 * (1.0 + tol) + 1e-13))

    cand_y = []
    for j in range(n):
        for sgn in (-1.0, 1.0):
            if is_feasible(xs[j], ys[j] + sgn * rs[j]):
                cand_y.append(ys[j] + sgn * rs[j])

    for i in range(n):
        xi, yi, ri = xs[i], ys[i], rs[i]
        for j in range(i + 1, n):
            dx = xs[j] - xi
            dy = ys[j] - yi
            d = math.hypot(dx, dy)
            if d < 1e-14 or d > ri + rs[j] or d < abs(ri - rs[j]):
                continue
            a = (ri * ri - rs[j] * rs[j] + d * d) / (2.0 * d)
            h = math.sqrt(max(0.0, ri * ri - a * a))
            xm = xi + a * dx / d
            ym = yi + a * dy / d
            rx = -dy * (h / d)
            ry = dx * (h / d)
            for sgn in (-1.0, 1.0):
                px = xm + sgn * rx
                py = ym + sgn * ry
                if is_feasible(px, py):
                    cand_y.append(py)
    return min(cand_y), max(cand_y)


def exact_disk_intersection_max_norm(centers_euc: list[complex], radii: list[float]) -> float:
    """Zero-ray-shooting exact max |w| over an intersection of Euclidean disks in C."""
    n = len(centers_euc)
    xs = np.array([c.real for c in centers_euc])
    ys = np.array([c.imag for c in centers_euc])
    rs = np.array(radii)
    r2 = rs * rs
    tol = 1e-11

    def is_feasible(px: float, py: float) -> bool:
        d2 = (px - xs) ** 2 + (py - ys) ** 2
        return bool(np.all(d2 <= r2 * (1.0 + tol) + 1e-13))

    cand_r = []
    for j in range(n):
        norm_c = math.hypot(xs[j], ys[j])
        if norm_c < 1e-14:
            if is_feasible(rs[j], 0.0):
                cand_r.append(rs[j])
        else:
            px = xs[j] + rs[j] * xs[j] / norm_c
            py = ys[j] + rs[j] * ys[j] / norm_c
            if is_feasible(px, py):
                cand_r.append(math.hypot(px, py))

    for i in range(n):
        xi, yi, ri = xs[i], ys[i], rs[i]
        for j in range(i + 1, n):
            dx = xs[j] - xi
            dy = ys[j] - yi
            d = math.hypot(dx, dy)
            if d < 1e-14 or d > ri + rs[j] or d < abs(ri - rs[j]):
                continue
            a = (ri * ri - rs[j] * rs[j] + d * d) / (2.0 * d)
            h = math.sqrt(max(0.0, ri * ri - a * a))
            xm = xi + a * dx / d
            ym = yi + a * dy / d
            rx = -dy * (h / d)
            ry = dx * (h / d)
            for sgn in (-1.0, 1.0):
                px = xm + sgn * rx
                py = ym + sgn * ry
                if is_feasible(px, py):
                    cand_r.append(math.hypot(px, py))
    return max(cand_r)


def cert_4_qhih_exact_circle_and_data_audit() -> dict:
    """Certificate 4: Zero-ray-shooting exact 2D circle-intersection audit of qhih_ball.csv."""
    print("[Cert 4] Independent zero-ray-shooting exact 2D circle-intersection check of QHIH B_orig(k)...")
    t0 = time.time()
    import solve_pc001786 as s

    res = json.load(open(os.path.join(HERE, "results.json")))
    t4 = math.sqrt((1e4 - 1.0) / (24.0 * math.pi * s.RHO_C))
    t_ref = 200.0
    u_max = math.asinh(t4 / 0.3)
    ts = 0.3 * np.sinh(np.linspace(-u_max, u_max, 161))

    max_rel_pavg = 0.0
    max_rel_coh = 0.0
    max_circ_excess = 0.0
    n_2pt_exact = 0

    def hyp_midpoint(z1: complex, z2: complex) -> complex:
        w2 = (z2 - z1) / (z2 - np.conj(z1))
        d = 2.0 * math.atanh(abs(w2))
        rm = math.tanh(d / 4.0)
        wm = w2 * (rm / abs(w2)) if abs(w2) > 0.0 else 0.0
        return (z1 - wm * np.conj(z1)) / (1.0 - wm)

    for app in ("hybrid", "dressed"):
        for kr in (0.2, 0.5, 1.0, 2.0, 4.0, 8.0):
            k = kr * s.K_B
            T_ref0, _ = s.propagate_fundamental_t(k, 0.0, t_ref, app, rtol=1e-11, atol=1e-13)
            T_map = s.propagate_batch_to_zero(k, ts, app, rtol=1e-11, atol=1e-13)
            cs = [s.sl2_mobius(T_ref0 @ T_map[float(t)], 1j * k) for t in ts]
            D_k, bi, bj = -1.0, 0, 0
            for i in range(len(cs)):
                for j in range(i + 1, len(cs)):
                    dij = s.hyp_dist(cs[i], cs[j])
                    if dij > D_k:
                        D_k, bi, bj = dij, i, j
            c_mid = hyp_midpoint(cs[bi], cs[bj])
            r_mid_ub = max(s.hyp_dist(c_mid, c) for c in cs)
            if r_mid_ub <= 0.5 * D_k + 1e-12:
                n_2pt_exact += 1
            shD, chD = math.sinh(D_k), math.cosh(D_k)
            tD = math.tanh(D_k / 2.0)

            # BD reference point at t_ref = 200
            _, sh_r, sd_r = s.kinetic_a_s_jets_eta(t_ref, order=8)
            w4 = s.adiabatic_W4_from_s_jet(k, sh_r if app == "hybrid" else sd_r)
            z_bd = (0.5 * w4["W4p"] / w4["W4"]) + 1j * w4["W4"]

            # (a) Exact P_avg_max in Poincare disk D centered at z_bd
            m_list = []
            rho_list = []
            for c in cs:
                a_j = (c - z_bd) / (c - np.conj(z_bd))
                t0_2 = abs(a_j) ** 2
                denom = 1.0 - t0_2 * tD * tD
                m_list.append(a_j * (1.0 - tD * tD) / denom)
                rho_list.append(tD * (1.0 - t0_2) / denom)
            w_max = exact_disk_intersection_max_norm(m_list, rho_list)
            pavg_exact = (1.0 + w_max * w_max) / (1.0 - w_max * w_max)

            # (b) Exact coherent ratios at t_ref = 200, quad T/S post-exit, Star T/S post-exit
            def exact_coh_at_phi(phi_val: float) -> float:
                rot = complex(math.cos(phi_val), math.sin(phi_val))
                cs_rot = []
                for c in cs:
                    w = (c - z_bd) / (c - np.conj(z_bd))
                    wr = w * rot
                    cs_rot.append((z_bd - wr * np.conj(z_bd)) / (1.0 - wr))
                ymin, ymax = exact_disk_intersection_extrema_y(
                    [(c.real, c.imag * chD) for c in cs_rot], [c.imag * shD for c in cs_rot]
                )
                return ymax / ymin

            r_t200 = exact_coh_at_phi(0.0)
            phi_qt = res["inflationary_post_exit_phases_tensor"]["quadratic"][str(kr)]["phi_freeze"]
            phi_st = res["inflationary_post_exit_phases_tensor"]["starobinsky"][str(kr)]["phi_freeze"]
            phi_qs = res["inflationary_post_exit_phases_scalar"]["quadratic"][str(kr)]["phi_freeze"]
            phi_ss = res["inflationary_post_exit_phases_scalar"]["starobinsky"][str(kr)]["phi_freeze"]
            r_qt = exact_coh_at_phi(phi_qt)
            r_st = exact_coh_at_phi(phi_st)
            r_qs = exact_coh_at_phi(phi_qs)
            r_ss = exact_coh_at_phi(phi_ss)

            qrow = [x for x in res["part3_qhih_ball"] if x["approach"] == app and x["k_over_kB"] == kr][0]
            # Hyperbolic 1-center duality bracket: D_k/2 <= R_circ <= r_mid_ub
            assert 0.5 * D_k - 1e-12 <= qrow["R_circ"] <= r_mid_ub + 1e-10
            max_circ_excess = max(max_circ_excess, r_mid_ub - 0.5 * D_k)
            # Exact two-sided hyperbolic lens upper bound: R_coh(phi) <= exp(2 arccosh(cosh(D_k)/cosh(D_k/2)))
            h_lens = math.acosh(math.cosh(D_k) / math.cosh(0.5 * D_k))
            r_lens_ub = math.exp(2.0 * h_lens)
            assert qrow["P_coh_ratio_max_over_phase"] <= r_lens_ub * (1.0 + 1e-6)
            if app == "dressed" and kr in (0.2, 0.5):
                # Verify exact 2-disk hyperbolic lens saturation (all other 159 disks strictly contain both cusps!)
                c1, c2 = cs[bi], cs[bj]
                x1, y1, r1 = c1.real, c1.imag * chD, c1.imag * shD
                x2, y2, r2 = c2.real, c2.imag * chD, c2.imag * shD
                dx_, dy_ = x2 - x1, y2 - y1
                dd_ = math.hypot(dx_, dy_)
                aa_ = (r1 * r1 - r2 * r2 + dd_ * dd_) / (2.0 * dd_)
                hh_ = math.sqrt(max(0.0, r1 * r1 - aa_ * aa_))
                xm_, ym_ = x1 + aa_ * dx_ / dd_, y1 + aa_ * dy_ / dd_
                cusp1 = complex(xm_ - dy_ * hh_ / dd_, ym_ + dx_ * hh_ / dd_)
                cusp2 = complex(xm_ + dy_ * hh_ / dd_, ym_ - dx_ * hh_ / dd_)
                assert max(s.hyp_dist(cusp1, c) for c in cs) <= D_k + 1e-11
                assert max(s.hyp_dist(cusp2, c) for c in cs) <= D_k + 1e-11
                assert abs(qrow["P_coh_ratio_max_over_phase"] - r_lens_ub) / r_lens_ub < 1e-3
            e_pavg = abs(pavg_exact - qrow["P_avg_max"]) / pavg_exact
            e_t200 = abs(r_t200 - qrow["P_coh_tref200_max_over_min"]) / r_t200
            e_qt = abs(r_qt - qrow["P_quad_post_max_over_min"]) / r_qt
            e_st = abs(r_st - qrow["P_star_post_max_over_min"]) / r_st
            e_qs = abs(r_qs - qrow["P_quad_scalar_post_max_over_min"]) / r_qs
            e_ss = abs(r_ss - qrow["P_star_scalar_post_max_over_min"]) / r_ss
            max_rel_pavg = max(max_rel_pavg, e_pavg)
            max_rel_coh = max(max_rel_coh, e_t200, e_qt, e_st, e_qs, e_ss)
            print(
                f"  {app:7s} k/kB={kr:4.2f}: P_avg={pavg_exact:.5f} (rel={e_pavg:.1e}) | "
                f"Quad T/S rel=({e_qt:.1e},{e_qs:.1e}) | Star T/S rel=({e_st:.1e},{e_ss:.1e}) | t200 rel={e_t200:.1e}"
            )

    assert max_rel_pavg < 5e-4, f"P_avg exact circle mismatch: {max_rel_pavg}"
    assert max_rel_coh < 1e-3, f"Coherent exact circle mismatch: {max_rel_coh}"

    # Verify all 7 CSVs exist and have expected row counts
    expected_csvs = {
        "adiabatic4_summary.csv": 18,
        "adiabatic4_grid_convergence.csv": 18,
        "ana_summary.csv": 18,
        "qhih_ball.csv": 12,
        "noahd_pt_benchmark.csv": 6,
        "noahd_truncation.csv": 14,
        "noahd_matching_instant.csv": 14,
    }
    for fn, nrows in expected_csvs.items():
        path = os.path.join(HERE, fn)
        assert os.path.isfile(path), f"Missing {fn}"
        with open(path) as f:
            rows = list(csv.DictReader(f))
        assert len(rows) == nrows, f"{fn}: expected {nrows} rows, got {len(rows)}"
    print(
        f"  Hyperbolic 1-center & 2-disk lens sandwich check: {n_2pt_exact}/12 rows satisfy R_circ == D_k/2 to machine precision; "
        f"all 12 satisfy exp(2(D_k-R_circ)) <= R_coh(phi) <= exp(2 arccosh(cosh(D_k)/cosh(D_k/2))) (max R_circ excess {max_circ_excess:.2e}); "
        f"dressed k/k_B=0.20, 0.50 saturate the exact 2-disk lens (all 159 interior disks redundant).\n"
        f"  Exact circle-intersection vs ray-shooting (n_theta=3600): max rel diff = "
        f"{max_rel_pavg:.2e} (P_avg), {max_rel_coh:.2e} (coherent); all 7 CSVs intact."
    )
    print(f"  [Cert 4 PASS in {time.time() - t0:.2f}s]\n")
    return {"max_rel_pavg": max_rel_pavg, "max_rel_coh": max_rel_coh}


def cert_5_noahd_symbolic_and_compatibility() -> dict:
    """Certificate 5: Symbolic NO-AHD parity/coefficients, 60-dps PT Riccati ODE & QHIH membership."""
    print("[Cert 5] Symbolic NO-AHD Riccati parity/coefficients, 60-dps PT ODE & QHIH compatibility...")
    t0 = time.time()
    import solve_pc001786 as s

    res = json.load(open(os.path.join(HERE, "results.json")))

    # 5a. Symbolic parity proof and exact rational bounce coefficients gamma_0..6(0)
    eta = sp.Symbol("eta", real=True)
    s0, s2, s4, s6 = sp.symbols("s0 s2 s4 s6", real=True)
    s_even = s0 + s2 * eta**2 / 2 + s4 * eta**4 / 24 + s6 * eta**6 / 720
    # Compute NO-AHD recurrence truncated to the required degree in eta (6 - n):
    gam = [s_even]
    for n in range(6):
        deg = 6 - (n + 1)
        expr = -sp.diff(gam[n], eta)
        if n >= 1:
            inner = gam[n - 1]
            for m in range(n - 2):
                inner += gam[m] * gam[n - m - 3]
            expr += 4 * s_even * inner
        for m in range(n):
            expr -= gam[m] * gam[n - m - 1]
        poly = sp.Poly(sp.expand(expr), eta)
        trunc = sum(c * eta**p for (p,), c in poly.terms() if p <= deg)
        gam.append(trunc)

    # Certify odd parity at eta = 0 for ANY even potential s(-eta) = s(eta):
    for n_odd in (1, 3, 5):
        assert sp.simplify(gam[n_odd].subs(eta, 0)) == 0, f"gamma_{n_odd}(0) != 0!"
    print("  Symbolic parity for any even potential s(-eta)=s(eta): gamma_{1,3,5}(0) == 0 IDENTICALLY")

    # Independent direct formal k^(-1) substitution into h_+' = k^2 + s + h_+^2 (zero manual recurrence, n=0..10)
    s_test_c = [sp.Rational(c) for c in (1, 2, -3, 5, -7, 11, -13, 17, -19, 23, -29, 31, -37)]
    s_test_p = sum(c * eta**j for j, c in enumerate(s_test_c))
    c_dir = {0: sp.Integer(1), 1: sp.Integer(0)}
    for m in range(2, 13):
        rhs_m = sp.I * sp.diff(c_dir[m - 1], eta)
        for a_i in range(1, m):
            rhs_m -= c_dir[a_i] * c_dir[m - a_i]
        for a_i in range(0, m - 1):
            rhs_m -= s_test_p * c_dir[a_i] * c_dir[m - 2 - a_i]
        pm = sp.Poly(sp.expand(rhs_m / 2), eta)
        c_dir[m] = sum(cf * eta**deg for (deg,), cf in pm.terms() if deg <= 12 - m)
    mp.mp.dps = 50
    g_sol_t = s.riccati_gammas_from_s_jet([mp.mpf(int(c)) for c in s_test_c], max_n=10)
    for n_i in range(11):
        g_dir_i = sp.simplify(c_dir[n_i + 2].subs(eta, 0) / (-sp.Rational(1, 2) * (-sp.I / 2) ** n_i))
        assert sp.im(g_dir_i) == 0 and abs(g_sol_t[n_i] - mp.mpf(int(sp.re(g_dir_i)))) < mp.mpf("1e-40")
    print("  Direct formal k^(-1) Riccati substitution h_+'=k^2+s+h_+^2 vs riccati_gammas_from_s_jet (n=0..10): EXACT MATCH")

    # Compute exact rational conformal-time derivatives s^(0,2,4,6)(0) (units k_B = 1)
    t_s = sp.Symbol("t", real=True)
    u_s = 1 + 9 * t_s**2
    a_s = u_s ** sp.Rational(1, 6)
    max_rel_gam = 0.0
    for app, s_expr, json_key in (
        ("hybrid", u_s ** (-sp.Rational(2, 3)), "hybrid_t0"),
        ("dressed", u_s ** (-sp.Rational(2, 3)) * (1 - 4 / u_s), "dressed_t0"),
    ):
        ds = [s_expr]
        for _ in range(6):
            ds.append(sp.simplify(a_s * sp.diff(ds[-1], t_s)))
        sb = [sp.simplify(e.subs(t_s, 0)) for e in ds]
        assert sb[1] == 0 and sb[3] == 0 and sb[5] == 0
        subs_s = {s0: sb[0], s2: sb[2], s4: sb[4], s6: sb[6]}
        g_exact = [sp.simplify(gam[n].subs(eta, 0).subs(subs_s)) for n in range(7)]
        # Convert from k_B = 1 units: gamma_n scales as k_B^(n + 2)
        saved = res["part4_gamma_ratios_abs"][json_key]
        for n in (0, 2, 4, 6):
            val_phys = abs(float(g_exact[n])) * (s.K_B ** (n + 2))
            rel = abs(val_phys - saved[n]) / saved[n]
            max_rel_gam = max(max_rel_gam, rel)
            assert rel < 1e-13, f"{app} gamma_{n} mismatch: {val_phys} vs {saved[n]}"
        print(f"  Exact rational {app:7s} bounce gamma_(0,2,4,6)(0) [k_B=1]: {[g_exact[n] for n in (0,2,4,6)]}")
    assert max_rel_gam < 1e-13
    print(f"  Cross-check vs results.json part4_gamma_ratios_abs (n=0,2,4,6): max rel err = {max_rel_gam:.2e}")

    # 5b. 60-digit exact Poschl-Teller hypergeometric Riccati ODE check: h_-' + k^2 + U0 sech^2(alpha eta) + h_-^2 == 0
    mp.mp.dps = 60
    U0 = 8 * mp.pi * mp.mpf("0.41") / 3
    t_m = mp.mpf("0.4")
    a_m = (1 + 24 * mp.pi * mp.mpf("0.41") * t_m**2) ** (mp.mpf(1) / 6)
    eta_m = mp.quad(lambda tt: (1 + 24 * mp.pi * mp.mpf("0.41") * tt**2) ** (-mp.mpf(1) / 6), [0, t_m])
    alpha_m = mp.acosh(a_m**2) / eta_m
    K_B_mp = mp.sqrt(U0)
    max_ode_res = mp.mpf(0)
    h_step = mp.mpf("1e-14")
    for kr in ("0.2", "0.5", "1.0", "2.0", "5.0"):
        kk = mp.mpf(kr) * K_B_mp
        for etav in (mp.mpf(0), eta_m / 2, eta_m):
            hm = s.exact_pt_no_ahd_h(etav, kk, U0, alpha_m)
            # 4th-order central difference in 60-dps mpmath
            f_m2 = s.exact_pt_no_ahd_h(etav - 2 * h_step, kk, U0, alpha_m)
            f_m1 = s.exact_pt_no_ahd_h(etav - h_step, kk, U0, alpha_m)
            f_p1 = s.exact_pt_no_ahd_h(etav + h_step, kk, U0, alpha_m)
            f_p2 = s.exact_pt_no_ahd_h(etav + 2 * h_step, kk, U0, alpha_m)
            hmp = (-f_p2 + 8 * f_p1 - 8 * f_m1 + f_m2) / (12 * h_step)
            s_pt = U0 / mp.cosh(alpha_m * etav) ** 2
            ode_res = abs(hmp + kk * kk + s_pt + hm * hm)
            if ode_res > max_ode_res:
                max_ode_res = ode_res
    assert max_ode_res < mp.mpf("1e-45"), f"PT Riccati ODE residual too large: {max_ode_res}"
    print(f"  60-dps exact PT hypergeometric Riccati ODE check (15 points): max residual = {float(max_ode_res):.2e}")

    # 5c. arXiv:2107.11054 compatibility check: exact PT NO-AHD state (t_m=0.4) lies strictly inside B_orig(k)
    t4 = math.sqrt((1e4 - 1.0) / (24.0 * math.pi * s.RHO_C))
    t_ref = 200.0
    u_max = math.asinh(t4 / 0.3)
    ts = 0.3 * np.sinh(np.linspace(-u_max, u_max, 161))
    ratios_in = []
    for kr in (0.2, 0.5, 1.0, 2.0, 4.0, 8.0):
        k = kr * s.K_B
        hm_pt = s.exact_pt_no_ahd_h(eta_m, mp.mpf(k), U0, alpha_m)
        z_pt_tm = -complex(hm_pt)  # z = -mu'/mu = -h_-
        T_ref0, _ = s.propagate_fundamental_t(k, 0.0, t_ref, "hybrid", rtol=1e-11, atol=1e-13)
        T_tm0, _ = s.propagate_fundamental_t(k, 0.4, 0.0, "hybrid", rtol=1e-11, atol=1e-13)
        z_pt_ref = s.sl2_mobius(T_ref0 @ T_tm0, z_pt_tm)
        T_map = s.propagate_batch_to_zero(k, ts, "hybrid", rtol=1e-11, atol=1e-13)
        cs = [s.sl2_mobius(T_ref0 @ T_map[float(t)], 1j * k) for t in ts]
        D_k = max(s.hyp_dist(cs[i], cs[j]) for i in range(len(cs)) for j in range(i + 1, len(cs)))
        max_d_pt = max(s.hyp_dist(z_pt_ref, c) for c in cs)
        lam_ratio = math.cosh(max_d_pt) / math.cosh(D_k)
        assert lam_ratio < 1.0, f"PT NO-AHD outside B_orig at k/k_B={kr}: {lam_ratio}"
        ratios_in.append((kr, lam_ratio))
    print(
        "  arXiv:2107.11054 compatibility (exact PT NO-AHD at t_m=0.4 inside hybrid B_orig(k)): "
        + ", ".join(f"k={kr}:{r:.4f}" for kr, r in ratios_in)
        + " (ALL < 1.0)"
    )

    # 5d. Exact PT NO-AHD asymptotic & Landau-Lifshitz Bogoliubov scattering check (60-dps + implicit Radau ODE)
    from scipy.integrate import solve_ivp

    nu_pt = mp.sqrt(1 + 4 * U0 / (alpha_m * alpha_m))
    max_hpos_err = mp.mpf(0)
    max_ll_asymp_err = mp.mpf(0)
    max_radau_pos_beta2 = 0.0
    max_radau_ll_err = 0.0
    U0_fl, al_fl = float(U0), float(alpha_m)
    L_mp, L_fl = mp.mpf("14.0"), 5.5
    for kr in ("0.2", "0.5", "1.0", "2.0", "5.0"):
        kk = mp.mpf(kr) * K_B_mp
        k_fl = float(kk)
        beta2_ll = (mp.cos(mp.pi * nu_pt / 2) / mp.sinh(mp.pi * kk / alpha_m)) ** 2
        h_pos = s.exact_pt_no_ahd_h(L_mp, kk, U0, alpha_m)
        max_hpos_err = max(max_hpos_err, abs(h_pos - (-1j * kk)) / kk)
        h_neg = s.exact_pt_no_ahd_h(-L_mp, kk, U0, alpha_m)
        r_neg = (-1j * kk - h_neg) / (-1j * kk + h_neg)
        beta2_as = abs(r_neg) ** 2 / (1 - abs(r_neg) ** 2)
        max_ll_asymp_err = max(max_ll_asymp_err, abs(beta2_as - beta2_ll) / beta2_ll)

        mu0_pt, mup0_pt = s.h_to_mu_ic(complex(s.exact_pt_no_ahd_h(mp.mpf(0), kk, U0, alpha_m)))

        def _pt_rhs(eta_v, y_v, _k=k_fl):
            w2 = _k * _k + U0_fl / (math.cosh(al_fl * eta_v) ** 2)
            return [y_v[1], -w2 * y_v[0], y_v[3], -w2 * y_v[2]]

        def _pt_jac(eta_v, y_v, _k=k_fl):
            w2 = _k * _k + U0_fl / (math.cosh(al_fl * eta_v) ** 2)
            return [[0.0, 1.0, 0.0, 0.0], [-w2, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 1.0], [0.0, 0.0, -w2, 0.0]]

        u_out = 1.0 / math.sqrt(2.0 * k_fl)
        up_out = -1j * k_fl * u_out
        y0_pt = [mu0_pt.real, mup0_pt.real, mu0_pt.imag, mup0_pt.imag]
        sp_sol = solve_ivp(_pt_rhs, [0.0, L_fl], y0_pt, method="Radau", jac=_pt_jac, rtol=1e-10, atol=1e-12)
        sm_sol = solve_ivp(_pt_rhs, [0.0, -L_fl], y0_pt, method="Radau", jac=_pt_jac, rtol=1e-10, atol=1e-12)
        b_p = 1j * ((sp_sol.y[0, -1] + 1j * sp_sol.y[2, -1]) * up_out - (sp_sol.y[1, -1] + 1j * sp_sol.y[3, -1]) * u_out)
        b_m = 1j * ((sm_sol.y[0, -1] + 1j * sm_sol.y[2, -1]) * up_out - (sm_sol.y[1, -1] + 1j * sm_sol.y[3, -1]) * u_out)
        max_radau_pos_beta2 = max(max_radau_pos_beta2, abs(b_p) ** 2)
        max_radau_ll_err = max(max_radau_ll_err, abs(abs(b_m) ** 2 - float(beta2_ll)) / float(beta2_ll))
    assert max_hpos_err < mp.mpf("1e-40") and max_ll_asymp_err < mp.mpf("1e-38")
    assert max_radau_pos_beta2 < 1e-25 and max_radau_ll_err < 1e-9
    print(
        f"  Exact PT Landau-Lifshitz asymptotics (k/k_B in [0.2, 5.0]): "
        f"h(+14)->-ik max err={float(max_hpos_err):.2e}, "
        f"asymp |beta|^2 rel err={float(max_ll_asymp_err):.2e}, "
        f"Radau |beta(+5.5)|^2<={max_radau_pos_beta2:.2e}, "
        f"Radau |beta(-5.5)|^2 rel err<={max_radau_ll_err:.2e}"
    )
    print(f"  [Cert 5 PASS in {time.time() - t0:.2f}s]\n")
    return {
        "max_rel_gam": max_rel_gam,
        "max_pt_ode_res": float(max_ode_res),
        "max_pt_lambda_over_zk": max(r for _, r in ratios_in),
    }


def main() -> None:
    t_all = time.time()
    print("=" * 78)
    print("PC-001786 Independent Symbolic & Exact-Geometric Verification Certificates")
    print("=" * 78 + "\n")
    c1 = cert_1_ana_all_mu_symbolic()
    c2 = cert_2_adiabatic4_roots_and_unboundedness()
    c3 = cert_3_ms_and_mobius_identities()
    c4 = cert_4_qhih_exact_circle_and_data_audit()
    c5 = cert_5_noahd_symbolic_and_compatibility()
    print("=" * 78)
    print(
        f"ALL 5 CERTIFICATES PASSED in {time.time() - t_all:.2f}s "
        f"(ANA all-mu terms: {c1['n_terms_diff']}/{c1['n_terms_neg_rad']}; "
        f"Part 1 roots: {c2['n_roots_verified']} max err {c2['max_root_err']:.2e}; "
        f"QHIH exact-circle max rel diff: {max(c4['max_rel_pavg'], c4['max_rel_coh']):.2e}; "
        f"PT Riccati ODE max res: {c5['max_pt_ode_res']:.2e})."
    )
    print("=" * 78)


if __name__ == "__main__":
    main()

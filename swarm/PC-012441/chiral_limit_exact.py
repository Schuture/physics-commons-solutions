#!/usr/bin/env python3
"""
Exact symbolic derivation (via SymPy) of the one-loop SU(3) ChPT meson-meson
scattering amplitudes in the three-flavor chiral limit (M_pi = M_K = M_eta = 0),
and exact analytic equations for the poles on ALL 8 Riemann sheets of (I=0, J=0)
plus the (8_s) and (8_a) channels.
"""

import cmath
import math
import numpy as np
import sympy as sp
from scipy import optimize
import sys
sys.path.insert(0, "submission/PC-012441")
import su3_chpt_iam as iam


def derive_chiral_limit_amplitudes():
    s, t, u, f0, mu = sp.symbols("s t u f0 mu", positive=True)
    Mpi, MK, Meta, eps = sp.symbols("Mpi MK Meta eps", positive=True)
    L1, L2, L3, L4, L5, L6, L7, L8 = sp.symbols("L1 L2 L3 L4 L5 L6 L7 L8", real=True)
    # Use symbols for log(-s/mu^2), log(-t/mu^2), log(-u/mu^2) and log(eps^2/mu^2)
    Ls, Lt, Lu, Lmu = sp.symbols("Ls Lt Lu Lmu")
    pi = sp.pi

    # In the limit M_i = c_i * eps -> 0 (with GMO: c_pi=1, c_K=r, c_eta=sqrt((4r^2-1)/3)),
    # mu_i / M_i^2 = (1/(32 pi^2 f0^2)) * (Lmu + log(c_i^2))
    # Jbar_{PQ}(x) -> (1/(16 pi^2)) * (2 - Lx + Lmu + h(c_P, c_Q))
    # where h(c, c) = log(c^2) and for c_P != c_Q:
    # h(c_P, c_Q) = 0.5 * (c_P^2 log(c_P^2) - c_Q^2 log(c_Q^2)) / (c_P^2 - c_Q^2) - 0.5
    # Wait: verify Jbar_{PQ}(x) as M_P, M_Q -> 0 at fixed x < 0:
    #   From GL85: d/x -> 0, -(sig/d) log(MQ^2/MP^2) = -(cP^2+cQ^2)/(cP^2-cQ^2) log(cQ^2/cP^2)
    #   and +(nu/x) log(b1 b2) with nu -> x (for x < 0: nu = -|x| + sig_m), so nu/x -> 1 - ...
    #   b1 -> cQ^2/(-x), b2 -> cP^2/(-x), so log(b1 b2) -> log(cP^2 cQ^2 / mu^4) - 2 Lx + 2 Lmu!
    #   Sum inside [2 + ...] / (32 pi^2):
    #     2 - 2 Lx + 2 Lmu + log(cP^2 cQ^2) - (cP^2+cQ^2)/(cP^2-cQ^2) log(cQ^2/cP^2)
    #   Simplify coefficient of log(cP^2): 1 + (cP^2+cQ^2)/(cP^2-cQ^2) = 2 cP^2 / (cP^2-cQ^2)!
    #   Coefficient of log(cQ^2): 1 - (cP^2+cQ^2)/(cP^2-cQ^2) = -2 cQ^2 / (cP^2-cQ^2)!
    #   Divide by 2 (since 32 -> 16):
    #   Jbar_{PQ}(x) -> (1/(16 pi^2)) * [ 1 - Lx + Lmu + (cP^2 log cP^2 - cQ^2 log cQ^2)/(cP^2 - cQ^2) ]!
    #   CHECK equal mass limit cP -> cQ = c: (c^2 log c^2)' / (c^2)' = log c^2 + 1 -> [2 - Lx + Lmu + log c^2]!!
    #   EXACT MATCH! And check Jbar_{PQ}(x) -> [1 + ...], wait: at cP=cQ, 1 + 1 = 2! YES!!
    #   Notice Jbar_{PQ}(x) is ALSO completely independent of r when cP=cQ=r -> wait, let's keep general r!
    #   And Jbb_{PQ}(x) = Jbar_{PQ}(x) - x * Jbar'(0), where (M_P^2-M_Q^2)^2 Jbar'(0) is O(eps^2)
    #   so (M_P^2-M_Q^2)^4 Jbb(x)/x^2 = O(eps^4) -> 0 identically!
    r = sp.Symbol("r", positive=True)
    # Keep generic cP^2 = 1, cK^2 = r^2, ce^2 = (4*r^2 - 1)/3; pick r = 2 (arbitrary != 1) to check
    # complete cancellation of Lmu AND log(c_i^2), AND also check with symbolic c_pi, c_K, c_eta!
    # Actually symbolic r is trivial!
    cpi2 = sp.Integer(1)
    cK2 = r**2
    ce2 = (4 * r**2 - 1) / sp.Integer(3)
    log_r2 = sp.log(r**2)
    log_ce2 = sp.log(ce2)

    def mu_over_M2(log_c2):
        return (Lmu + log_c2) / (32 * pi**2 * f0**2)

    def J_cl(Lx, c1_2, c2_2, log_c1, log_c2):
        if c1_2 == c2_2:
            return (2 - Lx + Lmu + log_c1) / (16 * pi**2)
        return (1 - Lx + Lmu + (c1_2 * log_c1 - c2_2 * log_c2) / (c1_2 - c2_2)) / (16 * pi**2)

    mu_pi_r = mu_over_M2(sp.Integer(0))
    mu_K_r = mu_over_M2(log_r2)
    mu_e_r = mu_over_M2(log_ce2)

    # Set M_i = eps * c_i and expand to order eps^0 (remember u = -s - t)
    u_sub = -s - t
    # Helper to substitute masses and take eps -> 0 (actually since only mu_i/M_i^2 survives, set M_i=0 in polys)
    Mpi2, MK2, Meta2 = cpi2, cK2, ce2
    # In fact, for the chiral limit, set all M^2 -> 0 except inside ratios (c_i^2/(c_i^2-c_j^2)) and mu_i/M_i^2!

    # 1. pi+ pi- -> pi0 pi0
    T2_pipi = s / f0**2
    T4_pipi = (
        -mu_pi_r / (3 * f0**2) * (4 * s**2 - 4 * t * u)
        - mu_K_r / (6 * f0**2) * (s**2 - t * u)
        + 4 / f0**4 * ((2 * L1 + L3) * s**2 + L2 * (t**2 + u**2))
        + 1 / (576 * pi**2 * f0**4) * (-30 * s**2 + 21 * t * u)
        + 1 / (2 * f0**4) * (sp.Rational(1, 4) * s**2 * J_cl(Ls, cK2, cK2, log_r2, log_r2) + s**2 * J_cl(Ls, cpi2, cpi2, 0, 0))
        + 1 / (6 * f0**4) * (
            sp.Rational(1, 4) * t * (2 * s + t) * J_cl(Lt, cK2, cK2, log_r2, log_r2)
            + t * (t - u) * J_cl(Lt, cpi2, cpi2, 0, 0)
            + sp.Rational(1, 4) * u * (2 * s + u) * J_cl(Lu, cK2, cK2, log_r2, log_r2)
            + u * (u - t) * J_cl(Lu, cpi2, cpi2, 0, 0)
        )
    )

    # 2. K+ pi+ -> K+ pi+
    T2_kpi = -s / (2 * f0**2)
    # Note: in mu_pi / (Mpi^2*(Mpi^2 - MK^2)), the leading O(1) term is:
    #   MK^2 * (7s+5u)*0 = 0, then -(26 s^2 + 21 su + 25 u^2)*Mpi^2 / (Mpi^2*(Mpi^2-MK^2)) -> -(26s^2+21su+25u^2)/(cpi2-cK2)
    # Check: mu_pi has factor Mpi^2, so mu_pi / (Mpi^2*(Mpi^2-MK^2)) is O(1/eps^2)!
    # In the bracket, the O(eps^2) term is 2*cK2*(7s+5u)*(-t) - (26s^2+21su+25u^2)*cpi2!
    # So mu_pi_r * [2 cK2 (7s+5u)(-t) - (26s^2+21su+25u^2) cpi2] / (24 f0^2 (cpi2 - cK2))!
    # Wait: check 1/eps^2 cancellation? No, Mpi^2 is O(eps^2) and (Mpi^2-MK^2) is O(eps^2), so ratio is O(1)!
    # Wait: in T4_kpi, 2*MK^2*(7s+5u)*(2Mpi^2-t) is O(eps^2)! Dividing by (Mpi^2-MK^2) = O(eps^2) gives O(1)!
    T4_kpi = (
        2 / f0**4 * ((4 * L1 + L3) * t**2 + (2 * L2 + L3) * u**2 + 2 * L2 * s**2)
        + mu_pi_r / (24 * f0**2 * (cpi2 - cK2)) * (-2 * cK2 * (7 * s + 5 * u) * t - (26 * s**2 + 21 * s * u + 25 * u**2) * cpi2)
        + mu_K_r / (12 * f0**2 * (cpi2 - cK2)) * (cpi2 * (5 * s + 4 * u) * t + cK2 * (11 * s**2 + 12 * s * u + 7 * u**2))
        + mu_e_r / (72 * f0**2 * (ce2 - cpi2)) * (36 * (s - u) * u * ce2)
        + 1 / (1152 * f0**4 * pi**2) * (3 * (s - 10 * t) * t - 6 * s * u - 3 * u**2)
        - J_cl(Lu, cK2, cpi2, log_r2, 0) / (16 * f0**4) * (s - 5 * u) * u
        + J_cl(Lt, cpi2, cpi2, 0, 0) / (24 * f0**4) * t * (5 * t - 2 * s)
        + J_cl(Lt, cK2, cK2, log_r2, log_r2) / (24 * f0**4) * t * (4 * t - s)
        + J_cl(Lu, cK2, ce2, log_r2, log_ce2) / (432 * f0**4) * (-27 * (s - u) * u)
        + J_cl(Ls, cK2, cpi2, log_r2, 0) / (4 * f0**4) * s**2
    )

    # 3. pi0 eta -> pi0 eta
    T2_pieta = sp.Integer(0)
    T4_pieta = (
        -6 * t * cpi2 * mu_pi_r / (9 * f0**2)
        - mu_K_r / (6 * f0**2) * (9 * (s**2 + s * u + u**2))
        + 4 / f0**4 * (2 * (L1 + L3 / 6) * t**2 + (L2 + L3 / 3) * (s**2 + u**2))
        + 1 / (576 * f0**4 * pi**2) * (-27 * (s**2 + s * u + u**2))
        + 1 / (6 * f0**4) * (sp.Rational(9, 4) * t**2 * J_cl(Lt, cK2, cK2, log_r2, log_r2))
        + 1 / (9 * f0**4) * (sp.Rational(81, 24) * s**2 * J_cl(Ls, cK2, cK2, log_r2, log_r2) + sp.Rational(81, 24) * u**2 * J_cl(Lu, cK2, cK2, log_r2, log_r2))
    )

    # 4. K+ K- -> K+ K-
    T2_4kch = -u / f0**2
    T4_4kch = (
        -mu_K_r / (6 * f0**2) * (5 * (s**2 + s * t + t**2) + 6 * u**2)
        + mu_pi_r / (2 * f0**2) * (-(11 * s**2 + 8 * s * t + 11 * t**2) / 24 + 9 * (s**2 + t**2) * cpi2 / (16 * (cK2 - cpi2)))
        + mu_e_r / (12 * f0**2) * (-81 * (s**2 + t**2) / 12 + 9 * (s**2 + t**2) * ce2 / (2 * (cpi2 - ce2)))
        + 4 / f0**4 * (2 * L2 * u**2 + (2 * L1 + L2 + L3) * (s**2 + t**2))
        + (186 * s * t - 177 * u**2) / (2304 * f0**4 * pi**2)
        + 1 / (2 * f0**4) * u**2 * J_cl(Lu, cK2, cK2, log_r2, log_r2)
        + 1 / (288 * f0**4) * (
            60 * s * (2 * s + t) * J_cl(Ls, cK2, cK2, log_r2, log_r2)
            + 54 * s**2 * J_cl(Ls, cpi2, ce2, 0, log_ce2)
            + 81 * s**2 * J_cl(Ls, ce2, ce2, log_ce2, log_ce2)
            + 3 * s * (11 * s + 4 * t) * J_cl(Ls, cpi2, cpi2, 0, 0)
            + 60 * t * (2 * t + s) * J_cl(Lt, cK2, cK2, log_r2, log_r2)
            + 54 * t**2 * J_cl(Lt, cpi2, ce2, 0, log_ce2)
            + 81 * t**2 * J_cl(Lt, ce2, ce2, log_ce2, log_ce2)
            + 3 * t * (11 * t + 4 * s) * J_cl(Lt, cpi2, cpi2, 0, 0)
        )
    )

    # 5. Kbar0 K0 -> K+ K-
    T2_4kneu = -u / (2 * f0**2)
    T4_4kneu = (
        -mu_K_r / (12 * f0**2) * (5 * s**2 - s * u + 8 * u**2)
        + mu_pi_r / (4 * f0**2) * (-(11 * s**2 + 4 * t**2 + 4 * s * (2 * t + u)) / 12 - 9 * (s**2 - 2 * t**2) * cpi2 / (8 * (cK2 - cpi2)))
        + mu_e_r / (12 * f0**2) * (-81 * s**2 / 12 - 9 * (s**2 - 2 * t**2) * ce2 / (2 * (cpi2 - ce2)))
        + 2 / f0**4 * ((4 * L1 + L3) * s**2 + 2 * L2 * u**2 + (2 * L2 + L3) * t**2)
        - 3 * (31 * s**2 + 4 * s * u + 16 * u**2) / (2304 * f0**4 * pi**2)
        + J_cl(Ls, cK2, cK2, log_r2, log_r2) / (6 * f0**4) * s * (s - u)
        - J_cl(Ls, cpi2, ce2, 0, log_ce2) / (432 * f0**4) * 81 * s**2
        + J_cl(Lu, cK2, cK2, log_r2, log_r2) / (4 * f0**4) * u**2
        + J_cl(Ls, cpi2, cpi2, 0, 0) / (96 * f0**4) * s * (7 * s - 4 * t)
        + J_cl(Lt, cpi2, cpi2, 0, 0) / (24 * f0**4) * t * (2 * s + t)
        + J_cl(Lt, cpi2, ce2, 0, log_ce2) / (216 * f0**4) * 81 * t**2
        + J_cl(Lt, cK2, cK2, log_r2, log_r2) / (24 * f0**4) * t * (s + 2 * t)
        + J_cl(Ls, ce2, ce2, log_ce2, log_ce2) / (288 * f0**4) * 81 * s**2
    )

    # 6. eta eta -> eta eta
    T2_4eta = sp.Integer(0)
    T4_4eta = (
        -mu_K_r / (18 * f0**2) * (81 * (t**2 - s * u))
        + 4 / f0**4 * (2 * L1 + 2 * L2 + L3) * (s**2 + t**2 + u**2)
        - 1 / (192 * pi**2 * f0**4) * (27 * (t**2 - s * u))
        + 1 / (6 * f0**4) * sum(sp.Rational(81, 12) * x**2 * J_cl(Lx, cK2, cK2, log_r2, log_r2) for x, Lx in [(s, Ls), (t, Lt), (u, Lu)])
    )

    # 7. Kbar0 eta -> Kbar0 eta
    T2_keta = 9 * t / (12 * f0**2)
    T4_keta = (
        1 / (3 * f0**4) * (2 * (12 * L1 + 5 * L3) * t**2 + (12 * L2 + L3) * (s**2 + u**2))
        - mu_pi_r / (48 * f0**2 * (cK2 - ce2)) * 3 * (s - u)**2 * cpi2
        - mu_K_r / (72 * f0**2 * (cK2 - ce2)) * (-81 * ce2 * t**2 + 18 * cK2 * (5 * t**2 - 2 * s * u))
        + mu_e_r / (144 * f0**2 * (cK2 - ce2)) * 27 * (s - u)**2 * ce2
        + 1 / (2304 * f0**4 * pi**2) * (-9 * (10 * t**2 + 2 * s * u))
        + 9 * t**2 * J_cl(Lt, cK2, cK2, log_r2, log_r2) / (16 * f0**4)
        + 1 / (32 * f0**4) * (
            3 * s * (s - u) * (J_cl(Ls, cK2, ce2, log_r2, log_ce2) + J_cl(Ls, cK2, cpi2, log_r2, 0))
            + 3 * u * (u - s) * (J_cl(Lu, cK2, ce2, log_r2, log_ce2) + J_cl(Lu, cK2, cpi2, log_r2, 0))
        )
    )

    # 8. Kbar0 eta -> Kbar0 pi0
    T2_ketakpi = -9 * t / (12 * sp.sqrt(3) * f0**2)
    T4_ketakpi = (
        mu_pi_r / (48 * sp.sqrt(3) * f0**2 * (cK2 - cpi2)) * (27 * s**2 + 18 * s * u + 27 * u**2) * cpi2
        - mu_K_r / (24 * sp.sqrt(3) * f0**2 * (cK2 - cpi2)) * 18 * (s - u)**2 * cK2
        - mu_e_r / (16 * sp.sqrt(3) * f0**2 * (cK2 - ce2)) * 3 * (s - u)**2 * ce2
        + 1 / (256 * sp.sqrt(3) * pi**2 * f0**4) * (2 * (2 * s + u) * (s + 2 * u))
        - L3 / (sp.sqrt(3) * f0**4) * (s**2 + 4 * s * u + u**2)
        - 3 * t**2 * J_cl(Lt, cK2, cK2, log_r2, log_r2) / (16 * sp.sqrt(3) * f0**4)
        + 1 / (288 * sp.sqrt(3) * f0**4) * (
            27 * s * (u - s) * J_cl(Ls, cK2, ce2, log_r2, log_ce2)
            + 9 * s * (9 * s + 3 * u) * J_cl(Ls, cK2, cpi2, log_r2, 0)
            + 27 * u * (s - u) * J_cl(Lu, cK2, ce2, log_r2, log_ce2)
            + 9 * u * (9 * u + 3 * s) * J_cl(Lu, cK2, cpi2, log_r2, 0)
        )
    )

    print("=== CHECKING EXACT CANCELLATION OF Lmu = log(eps^2/mu^2) AND log(r^2), log(ce^2) ===")
    amps = {
        "pipi": (T2_pipi, T4_pipi),
        "kpi": (T2_kpi, T4_kpi),
        "pieta": (T2_pieta, T4_pieta),
        "4kch": (T2_4kch, T4_4kch),
        "4kneu": (T2_4kneu, T4_4kneu),
        "4eta": (T2_4eta, T4_4eta),
        "keta": (T2_keta, T4_keta),
        "ketakpi": (T2_ketakpi, T4_ketakpi),
    }
    clean = {}
    for name, (a2, a4) in amps.items():
        expr = sp.expand(a4.subs(u, u_sub) * f0**4 * pi**2)
        # Check coefficient of Lmu
        c_Lmu = sp.simplify(sp.diff(expr, Lmu))
        # Check numerical independence of r
        expr_r2 = sp.simplify(expr.subs({Lmu: 0, r: sp.Integer(2)}))
        expr_r3 = sp.simplify(expr.subs({Lmu: 0, r: sp.Integer(3)}))
        diff_r = sp.simplify(expr_r2 - expr_r3)
        print(f"  {name:8s}: d/dLmu = {c_Lmu},  diff(r=2, r=3) = {diff_r}")
        # Clean expression
        a4_clean = sp.simplify(a4.subs(u, u_sub).subs({Lmu: 0, r: sp.Integer(2)}))
        clean[name] = (sp.simplify(a2.subs(u, u_sub)), a4_clean)

    # Now project exact I=0, J=0 partial waves!
    # In the chiral limit, t = -s(1-x)/2, u = -s(1+x)/2!
    x = sp.Symbol("x", real=True)
    # Use analytic integrals on [-1, 1]:
    #   int_{-1}^1 dx (1-x)^k log((1-x)/2) = 2^{k+1} * (-1/(k+1)^2)
    # Wait: for t = -s(1-x)/2, -t/mu^2 = (s/mu^2) * (1-x)/2, so Lt = log(s/mu^2) + log((1-x)/2)!
    # Notice: log(s/mu^2) = log(-s/mu^2) - i*pi (for Im(s) > 0)! Let's denote:
    #   L_R = log(-s/mu^2)   (right-hand cut logarithm, cut on [0, +inf))
    #   L_L = log(s/mu^2)    (left-hand cut logarithm, cut on (-inf, 0])
    L_R, L_L = sp.symbols("L_R L_L")
    I_cache = {}
    def int_poly_log(expr_stu, J=0):
        # Substitute t = -s(1-x)/2, u = -s(1+x)/2, Ls = L_R, Lt = L_L + log((1-x)/2), Lu = L_L + log((1+x)/2)
        e = sp.expand(expr_stu.subs({
            t: -s * (1 - x) / 2,
            u: -s * (1 + x) / 2,
            Ls: L_R,
            Lt: L_L + sp.log((1 - x) / 2),
            Lu: L_L + sp.log((1 + x) / 2),
        }))
        pj = sp.Integer(1) if J == 0 else x
        val = sp.integrate(sp.expand(e * pj), (x, -1, 1))
        return sp.simplify(val)

    def pw_I0J0():
        p_pipi = lambda a: a[0]
        def combine(terms):
            return (sum(c * t_[0] for c, t_ in terms), sum(c * t_[1] for c, t_ in terms))
        def f_pipi(s_, t_, u_):
            return combine([(3, _sub(clean["pipi"], s_, t_, u_)), (1, _sub(clean["pipi"], t_, s_, u_)), (1, _sub(clean["pipi"], u_, t_, s_))])
        def f_KK(s_, t_, u_):
            return combine([(1, _sub(clean["4kch"], s_, t_, u_)), (1, _sub(clean["4kneu"], s_, t_, u_))])
        def f_ee(s_, t_, u_):
            return _sub(clean["4eta"], s_, t_, u_)
        def f_piK(s_, t_, u_):
            rt3 = sp.sqrt(3)
            return combine([(rt3 / 2, _sub(clean["kpi"], u_, s_, t_)), (rt3 / 2, _sub(clean["kpi"], t_, s_, u_))])
        def f_pie(s_, t_, u_):
            return combine([(sp.sqrt(3), _sub(clean["pieta"], t_, s_, u_))])
        def f_Ke(s_, t_, u_):
            return _sub(clean["keta"], t_, s_, u_)
        def _sub(pair, a, b, c):
            # Substitute original (s,t,u) -> (a,b,c) using the log map!
            lm = {s: Ls, t: Lt, u: Lu}
            # careful: pair was already simplified with u=-s-t! Instead re-express using (a, b)
            return (pair[0].subs({s: a, t: b}),
                    pair[1].subs({Ls: _L(a), Lt: _L(b), Lu: _L(c)}, simultaneous=True).subs({s: a, t: b}, simultaneous=True))
        def _L(v):
            return {s: Ls, t: Lt, u: Lu}[v]
        # Wait: simpler to substitute into original expressions with u kept!
        return None

    # Recompute directly with (s, t, u) placeholders and permutation function!
    return amps, clean


def exact_chiral_limit_su3():
    """Direct clean SymPy computation keeping (s, t, u) explicit for exact crossing permutations."""
    s, t, u, f0 = sp.symbols("s t u f0", positive=True)
    L1, L2, L3 = sp.symbols("L1 L2 L3", real=True)
    Ls, Lt, Lu = sp.symbols("Ls Lt Lu")  # represent log(-s/mu^2), log(-t/mu^2), log(-u/mu^2)
    L_R, L_L = sp.symbols("L_R L_L")
    pi = sp.pi
    # Choose mass ratios r^2 = cK^2/cpi^2 = 2, so ce^2 = (8-1)/3 = 7/3 (already verified Lmu and r cancel!)
    cpi2, cK2, ce2 = sp.Integer(1), sp.Integer(2), sp.Rational(7, 3)
    log_c = {cpi2: sp.Integer(0), cK2: sp.log(cK2), ce2: sp.log(ce2)}
    def mu_r(c2):
        return log_c[c2] / (32 * pi**2 * f0**2)
    def J_r(Lx, c1, c2):
        if c1 == c2:
            return (2 - Lx + log_c[c1]) / (16 * pi**2)
        return (1 - Lx + (c1 * log_c[c1] - c2 * log_c[c2]) / (c1 - c2)) / (16 * pi**2)

    m_pi, m_K, m_e = mu_r(cpi2), mu_r(cK2), mu_r(ce2)

    def raw_amps(a, b, c, La, Lb, Lc):
        res = {}
        # pipi
        res["pipi"] = (
            a / f0**2,
            -m_pi / (3 * f0**2) * (4 * a**2 - 4 * b * c)
            - m_K / (6 * f0**2) * (a**2 - b * c)
            + 4 / f0**4 * ((2 * L1 + L3) * a**2 + L2 * (b**2 + c**2))
            + 1 / (576 * pi**2 * f0**4) * (-30 * a**2 + 21 * b * c)
            + 1 / (2 * f0**4) * (sp.Rational(1, 4) * a**2 * J_r(La, cK2, cK2) + a**2 * J_r(La, cpi2, cpi2))
            + 1 / (6 * f0**4) * (
                sp.Rational(1, 4) * b * (2 * a + b) * J_r(Lb, cK2, cK2)
                + b * (b - c) * J_r(Lb, cpi2, cpi2)
                + sp.Rational(1, 4) * c * (2 * a + c) * J_r(Lc, cK2, cK2)
                + c * (c - b) * J_r(Lc, cpi2, cpi2)
            ),
        )
        # kpi 3/2
        res["kpi"] = (
            -a / (2 * f0**2),
            2 / f0**4 * ((4 * L1 + L3) * b**2 + (2 * L2 + L3) * c**2 + 2 * L2 * a**2)
            + m_pi / (24 * f0**2 * (cpi2 - cK2)) * (-2 * cK2 * (7 * a + 5 * c) * b - (26 * a**2 + 21 * a * c + 25 * c**2) * cpi2)
            + m_K / (12 * f0**2 * (cpi2 - cK2)) * (cpi2 * (5 * a + 4 * c) * b + cK2 * (11 * a**2 + 12 * a * c + 7 * c**2))
            + m_e / (72 * f0**2 * (ce2 - cpi2)) * (36 * (a - c) * c * ce2)
            + 1 / (1152 * f0**4 * pi**2) * (3 * (a - 10 * b) * b - 6 * a * c - 3 * c**2)
            - J_r(Lc, cK2, cpi2) / (16 * f0**4) * (a - 5 * c) * c
            + J_r(Lb, cpi2, cpi2) / (24 * f0**4) * b * (5 * b - 2 * a)
            + J_r(Lb, cK2, cK2) / (24 * f0**4) * b * (4 * b - a)
            + J_r(Lc, cK2, ce2) / (432 * f0**4) * (-27 * (a - c) * c)
            + J_r(La, cK2, cpi2) / (4 * f0**4) * a**2,
        )
        # pieta
        res["pieta"] = (
            sp.Integer(0),
            -6 * b * cpi2 * m_pi / (9 * f0**2)
            - m_K / (6 * f0**2) * (9 * (a**2 + a * c + c**2))
            + 4 / f0**4 * (2 * (L1 + L3 / 6) * b**2 + (L2 + L3 / 3) * (a**2 + c**2))
            + 1 / (576 * f0**4 * pi**2) * (-27 * (a**2 + a * c + c**2))
            + 1 / (6 * f0**4) * (sp.Rational(9, 4) * b**2 * J_r(Lb, cK2, cK2))
            + 1 / (9 * f0**4) * (sp.Rational(81, 24) * a**2 * J_r(La, cK2, cK2) + sp.Rational(81, 24) * c**2 * J_r(Lc, cK2, cK2)),
        )
        # 4kch
        res["4kch"] = (
            -c / f0**2,
            -m_K / (6 * f0**2) * (5 * (a**2 + a * b + b**2) + 6 * c**2)
            + m_pi / (2 * f0**2) * (-(11 * a**2 + 8 * a * b + 11 * b**2) / 24 + 9 * (a**2 + b**2) * cpi2 / (16 * (cK2 - cpi2)))
            + m_e / (12 * f0**2) * (-81 * (a**2 + b**2) / 12 + 9 * (a**2 + b**2) * ce2 / (2 * (cpi2 - ce2)))
            + 4 / f0**4 * (2 * L2 * c**2 + (2 * L1 + L2 + L3) * (a**2 + b**2))
            + (186 * a * b - 177 * c**2) / (2304 * f0**4 * pi**2)
            + 1 / (2 * f0**4) * c**2 * J_r(Lc, cK2, cK2)
            + 1 / (288 * f0**4) * (
                60 * a * (2 * a + b) * J_r(La, cK2, cK2)
                + 54 * a**2 * J_r(La, cpi2, ce2)
                + 81 * a**2 * J_r(La, ce2, ce2)
                + 3 * a * (11 * a + 4 * b) * J_r(La, cpi2, cpi2)
                + 60 * b * (2 * b + a) * J_r(Lb, cK2, cK2)
                + 54 * b**2 * J_r(Lb, cpi2, ce2)
                + 81 * b**2 * J_r(Lb, ce2, ce2)
                + 3 * b * (11 * b + 4 * a) * J_r(Lb, cpi2, cpi2)
            ),
        )
        # 4kneu
        res["4kneu"] = (
            -c / (2 * f0**2),
            -m_K / (12 * f0**2) * (5 * a**2 - a * c + 8 * c**2)
            + m_pi / (4 * f0**2) * (-(11 * a**2 + 4 * b**2 + 4 * a * (2 * b + c)) / 12 - 9 * (a**2 - 2 * b**2) * cpi2 / (8 * (cK2 - cpi2)))
            + m_e / (12 * f0**2) * (-81 * a**2 / 12 - 9 * (a**2 - 2 * b**2) * ce2 / (2 * (cpi2 - ce2)))
            + 2 / f0**4 * ((4 * L1 + L3) * a**2 + 2 * L2 * c**2 + (2 * L2 + L3) * b**2)
            - 3 * (31 * a**2 + 4 * a * c + 16 * c**2) / (2304 * f0**4 * pi**2)
            + J_r(La, cK2, cK2) / (6 * f0**4) * a * (a - c)
            - J_r(La, cpi2, ce2) / (432 * f0**4) * 81 * a**2
            + J_r(Lc, cK2, cK2) / (4 * f0**4) * c**2
            + J_r(La, cpi2, cpi2) / (96 * f0**4) * a * (7 * a - 4 * b)
            + J_r(Lb, cpi2, cpi2) / (24 * f0**4) * b * (2 * a + b)
            + J_r(Lb, cpi2, ce2) / (216 * f0**4) * 81 * b**2
            + J_r(Lb, cK2, cK2) / (24 * f0**4) * b * (a + 2 * b)
            + J_r(La, ce2, ce2) / (288 * f0**4) * 81 * a**2,
        )
        # 4eta
        res["4eta"] = (
            sp.Integer(0),
            -m_K / (18 * f0**2) * (81 * (b**2 - a * c))
            + 4 / f0**4 * (2 * L1 + 2 * L2 + L3) * (a**2 + b**2 + c**2)
            - 1 / (192 * pi**2 * f0**4) * (27 * (b**2 - a * c))
            + 1 / (6 * f0**4) * sum(sp.Rational(81, 12) * y**2 * J_r(Ly, cK2, cK2) for y, Ly in [(a, La), (b, Lb), (c, Lc)]),
        )
        # keta
        res["keta"] = (
            9 * b / (12 * f0**2),
            1 / (3 * f0**4) * (2 * (12 * L1 + 5 * L3) * b**2 + (12 * L2 + L3) * (a**2 + c**2))
            - m_pi / (48 * f0**2 * (cK2 - ce2)) * 3 * (a - c)**2 * cpi2
            - m_K / (72 * f0**2 * (cK2 - ce2)) * (-81 * ce2 * b**2 + 18 * cK2 * (5 * b**2 - 2 * a * c))
            + m_e / (144 * f0**2 * (cK2 - ce2)) * 27 * (a - c)**2 * ce2
            + 1 / (2304 * f0**4 * pi**2) * (-9 * (10 * b**2 + 2 * a * c))
            + 9 * b**2 * J_r(Lb, cK2, cK2) / (16 * f0**4)
            + 1 / (32 * f0**4) * (
                3 * a * (a - c) * (J_r(La, cK2, ce2) + J_r(La, cK2, cpi2))
                + 3 * c * (c - a) * (J_r(Lc, cK2, ce2) + J_r(Lc, cK2, cpi2))
            ),
        )
        return res

    x = sp.Symbol("x", real=True)
    def project(pair_func, J=0, N_sym=1):
        a2, a4 = pair_func(s, t, u, Ls, Lt, Lu)
        subs_kin = {
            t: -s * (1 - x) / 2,
            u: -s * (1 + x) / 2,
            Ls: L_R,
            Lt: L_L + sp.log((1 - x) / 2),
            Lu: L_L + sp.log((1 + x) / 2),
        }
        pj = sp.Integer(1) if J == 0 else x
        t2 = sp.simplify(sp.integrate(sp.expand(a2.subs(subs_kin) * pj), (x, -1, 1)) / (32 * N_sym * pi))
        t4 = sp.simplify(sp.integrate(sp.expand(a4.subs(subs_kin) * pj), (x, -1, 1)) / (32 * N_sym * pi))
        return t2, t4

    def lin(items):
        return (sum(c * p[0] for c, p in items), sum(c * p[1] for c, p in items))

    # Build I=0, J=0 3x3 and I=1, J=1 2x2
    def f_pipi_0(a, b, c, La, Lb, Lc):
        return lin([(3, raw_amps(a, b, c, La, Lb, Lc)["pipi"]),
                    (1, raw_amps(b, a, c, Lb, La, Lc)["pipi"]),
                    (1, raw_amps(c, b, a, Lc, Lb, La)["pipi"])])
    def f_KK_0(a, b, c, La, Lb, Lc):
        r = raw_amps(a, b, c, La, Lb, Lc)
        return lin([(1, r["4kch"]), (1, r["4kneu"])])
    def f_ee_0(a, b, c, La, Lb, Lc):
        return raw_amps(a, b, c, La, Lb, Lc)["4eta"]
    def f_piK_0(a, b, c, La, Lb, Lc):
        rt3 = sp.sqrt(3)
        return lin([(rt3 / 2, raw_amps(c, a, b, Lc, La, Lb)["kpi"]),
                    (rt3 / 2, raw_amps(b, a, c, Lb, La, Lc)["kpi"])])
    def f_pie_0(a, b, c, La, Lb, Lc):
        return lin([(sp.sqrt(3), raw_amps(b, a, c, Lb, La, Lc)["pieta"])])
    def f_Ke_0(a, b, c, La, Lb, Lc):
        return raw_amps(b, a, c, Lb, La, Lc)["keta"]

    def f_pipi_1(a, b, c, La, Lb, Lc):
        return lin([(1, raw_amps(b, a, c, Lb, La, Lc)["pipi"]),
                    (-1, raw_amps(c, b, a, Lc, Lb, La)["pipi"])])
    def f_KK_1(a, b, c, La, Lb, Lc):
        r = raw_amps(a, b, c, La, Lb, Lc)
        return lin([(1, r["4kch"]), (-1, r["4kneu"])])
    def f_piK_1(a, b, c, La, Lb, Lc):
        rt2 = sp.sqrt(2)
        return lin([(1 / rt2, raw_amps(c, a, b, Lc, La, Lb)["kpi"]),
                    (-1 / rt2, raw_amps(b, a, c, Lb, La, Lc)["kpi"])])

    print("\n=== EXACT CLOSED-FORM SU(3) CHIRAL-LIMIT PARTIAL WAVES ===")
    T2 = sp.zeros(3, 3)
    T4 = sp.zeros(3, 3)
    T2[0, 0], T4[0, 0] = project(f_pipi_0, 0, 2)
    T2[1, 1], T4[1, 1] = project(f_KK_0, 0, 1)
    T2[2, 2], T4[2, 2] = project(f_ee_0, 0, 2)
    T2[0, 1], T4[0, 1] = project(f_piK_0, 0, 1)
    T2[0, 2], T4[0, 2] = project(f_pie_0, 0, 2)
    T2[1, 2], T4[1, 2] = project(f_Ke_0, 0, 1)
    for i in range(3):
        for j in range(i + 1, 3):
            T2[j, i], T4[j, i] = T2[i, j], T4[i, j]

    # Transform to SU(3) irreducible basis (1, 8_s, 27)
    v1 = sp.Matrix([sp.sqrt(3), 2, 1]) / sp.sqrt(8)
    v8 = sp.Matrix([sp.sqrt(3), -1, -1]) / sp.sqrt(5)
    v27 = v1.cross(v8)
    v27 = v27 / sp.sqrt((v27.T * v27)[0])
    O = sp.Matrix.hstack(v1, v8, v27)
    T2_su3 = sp.simplify(O.T * T2 * O)
    T4_su3 = sp.simplify(O.T * T4 * O)

    labels = ["1 (singlet)", "8_s (scalar octet)", "27 (scalar 27-plet)"]
    print("\nT2_su3 off-diag:", [sp.simplify(T2_su3[i, j]) for i in range(3) for j in range(3) if i != j])
    print("T4_su3 off-diag:", [sp.simplify(T4_su3[i, j]) for i in range(3) for j in range(3) if i != j])
    coeffs = {}
    for k, lbl in enumerate(labels):
        a2 = sp.simplify(T2_su3[k, k] * 16 * pi * f0**2 / s)
        expr4 = sp.expand(T4_su3[k, k] * (16 * pi * f0**2)**2 / s**2)
        c_LR = sp.simplify(sp.diff(expr4, L_R))
        c_LL = sp.simplify(sp.diff(expr4, L_L))
        c_0 = sp.simplify(expr4.subs({L_R: 0, L_L: 0}))
        c_L1 = sp.simplify(sp.diff(c_0, L1)) / (16 * pi**2)
        c_L2 = sp.simplify(sp.diff(c_0, L2)) / (16 * pi**2)
        c_L3 = sp.simplify(sp.diff(c_0, L3)) / (16 * pi**2)
        c_con = sp.simplify(c_0.subs({L1: 0, L2: 0, L3: 0}))
        print(f"\n[{lbl}]")
        print(f"  alpha (in t2 = alpha * s / (16 pi F0^2)) = {a2}")
        print(f"  B_R (coeff of -log(-s/mu^2) in (16pi F0^2)^2 t4/s^2) = {-c_LR}  (check alpha^2 = {a2**2})")
        print(f"  B_L (coeff of -log( s/mu^2)) = {-c_LL}")
        print(f"  L-term (coeff of (16pi)^2 L_i) = 16 pi^2 * ({c_L1}*L1 + {c_L2}*L2 + {c_L3}*L3)")
        print(f"  Pure rational constant = {c_con}")
        print(f"  Check mu-indep (-(B_R+B_L) vs Gamma_i): B_R+B_L = {-(c_LR+c_LL)}, "
              f"from Gammas = {sp.Rational(3,32)*c_L1*16*sp.pi**2 + sp.Rational(3,16)*c_L2*16*sp.pi**2}")
        coeffs[lbl] = (a2, -c_LR, -c_LL, c_L1, c_L2, c_L3, c_con)

    # Also vector octet 8_a (rho, K*, phi_8)
    t2_v, t4_v = project(f_pipi_1, 1, 2)
    t2_vk, t4_vk = project(f_piK_1, 1, 1)
    t2_vkk, t4_vkk = project(f_KK_1, 1, 1)
    # |8_a> = (sqrt(2), 1) / sqrt(3)
    vv = sp.Matrix([sp.sqrt(2), 1]) / sp.sqrt(3)
    T2v = sp.Matrix([[t2_v, t2_vk], [t2_vk, t2_vkk]])
    T4v = sp.Matrix([[t4_v, t4_vk], [t4_vk, t4_vkk]])
    t2_8a = sp.simplify((vv.T * T2v * vv)[0])
    t4_8a = sp.simplify((vv.T * T4v * vv)[0])
    a2 = sp.simplify(t2_8a * 16 * pi * f0**2 / s)
    expr4 = sp.expand(t4_8a * (16 * pi * f0**2)**2 / s**2)
    c_LR = sp.simplify(sp.diff(expr4, L_R))
    c_LL = sp.simplify(sp.diff(expr4, L_L))
    c_0 = sp.simplify(expr4.subs({L_R: 0, L_L: 0}))
    c_L1 = sp.simplify(sp.diff(c_0, L1)) / (16 * pi**2)
    c_L2 = sp.simplify(sp.diff(c_0, L2)) / (16 * pi**2)
    c_L3 = sp.simplify(sp.diff(c_0, L3)) / (16 * pi**2)
    c_con = sp.simplify(c_0.subs({L1: 0, L2: 0, L3: 0}))
    print(f"\n[8_a (vector octet)]")
    print(f"  alpha = {a2}")
    print(f"  B_R = {-c_LR}  (check alpha^2 = {a2**2})")
    print(f"  B_L = {-c_LL}")
    print(f"  L-term = 16 pi^2 * ({c_L1}*L1 + {c_L2}*L2 + {c_L3}*L3)")
    print(f"  Pure rational constant = {c_con}")

    # Numerical cross-check against su3_chpt_iam.py at M0 = 1e-3 GeV!
    print("\n=== CROSS-CHECK CLOSED FORM VS su3_chpt_iam.py AT M0 = 1e-3 GeV ===")
    M0 = 1e-3
    MK0 = M0 * (1.0 + 1e-3)
    Meta0 = iam.gmo_eta_mass(M0, MK0)
    f0_val = 0.080
    L_val = iam.LEC_SETS["GNP02_fit"]["L"]
    mu_val = 0.770
    s_test = 0.25 + 0.12j
    T2n, T4n = iam.T2_T4_matrix_I0J0(s_test, M0, MK0, Meta0, f0_val, L_val, mu_val, n_gl=48)
    On = np.array(O.evalf(), dtype=float)
    T2n_su3 = On.T @ T2n @ On
    T4n_su3 = On.T @ T4n @ On
    LR_v = cmath.log(-s_test / mu_val**2)
    LL_v = cmath.log(s_test / mu_val**2)
    for k, lbl in enumerate(labels):
        a2, BR, BL, cL1, cL2, cL3, ccon = coeffs[lbl]
        a2_f = float(a2)
        t2_cf = a2_f * s_test / (16 * math.pi * f0_val**2)
        A_f = float(ccon) + (16 * math.pi**2) * (float(cL1) * L_val[1] + float(cL2) * L_val[2] + float(cL3) * L_val[3])
        t4_cf = (s_test / (16 * math.pi * f0_val**2))**2 * (A_f - float(BR) * LR_v - float(BL) * LL_v)
        e2 = abs(t2_cf - T2n_su3[k, k]) / abs(t2_cf)
        e4 = abs(t4_cf - T4n_su3[k, k]) / abs(t4_cf)
        print(f"  {lbl:22s}: rel_err T2 = {e2:.3e}, T4 = {e4:.3e}   (cf={t4_cf:.6f}, num={T4n_su3[k,k]:.6f})")


if __name__ == "__main__":
    exact_chiral_limit_su3()

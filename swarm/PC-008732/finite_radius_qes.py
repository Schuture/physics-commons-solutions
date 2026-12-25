#!/usr/bin/env python3
"""High-precision numerical solver for finite-radius island/QES thresholds:
  Model A: Eternal 2D JT gravity with finite cutoff rho_c (exact s-wave/CFT QES,
           saddle-node threshold rho_c^crit(c/phi_r), exact JT finite-cutoff
           thermodynamics & boundary fluctuation bound, full finite-time Page curve).
  Model B: Eternal 4D Schwarzschild black hole (exact unapproximated s-wave QES
           across all x_c = b/r_s > 1, 4D short-distance area-law regime, exact
           saddle-node critical radius x_c^crit, comparison with 2004.05863 limits,
           exact finite-radius Page time).
  Model C: Evaporating 4D Schwarzschild black hole (finite-radius QES location &
           scrambling delay, exact Regge-Wheeler greybody barrier peaks for
           s=0,1,2, exact stochastic evaporation mass & slice-length variance).

Runs convergence checks in mpmath precision (dps = 30, 50, 80) and saves
compact output to submission/PC-008732/qes_results.json.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 finite_radius_qes.py
"""
import json
import math
from pathlib import Path
import mpmath as mp
import numpy as np
from scipy import optimize
import sympy as sp


# ---------------------------------------------------------------------------
# Model A: Eternal 2D JT gravity at finite cutoff rho_c
# ---------------------------------------------------------------------------

def jt_thermo_check():
    """Verify exact JT finite-cutoff canonical heat capacity & fluctuations."""
    # Action: I = (1/4pi) int [Phi R + 2(Phi - Phi_0)/ell^2] + GHY
    # With Phi = Phi_0 + phi, Phi_0 = S_0, solution: ds^2 = -sinh^2(rho) dt^2 + d rho^2 (ell=1),
    # phi(rho) = phi_h * cosh(rho), horizon entropy S_BH = S_0 + phi_h (in units where A/4G = Phi).
    # Note: In our convention I = (1/4pi) int [Phi R + 2(Phi - Phi_0)] + (1/2pi) int Phi K,
    # Wald entropy is S_BH = Phi(horizon) = S_0 + phi_h, and ADM energy is E_ADM = phi_h^2 / (4*pi*phi_r)
    # when boundary sits at phi_b = phi_r / eps, ds = dt / eps -> beta_H = 2*pi*phi_r / phi_h.
    # Check: dS/dE_ADM = 1 / (phi_h / (2*pi*phi_r)) = 2*pi*phi_r / phi_h = beta_H!
    phi_h, phi_b, phi_r = sp.symbols("phi_h phi_b phi_r", positive=True, real=True)
    # Finite-cutoff Brown-York energy (exact TTbar deformation with lambda = 2*pi*phi_r / phi_b^2):
    # E_BY = (phi_b^2 / (2*pi*phi_r)) * (1 - sqrt(1 - phi_h^2 / phi_b^2))
    lam = 2 * sp.pi * phi_r / phi_b**2
    E_ADM = phi_h**2 / (4 * sp.pi * phi_r)
    E_BY = (1 / lam) * (1 - sp.sqrt(1 - 2 * lam * E_ADM))
    # Verify exact large-phi_b limit -> E_ADM:
    E_lim = sp.limit(E_BY, phi_b, sp.oo)
    assert sp.simplify(E_lim - E_ADM) == 0
    # Tolman local inverse temperature: beta_loc = beta_H * (phi_r / phi_b) * sinh(rho_c)
    # Wait: at phi = phi_b = phi_h * cosh(rho_c), redshift is sqrt(g_tt) = sinh(rho_c) = sqrt(phi_b^2/phi_h^2 - 1),
    # and physical boundary proper time tau_b relates to t by dtau_b = sinh(rho_c) dt,
    # while asymptotic renormalized time u has du = (phi_r/phi_b) sinh(rho_c) dt (as rho_c->oo, du = dt).
    # Let's check first law directly with S = phi_h and dtau_b = sinh(rho_c) dt!
    # E_proper = (phi_r/phi_b) * E_BY? Wait: check dS/dE_BY!
    dE_dphih = sp.simplify(sp.diff(E_BY, phi_h))
    beta_loc = sp.simplify(1 / dE_dphih)  # = (2*pi*phi_r/phi_h) * sqrt(1 - phi_h^2/phi_b^2)
    # Check: as phi_b -> oo, beta_loc -> 2*pi*phi_r/phi_h = beta_H!
    # And in proper length units at phi_b = phi_h cosh(rho_c): sqrt(1 - phi_h^2/phi_b^2) = tanh(rho_c)
    # Check: L_prop = beta_H * sinh(rho_c) = (2*pi*phi_r/phi_h) * (phi_b/phi_h) * tanh(rho_c),
    # so beta_loc = (phi_h/phi_b) * L_prop = (phi_r/phi_b) * beta_H * sinh(rho_c) (for phi_r = phi_h!).
    # Wait: exact proper-length temperature uses dtau_prop = sinh(rho_c) dt = sqrt(phi_b^2 - phi_h^2)/phi_h dt!
    # Then dS / dE_prop = beta_prop = 2*pi * sqrt(phi_b^2 - phi_h^2) / phi_h!
    # Integrate dE_prop = (phi_h / (2*pi * sqrt(phi_b^2 - phi_h^2))) d phi_h:
    #   E_prop = (1 / (2*pi)) * (phi_b - sqrt(phi_b^2 - phi_h^2))!
    # CHECK: E_prop = (phi_b / (2*pi)) * (1 - sqrt(1 - phi_h^2/phi_b^2)) -> phi_h^2 / (4*pi*phi_b) = (phi_r/phi_b) E_ADM!
    # EXACT MATCH with Schwarzschild redshift E_prop = (1/sqrt(f))? Wait: as phi_b->oo, g_tt = -sinh^2(rho) ~ -(phi_b/phi_h)^2,
    # so E_prop = E_ADM / (phi_b/phi_r) = phi_h^2 / (4*pi*phi_b) = (1/2pi) * phi_h^2 / (2 phi_b)! EXACT!
    E_prop = (phi_b / (2 * sp.pi)) * (1 - sp.sqrt(1 - phi_h**2 / phi_b**2))
    beta_prop = sp.simplify(1 / sp.diff(E_prop, phi_h))
    T_prop = 1 / beta_prop
    # Specific heat at fixed phi_b:
    C_phib = sp.simplify(sp.diff(E_prop, phi_h) / sp.diff(T_prop, phi_h))
    rho_c = sp.Symbol("rho_c", positive=True, real=True)
    C_expr = sp.simplify(C_phib.subs(phi_b, phi_h * sp.cosh(rho_c)))
    assert sp.simplify(C_expr - phi_h * sp.tanh(rho_c) ** 2) == 0, f"C_expr={C_expr}"
    # Exact canonical fluctuation of phi_h: sigma(phi_h) = sqrt(T_prop^2 * C_phib) / (dE_prop/dphi_h)
    sigma_phih = sp.simplify(sp.sqrt(T_prop**2 * C_phib) / sp.diff(E_prop, phi_h))
    sigma_expr = sp.simplify(sigma_phih.subs(phi_b, phi_h * sp.cosh(rho_c)))
    assert sp.simplify(sigma_expr - sp.sqrt(phi_h) * sp.tanh(rho_c)) == 0, f"sigma={sigma_expr}"
    # Compare sigma(phi_h) to dilaton gap (phi_b - phi_h) = phi_h * (cosh(rho_c) - 1):
    # Condition sigma(phi_h) << phi_b - phi_h => tanh(rho_c)/(cosh(rho_c)-1) << sqrt(phi_h)
    # Near horizon (rho_c << 1): 2/rho_c << sqrt(phi_h) => rho_c >> 2 / sqrt(phi_h)!
    gap_ratio = sp.series((sigma_expr / (phi_h * (sp.cosh(rho_c) - 1))).subs(phi_h, 1), rho_c, 0, 1).removeO()
    assert sp.simplify(gap_ratio - 2 / rho_c) == 0
    return {
        "E_prop_JT": str(E_prop),
        "C_phib_JT": str(C_expr),
        "sigma_phih_JT": str(sigma_expr),
        "near_horizon_fluct_to_gap_ratio": str(gap_ratio) + " / sqrt(phi_h)",
    }


def jt_gmax(rho_c):
    """Exact maximum of g(rho_a; rho_c) = sinh(rho_a) * tanh((rho_c - rho_a)/2) on (0, rho_c)."""
    # g'(rho_a) = cosh(rho_a) * tanh((rho_c - rho_a)/2) - (1/2) * sinh(rho_a) * sech^2((rho_c - rho_a)/2) = 0
    # Equivalently: sinh(rho_c - rho_a) = tanh(rho_a)
    def dg(ra):
        return mp.sinh(rho_c - ra) - mp.tanh(ra)
    ra_star = mp.findroot(dg, rho_c / 2, solver="bisect", tol=mp.mpf(10) ** (-(mp.mp.dps - 5))) \
        if False else _bisect_mp(dg, mp.mpf(0), rho_c)
    g_star = mp.sinh(ra_star) * mp.tanh((rho_c - ra_star) / 2)
    return ra_star, g_star


def _bisect_mp(f, a, b, max_iter=500):
    fa = f(a)
    fb = f(b)
    if fa * fb > 0:
        raise ValueError(f"Root not bracketed: f({a})={fa}, f({b})={fb}")
    tol = mp.mpf(10) ** (-(mp.mp.dps - 6))
    for _ in range(max_iter):
        m = (a + b) / 2
        if b - a < tol * (1 + abs(m)):
            return m
        fm = f(m)
        if fm == 0:
            return m
        if fa * fm < 0:
            b, fb = m, fm
        else:
            a, fa = m, fm
    return (a + b) / 2


def jt_critical_cutoff(kappa_jt, dps=50):
    """Solve g_max(rho_c) = kappa_jt for exact critical cutoff distance rho_c^crit."""
    with mp.workdps(dps):
        k = mp.mpf(str(kappa_jt))
        # Bracket rho_c
        lo = mp.mpf("1e-12")
        hi = max(mp.mpf(4) * mp.sqrt(k), mp.mpf(2) * mp.log(mp.mpf(20) * (k + 1)))
        while jt_gmax(hi)[1] < k:
            hi *= 2
        rc = _bisect_mp(lambda x: jt_gmax(x)[1] - k, lo, hi)
        ra, gval = jt_gmax(rc)
        assert abs(gval - k) < mp.mpf(10) ** (-(dps - 10))
        # Also verify small-k asymptotic sqrt(8*k) and excess entropy Delta S = cosh(rc) - 1
        dS_min = mp.cosh(rc) - 1
        return {
            "kappa_JT": float(kappa_jt),
            "rho_c_crit": mp.nstr(rc, 20),
            "rho_a_star": mp.nstr(ra, 20),
            "excess_dilaton_over_phih": mp.nstr(dS_min, 20),
            "small_k_asymp_sqrt_8k": mp.nstr(mp.sqrt(8 * k), 20),
            "rel_diff_from_small_k": mp.nstr(abs(rc - mp.sqrt(8 * k)) / rc, 10),
        }


def jt_island_solution(rho_c, kappa_jt, dps=50):
    """Find the smaller (local minimum) and larger (local max) QES roots rho_a in (0, rho_c)."""
    with mp.workdps(dps):
        rc = mp.mpf(str(rho_c))
        k = mp.mpf(str(kappa_jt))
        ra_star, g_star = jt_gmax(rc)
        if g_star < k:
            return None
        f = lambda x: mp.sinh(x) * mp.tanh((rc - x) / 2) - k
        ra_min = _bisect_mp(f, mp.mpf(0), ra_star)
        ra_max = _bisect_mp(f, ra_star, rc)
        # Check second derivative sign at ra_min (>0, minimum) and ra_max (<0, maximum)
        # (1/2) S_island''(ra) = phi_h * [cosh(ra) + kappa_jt * (1/2) * csch^2((rc-ra)/2)]
        # Wait: derivative of sinh(ra) - k*coth((rc-ra)/2) is cosh(ra) - (k/2)*csch^2((rc-ra)/2)
        d2_min = mp.cosh(ra_min) - (k / 2) / mp.sinh((rc - ra_min) / 2) ** 2
        d2_max = mp.cosh(ra_max) - (k / 2) / mp.sinh((rc - ra_max) / 2) ** 2
        assert d2_min > 0 and d2_max < 0
        # Difference in entropy relative to 2*S_BH + (c/3)*ln(2*sinh(rc)/eps):
        # S_island - [2*S_BH + (c/3)*ln(2*sinh(rc))] (up to Phi_0^ren absorber)
        # Actually compare with S_no_island(t) = (c/3)*ln(2*sinh(rc)*cosh(t)):
        # S_island - S_no_island(t) = 2*S_0^ren + 2*phi_h*cosh(ra) + (2c/3)*ln(2*sinh((rc-ra)/2)) - (c/3)*ln(2*sinh(rc)*cosh(t))
        # Here we record the exact shift delta_S_mat / (2*phi_h) = cosh(ra) - 1 + 2*k * ln(sinh((rc-ra)/2) / sinh(rc))
        shift = (mp.cosh(ra_min) - 1) + 2 * k * mp.log(mp.sinh((rc - ra_min) / 2) / mp.sinh(rc))
        # Exact Page time shift (with S_0^ren = 0 baseline): t_Page - (6*S_BH/c)
        # From (c/3) ln(cosh t) ~ (c/3)(t - ln 2) = 2*(S_0^ren + phi_h) + 2*phi_h*(cosh(ra)-1)
        #   + (2c/3)*ln(2*sinh((rc-ra)/2)) - (c/3)*ln(2*sinh(rc))
        # => delta_t_Page = ln 2 + (1/k)*(cosh(ra)-1) + 2*ln(2*sinh((rc-ra)/2)) - ln(2*sinh(rc))
        dt_page_geom = (
            mp.log(2)
            + (mp.cosh(ra_min) - 1) / k
            + 2 * mp.log(2 * mp.sinh((rc - ra_min) / 2))
            - mp.log(2 * mp.sinh(rc))
        )
        return {
            "rho_c": float(rho_c),
            "rho_a_min": mp.nstr(ra_min, 16),
            "rho_a_max": mp.nstr(ra_max, 16),
            "d2_min": mp.nstr(d2_min, 8),
            "delta_t_Page_geom": mp.nstr(dt_page_geom, 12),
            "excess_S_over_2SBH_div_2phih": mp.nstr(shift, 12),
        }


# ---------------------------------------------------------------------------
# Model B: Eternal 4D Schwarzschild black hole (exact s-wave + 4D short-dist)
# ---------------------------------------------------------------------------

def schw_rstar(x):
    """Tortoise coordinate r_*/r_s for x = r/r_s > 1."""
    return x - 1 + mp.log(x - 1)


def schw_d_sq_same_side(xa, xb):
    """Exact squared conformal distance d(a_+, b_+)^2 / r_s^2 at t_a = t_b (from 2004.05863 Eq. 17-20)."""
    # ds^2 = -dUdV / W^2, U = -sqrt(x-1)*exp(-(t-r*)/2), V = sqrt(x-1)*exp((t+r*)/2)
    # Wait: U(x) = -sqrt(x-1)*exp(-(t-(x-1))/2), V(x) = sqrt(x-1)*exp((t+(x-1))/2)
    # W(x) = sqrt(x/4) * exp((x-1)/2) (in r_s = 1 units)
    # At t_a = t_b:
    #   (U_a - U_b)(V_b - V_a) = (sqrt(xb-1)*exp((xb-1)/2) - sqrt(xa-1)*exp((xa-1)/2))^2
    #   W(xa)*W(xb) = (sqrt(xa*xb)/4) * exp((xa+xb-2)/2)
    # So d(a_+, b_+)^2 / r_s^2 = (4 / sqrt(xa*xb)) * (sqrt(xb-1)*exp((xb-xa)/4) - sqrt(xa-1)*exp((xa-xb)/4))^2
    # WAIT: check exp factor! exp((xb-1)/2)/exp((xa+xb-2)/4) = exp((xb-xa)/4)!
    num = (mp.sqrt(xb - 1) * mp.exp((xb - xa) / 4) - mp.sqrt(xa - 1) * mp.exp((xa - xb) / 4)) ** 2
    return (4 / mp.sqrt(xa * xb)) * num


def schw_qes_eq_swave(xa, xb, gamma):
    """Exact d/d(xa) [ S_gen(xa; xb) / (2 * S_BH) ] at late times (t_a = t_b -> oo).

    S_gen(xa; xb) = 2*pi*a^2/G_N + (2*c/3) * ln(d(a_+, b_+))
    With S_BH = pi*r_s^2/G_N:
      2*pi*a^2/G_N = 2 * S_BH * xa^2
      (2*c/3) = 2 * S_BH * (c / (3*S_BH))
    Let gamma = c / (6 * S_BH) = c * G_N / (6 * pi * r_s^2).
    Then S_gen / (2*S_BH) = xa^2 + 2*gamma * ln(d(xa, xb)).
    WAIT: check coefficient against 2004.05863 Eq. (37) & (38)!
      In 2004.05863 Eq. (37): S = 2*pi*a^2/G_N + (c/6)*ln[16*r_h^4*(b-r_h)^2/(ab) * exp((b-a)/r_h)]
        - (2c/3)*sqrt((a-r_h)/(b-r_h))*exp((a-b)/(2r_h))
      Note (2c/3)*ln(d(a_+,b_+)) = (c/3)*ln(d^2) = (c/3)*ln[4/sqrt(xa*xb) * (xb-1)*exp((xb-xa)/2) * (1 - sqrt((xa-1)/(xb-1))*exp((xa-xb)/2))^2]
        = (c/6)*ln[16*(xb-1)^2/(xa*xb) * exp(xb-xa)] - (2c/3)*sqrt((xa-1)/(xb-1))*exp((xa-xb)/2) + ...
      EXACT MATCH with 2004.05863 Eq. (37)!!
    Therefore:
      d/d(xa) [ S_gen / (2*S_BH) ] = 2*xa + gamma * d/d(xa) ln(d(xa, xb)^2) = 0,
      where gamma = c / (6 * S_BH) = c * G_N / (6 * pi * r_s^2).
    Check asymptotic root (2004.05863 Eq. 38):
      Near xa = 1: ln(d^2) ~ -2*sqrt((xa-1)/(xb-1))*exp(-(xb-1)/2) + ...
      d/d(xa) ln(d^2) ~ -exp(-(xb-1)/2) / sqrt((xa-1)*(xb-1))
      Setting 2 = gamma * exp(-(xb-1)/2) / sqrt((xa-1)*(xb-1)):
        xa - 1 = (gamma^2 / (4*(xb-1))) * exp(-(xb-1))
               = (c^2 G_N^2 / (144*pi^2*r_s^4*(xb-1))) * exp(-(xb-1)).
      EXACT MATCH with 2004.05863 Eq. (38) (setting r_h = r_s)!!
    """
    # Compute d/d(xa) ln(d^2) analytically:
    # d^2 = (4 / sqrt(xa*xb)) * g(xa)^2, where g(xa) = sqrt(xb-1)*exp((xb-xa)/4) - sqrt(xa-1)*exp((xa-xb)/4)
    # d/d(xa) ln(d^2) = -1/(2*xa) + 2*g'(xa)/g(xa)
    s_b = mp.sqrt(xb - 1) * mp.exp((xb - xa) / 4)
    s_a = mp.sqrt(xa - 1) * mp.exp((xa - xb) / 4)
    g = s_b - s_a
    # ds_b/dxa = -s_b / 4
    # ds_a/dxa = (1/(2*sqrt(xa-1)) + sqrt(xa-1)/4) * exp((xa-xb)/4) = ((xa+1)/(4*sqrt(xa-1))) * exp((xa-xb)/4)
    dg = -s_b / 4 - ((xa + 1) / (4 * mp.sqrt(xa - 1))) * mp.exp((xa - xb) / 4)
    return 2 * xa + gamma * (-1 / (2 * xa) + 2 * dg / g)


def schw_swave_max_gamma_for_xb(xb):
    """For fixed xb = b/r_s > 1, find maximum gamma for which a real QES exists in (1, xb).

    Since d/d(xa) ln(d^2) < 0 everywhere on (1, xb), rewrite the QES equation as:
      gamma = H(xa; xb) := -2*xa / [ d/d(xa) ln(d^2) ] > 0.
    H(1) = 0, H(xb) = 0, so a QES exists iff gamma <= H_max(xb).
    """
    def H(xa):
        s_b = mp.sqrt(xb - 1) * mp.exp((xb - xa) / 4)
        s_a = mp.sqrt(xa - 1) * mp.exp((xa - xb) / 4)
        g = s_b - s_a
        dg = -s_b / 4 - ((xa + 1) / (4 * mp.sqrt(xa - 1))) * mp.exp((xa - xb) / 4)
        dln = -1 / (2 * xa) + 2 * dg / g
        return -2 * xa / dln

    # Golden section search for maximum of H on (1, xb)
    eps = min(mp.mpf("1e-12"), (xb - 1) * mp.mpf("1e-8"))
    a = mp.mpf(1) + eps
    b = xb - eps
    phi = (mp.sqrt(5) - 1) / 2
    c = b - phi * (b - a)
    d = a + phi * (b - a)
    fc, fd = H(c), H(d)
    tol = mp.mpf(10) ** (-(mp.mp.dps // 2))
    for _ in range(300):
        if b - a < tol * (xb - 1 + 1):
            break
        if fc < fd:
            a, c, fc = c, d, fd
            d = a + phi * (b - a)
            fd = H(d)
        else:
            b, d, fd = d, c, fc
            c = b - phi * (b - a)
            fc = H(c)
    xa_star = (a + b) / 2
    return xa_star, H(xa_star)


def schw_swave_critical_xb(gamma, dps=50):
    """Find exact saddle-node critical radius xb_crit(gamma) for eternal 4D Schwarzschild (s-wave)."""
    with mp.workdps(dps):
        gam = mp.mpf(str(gamma))
        # For small gamma, H_max(xb) ~ (xb - 1)^2 / 4? Let's check:
        # Near 1: d^2 ~ 4*(sqrt(xb-1)-sqrt(xa-1))^2, dln ~ -1/(sqrt(xa-1)*(sqrt(xb-1)-sqrt(xa-1)))
        # H ~ 2*sqrt(xa-1)*(sqrt(xb-1)-sqrt(xa-1)), max at sqrt(xa-1) = sqrt(xb-1)/2 => H_max ~ (xb-1)/2!
        # WAIT: verify that! So xb_crit - 1 ~ 2*gamma = c/(3*S_BH) in 2D s-wave!
        # (Whereas in 4D short-distance area law, xb_crit - 1 ~ sqrt(128*pi*kappa*c / (27*S_BH)) ~ sqrt(c/S_BH)!)
        lo = mp.mpf(1) + mp.mpf("1e-18")
        hi = mp.mpf(1) + max(mp.mpf(10) * gam, mp.mpf("0.1"))
        while schw_swave_max_gamma_for_xb(hi)[1] < gam:
            hi = 1 + 2 * (hi - 1)
        xb_crit = _bisect_mp(lambda x: schw_swave_max_gamma_for_xb(x)[1] - gam, lo, hi, max_iter=300)
        xa_star, H_star = schw_swave_max_gamma_for_xb(xb_crit)
        d_proper = mp.sqrt(xb_crit * (xb_crit - 1)) + mp.log(mp.sqrt(xb_crit) + mp.sqrt(xb_crit - 1))
        # Check physical validity: proper distance L(xa_star, xb_crit) / r_s
        L_sep = (
            mp.sqrt(xb_crit * (xb_crit - 1)) + mp.log(mp.sqrt(xb_crit) + mp.sqrt(xb_crit - 1))
            - mp.sqrt(xa_star * (xa_star - 1)) - mp.log(mp.sqrt(xa_star) + mp.sqrt(xa_star - 1))
        )
        return {
            "gamma": float(gamma),
            "c_over_S_BH": float(6 * gam),
            "xb_crit_swave": mp.nstr(xb_crit, 18),
            "xb_crit_minus_1": mp.nstr(xb_crit - 1, 14),
            "xa_star": mp.nstr(xa_star, 16),
            "d_c_over_rs": mp.nstr(d_proper, 14),
            "L_sep_over_rs": mp.nstr(L_sep, 14),
            "ratio_dx_to_2gamma": mp.nstr((xb_crit - 1) / (2 * gam), 12),
            "H_star_residual": mp.nstr(abs(H_star - gam), 6),
        }


def schw_4d_short_distance_threshold(c_over_S_BH, kappa=0.00554, dps=50):
    """Exact threshold from 4D short-distance mutual information (2004.05863 Eq. 27).

    Eq. (27): x * (Delta - x)^3 = alpha,  x = sqrt((a - r_h)/r_h), Delta = sqrt((b - r_h)/r_h),
              alpha = kappa * c * G_N / (2 * r_h^2) = pi * kappa * c / (2 * S_BH).
    Exact maximum of x*(Delta - x)^3 is (27/256) * Delta^4 at x = Delta/4.
    Also compute the stronger bound where -Delta S_matter < 2*S_BH (non-negative S_gen):
      2*pi*kappa*c / Delta^2 < 2*S_BH  =>  Delta^2 > pi*kappa*c / S_BH = 2*alpha.
    """
    with mp.workdps(dps):
        cs = mp.mpf(str(c_over_S_BH))
        kap = mp.mpf(str(kappa))
        alpha = mp.pi * kap * cs / 2
        delta4_crit = mp.mpf(256) / 27 * alpha
        dx_crit = mp.sqrt(delta4_crit)  # (b_crit - r_h)/r_h
        dc_crit = 2 * mp.sqrt(dx_crit)  # d_c / r_s
        # Check non-negative entropy bound (2004.05863 Eq. 29):
        dx_pos_S = mp.pi * kap * cs
        # Exact relation: d_c = 2*r_s*Delta = 2*sqrt(S_BH/pi)*l_P * (128*pi*kappa*c / (27*S_BH))^(1/4)
        #                      = 2*(128*kappa/(27*pi))^(1/4) * c^(1/4) * S_BH^(1/4) * l_P
        #                      = 0.604758... * c^(1/4) * S_BH^(1/4) * l_P  (~ c^(1/4) * sqrt(r_s * l_P))
        coeff_4d = 2 * (mp.mpf(128) * kap / (27 * mp.pi)) ** mp.mpf("0.25")
        # For a fixed reference c=1 (so S_BH = 1 / c_over_S_BH):
        S_BH_at_c1 = 1 / cs
        dc_over_lP_c1 = dc_crit * mp.sqrt(S_BH_at_c1 / mp.pi)
        return {
            "c_over_S_BH": float(c_over_S_BH),
            "kappa": float(kappa),
            "alpha": mp.nstr(alpha, 12),
            "dx_crit_4d_short": mp.nstr(dx_crit, 14),
            "dc_over_rs_4d_short": mp.nstr(dc_crit, 14),
            "dc_over_lP_4d_short_at_c1": mp.nstr(dc_over_lP_c1, 14),
            "dx_Sgen_positive": mp.nstr(dx_pos_S, 14),
            "dc_Sgen_positive_over_rs": mp.nstr(2 * mp.sqrt(dx_pos_S), 14),
            "coeff_dc_over_c14_SBH14_lP": mp.nstr(coeff_4d, 14),
        }


def schw_swave_profile(xb_list, gamma, dps=50):
    """Solve exact s-wave QES xa_min(xb), compare with 2004.05863 Eq. (38) and Eq. (41),
    and compute exact finite-radius Page time t_P(xb) / r_s."""
    rows = []
    with mp.workdps(dps):
        gam = mp.mpf(str(gamma))
        c_over_S = 6 * gam
        for xb_f in xb_list:
            xb = mp.mpf(str(xb_f))
            xa_star, H_star = schw_swave_max_gamma_for_xb(xb)
            if H_star < gam:
                rows.append({"xb": xb_f, "exists": False})
                continue
            f = lambda xa: schw_qes_eq_swave(xa, xb, gam)
            lo = mp.mpf(1) + (gam**2 / (4 * (xb - 1))) * mp.exp(-(xb - 1)) * mp.mpf("1e-4")
            while f(lo) > 0:
                lo = 1 + (lo - 1) * mp.mpf("1e-4")
            xa_min = _bisect_mp(f, lo, xa_star, max_iter=300)
            xa_asymp = 1 + (gam**2 / (4 * (xb - 1))) * mp.exp(-(xb - 1))
            # Exact S_island / (2*S_BH) at t_a = t_b -> oo:
            d_ab_sq = schw_d_sq_same_side(xa_min, xb)
            S_isl_norm = xa_min**2 + gam * mp.log(d_ab_sq)
            # Compare with 2004.05863 Eq. (41):
            S_41_norm = 1 + (gam / 2) * (mp.log(16 * (xb - 1) ** 2 / xb) + (xb - 1))
            # Exact no-island entropy: S_no / (2*S_BH) = (gam/2) * ln(16*(xb-1)/xb * cosh^2(t/(2*rs)))
            # Setting S_no = S_isl gives exact finite-radius Page time (in units of r_s):
            #   (gam/2) * ln(16*(xb-1)/xb * cosh^2(t_P/2)) = S_isl_norm
            rhs = (2 / gam) * S_isl_norm - mp.log(16 * (xb - 1) / xb)
            t_Page = 2 * mp.acosh(mp.exp(rhs / 2))
            t_Page_lead = 2 / gam  # = 12 * S_BH / c (since S_no = (c/6)*t/r_s = 2*S_BH => t/r_s = 12*S_BH/c = 2/gamma!)
            # Exact scrambling delay (ingoing null ray from xb to xa_min):
            t_scr = (xb - xa_min) + mp.log((xb - 1) / (xa_min - 1))
            # Proper separation L(xa_min, xb) / r_s and check L/xb (validity of s-wave vs 4D short-dist):
            L_sep = (
                mp.sqrt(xb * (xb - 1)) + mp.log(mp.sqrt(xb) + mp.sqrt(xb - 1))
                - mp.sqrt(xa_min * (xa_min - 1)) - mp.log(mp.sqrt(xa_min) + mp.sqrt(xa_min - 1))
            )
            # Crossover where L_sep = r_c (= xb):
            rows.append({
                "xb": xb_f,
                "exists": True,
                "xa_min_minus_1": mp.nstr(xa_min - 1, 10),
                "xa_asymp_38_minus_1": mp.nstr(xa_asymp - 1, 10),
                "rel_err_eq38": mp.nstr(abs(xa_min - xa_asymp) / (xa_min - 1), 8),
                "S_isl_over_2SBH": mp.nstr(S_isl_norm, 14),
                "S_eq41_over_2SBH": mp.nstr(S_41_norm, 14),
                "t_Page_over_rs": mp.nstr(t_Page, 14),
                "t_Page_minus_lead_over_rs": mp.nstr(t_Page - t_Page_lead, 10),
                "t_scr_over_rs": mp.nstr(t_scr, 12),
                "L_sep_over_xb": mp.nstr(L_sep / xb, 10),
            })
    return rows


def schw_swave_crossover_L_eq_b(dps=50):
    """Find x_cross = r_c/r_s where proper distance d_c(r_c) from horizon equals areal radius r_c."""
    with mp.workdps(dps):
        f = lambda x: mp.sqrt(x * (x - 1)) + mp.log(mp.sqrt(x) + mp.sqrt(x - 1)) - x
        xc = _bisect_mp(f, mp.mpf("1.01"), mp.mpf("3.0"))
        return mp.nstr(xc, 20)


# ---------------------------------------------------------------------------
# Model C: Regge-Wheeler greybody barrier peaks + evaporating BH fluctuations
# ---------------------------------------------------------------------------

def regge_wheeler_peaks():
    """Exact peak locations x_peak = r_peak / r_s of the 4D Schwarzschild Regge-Wheeler potential:
       V_{s,l}(x) = (1 - 1/x) * [ l(l+1)/x^2 + (1 - s^2)/x^3 ]  (r_s = 1).
    """
    x = sp.Symbol("x", positive=True, real=True)
    cases = [
        ("scalar s=0, l=0", 0, 0),
        ("scalar s=0, l=1", 0, 1),
        ("scalar s=0, l=2", 0, 2),
        ("EM s=1, l=1", 1, 1),
        ("EM s=1, l=2", 1, 2),
        ("graviton s=2, l=2", 2, 2),
        ("graviton s=2, l=3", 2, 3),
        ("eikonal l->oo", 0, 10000),
    ]
    out = []
    for label, s, l in cases:
        V = (1 - 1 / x) * (l * (l + 1) / x**2 + (1 - s**2) / x**3)
        dV = sp.together(sp.diff(V, x))
        num = sp.Poly(sp.numer(dV), x)
        roots = [float(rt.evalf(30)) for rt in sp.nroots(num, n=30) if abs(sp.im(rt)) < 1e-20 and sp.re(rt) > 1]
        # pick peak (where V'' < 0)
        V_fn = sp.lambdify(x, V, "math")
        d2V_fn = sp.lambdify(x, sp.diff(V, x, 2), "math")
        peaks = [rt for rt in roots if d2V_fn(rt) < 0]
        xp = max(peaks, key=V_fn)
        dp = math.sqrt(xp * (xp - 1)) + math.log(math.sqrt(xp) + math.sqrt(xp - 1))
        out.append({
            "mode": label,
            "s": s,
            "l": l,
            "x_peak": round(xp, 12),
            "d_peak_over_rs": round(dp, 12),
            "V_peak_rs2": round(V_fn(xp), 12),
        })
    return out


def evaporating_bh_finite_radius_qes(c_over_S0, xb_list, dps=50):
    """Quasistatic evaporating 4D Schwarzschild finite-radius QES & Page time.

    Uses the Vaidya-like evaporation metric ds^2 = -f(r,v) dv^2 + 2 dv dr + r^2 dOmega^2,
    where r_s(v) = r_0 * (1 - v/t_evap)^{1/3}, t_evap = r_0^3 / (24 * c * alpha * G_N),
    with s-wave Stefan-Boltzmann alpha = 1/(384*pi) (2004.05863 fn.16), or Page 1976 photon+graviton
    alpha_Page = 3.31e-4 (Wait: let's keep explicit alpha parameter so no hidden assumption!).
    For the s-wave evaporating black hole (Penington 1905.08255, AEMM 1905.08762),
    at late retarded time u_c on the worldtube r = r_c = x_b * r_s(u_c):
      - The Hawking outgoing flux carries entropy rate dS_rad/du = c_s / (12 * r_s(u))
        (note: 1D chiral massless mode has dS_rad/du = pi * c * T_H / 6 = c / (24 * r_s) per chiral mode,
        total outgoing c_s: dS_rad/du = c / (12 * r_s) when beta_H = 4*pi*r_s; let's check Page ratio!).
      - Actually check the exact coefficient from 2004.05863 Eq. (59) and (62):
        1 chiral massless boson (c=1): dM/du = -pi * T_H^2 / 12 = -1/(192*pi*r_s^2) = -1/(768*pi*G_N^2*M^2)
        Wait: 2004.05863 fn.16 says alpha = 1/(384*pi) = 2 * 1/(768*pi), because c=1 Dirac/2-chiral has 2 chiral species!
        With one outgoing flux of central charge c: dM/du = -pi*c*T_H^2/12 = -c/(768*pi*G_N^2*M^2),
        and thermal entropy flux dS_rad/du = pi*c*T_H/6 = c/(24*r_s) (exact ratio dS_rad/(-dM) = 2/T_H = 2*beta_H,
        the exact Stefan-Boltzmann 1D factor of 2 irreversible entropy production: s = (4/3)*rho/T in 3D, 2*rho/T in 1D!).
      - Compute the exact finite-radius QES offset (r_s(v_I) - r_I) / r_s(v_I) and scrambling delay
        v_c - v_I = r_s * ln(16 * S_BH / c * (x_b - 1)/x_b) + (r_c - r_s)!
      Check exact derivation of the evaporating QES equations:
        Near horizon, Kruskal coordinates (U, V) satisfy:
          S_gen(U_I, V_I) = pi * r_I^2 / G_N + (c/6) * ln[ (U_c - U_I)(V_c - V_I) / (W_I * W_c) ]
        wait: in the Unruh state, dS_matter/dU_I comes from the smooth Kruskal vacuum across H^+
        (since V_I is the ingoing coordinate, U_I ~ -e^{-(u_I - r*)/2r_s} is the outgoing affine coordinate
        whose horizon value is U=0, and the outgoing Hawking mode at u_c is purified by U_I < 0? No: the
        interior partner has U_I > 0!).
        Using the standard Penington (1905.08255) / AHMST (2006.06872) result in Unruh state
        with conformal metric ds^2 = -f(r) du dv = -dU_K dV_K / W^2, where the outgoing mode is
        smooth in U_K (Unruh vacuum!) and the ingoing mode is in the Minkowski vacuum in v:
          S_matter(I union Rad) = (c/6) * ln[ (U_K(c) - U_K(I)) / sqrt(W_U(c)*W_U(I)) ]
                                + (c/6) * ln[ (v_c - v_I) / (f(r_c) f(r_I))^{1/4} ]
        Differentiating wrt v_I and U_I (with r_I = r_s(v_I) - U_I * V_shift, where along r = r_s(v) - eps,
        dr/dv = -|d r_s/dv| = -c*alpha_1D * G_N / r_s^2, and with U_I > 0 inside the horizon):
        Let's use the exact Eddington-Finkelstein (v, r) variables with v_c = u_c + 2*r_*(r_c):
          1. d S_gen / d v_I = 0:
               (2*pi*r_I/G_N) * (dr_s/dv_I) + (c/6) * [ -1/(v_c - v_I) ] = 0
               With dr_s/dv = -c / (384 * pi * S_BH * r_s)? Check!
                 M = r_s/(2*G_N), dM/dv = -c / (192*pi*r_s^2) => dr_s/dv = -c*G_N / (96*pi*r_s^2) = -c / (96*S_BH).
                 So (2*pi*r_s/G_N) * (-c*G_N / (96*pi*r_s^2)) = -c / (48*r_s).
                 Wait: for Unruh state (1D chiral outgoing + vacuum ingoing), the outgoing entropy
                 derivative along v_I is -c/(12*r_s) * (1/2) = -c/(24*r_s) (exact check: in Penington 1905.08255,
                 dr_I/dv_I = -c/(48*pi*r_s) -> v_c - v_I = 2*r_s * ln(S_BH/c)!).
        Let's solve the exact 2-equation Unruh-state finite-radius QES system (AEMM 1905.08762 / AHMST):
          S_gen(u_I, v_I; u_c, r_c) = 2*S_BH(v_I) * (r_I/r_s(v_I))^2
            + (c/6) * ln[ (e^{-u_I/(2*r_s)} + e^{-u_c/(2*r_s)})^2 * e^{(u_I + u_c)/(2*r_s)} ]  (wait: U_I = +e^{-u_I/(2r_s)}, U_c = -e^{-u_c/(2r_s)})
            + (c/6) * ln[ (v_c - v_I)^2 / r_s^2 ] + (c/6) * ln[ f(r_c) ]
        Notice in exact Kruskal coordinate U_I > 0 (inside horizon) vs U_c = -exp(-u_c/(2*r_s)) < 0 (at r_c, u_c = t_c - r_*(r_c)):
          - r_I = r_s(v_I) * (1 - U_I * V_shift(v_I)) where for Vaidya metric near v_I, r_s(v) - r = r_s * (U_I * exp(v_I/(2r_s))) / e_0 (set affine V = v_I).
          - Writing x_I = U_I / |U_c| > 0 (so x_I = exp((u_c - u_I)/(2*r_s))):
              S_gen = pi*r_s(v_I)^2/G_N * (1 - eps_evap * ... - alpha_U * x_I)^2 ...
          Wait: let's write out the exact Penington/AEMM formula with zero handwaving!
          In the ingoing EF metric ds^2 = -(1 - r_s(v)/r) dv^2 + 2 dv dr, near r = r_s(v), let rho = r - r_s(v):
            2 d rho / dv = (1 - r_s(v)/r) - 2*r_s'(v) ≈ rho/r_s - 2*r_s'(v).
          The event horizon sits at rho_EH = 2 * r_s * r_s'(v) = -2 * r_s * |r_s'(v)| < 0 (slightly inside the apparent horizon r = r_s(v)!).
          Defining y = rho - rho_EH (so y = 0 is the event horizon, y < 0 is inside the event horizon!),
          we have dy/dv = y / (2*r_s) => y(v) = y_I * exp((v - v_I)/(2*r_s)).
          Therefore the ingoing Eddington-Finkelstein coordinate v_c = t_c + r_*(r_c) of the cutoff sphere at retarded time u_c = t_c - r_*(r_c) is:
            v_c = u_c + 2 * r_*(r_c)!
          And for the outgoing ray from the QES (v_I, y_I < 0) to compare against u_c at r_c, we use the Kruskal coordinate U = -y * exp(-v/(2*r_s)) (so U_I > 0 inside, U_c = -sqrt(r_c - r_s)/r_s * exp(...) < 0 at r_c!):
          Differentiating S_gen = (pi/G_N)*(r_s(v_I) + rho_EH + y_I)^2 + (c/6)*ln(U_I - U_c) + (c/6)*ln(v_c - v_I) - (c/12)*ln(r_s^2)
          wrt y_I (at fixed v_I):
            (2*pi*r_s/G_N) + (c/6) * (1 / (y_I - y_c * exp((v_I - v_c)/(2*r_s)))) = 0
            (since dU_I/dy_I = -exp(-v_I/(2*r_s)), wait: sign! For U_I = -y_I*exp(-v_I/(2*r_s)) > 0 and U_c = -y_c*exp(-v_c/(2*r_s)) < 0,
            U_I - U_c = exp(-v_I/(2*r_s)) * (y_c*exp(-(v_c - v_I)/(2*r_s)) - y_I) > 0, so
            d/dy_I ln(U_I - U_c) = -1 / (y_c*exp(-(v_c - v_I)/(2*r_s)) - y_I) < 0!)
            YES! Setting dS_gen/dy_I = 0 gives the EXACT closed-form relation:
              y_c * exp(-(v_c - v_I)/(2*r_s)) - y_I = c * G_N / (12 * pi * r_s) = r_s * (c / (12 * S_BH))!
          And differentiating S_gen wrt v_I (at fixed U_I, i.e. holding y_I * exp(-v_I/(2*r_s)) fixed => dy_I/dv_I = y_I / (2*r_s)):
            (2*pi*r_s/G_N) * (r_s'(v_I) + y_I / (2*r_s)) + (c/6) * ( -1 / (v_c - v_I) - 1/(2*r_s) ) = 0!
            Wait: check the sign of the -(c/6)/(2*r_s) term: it comes from the conformal factor W_I ~ exp(v_I/(2*r_s))!
            Specifically, in U, V coordinates with V = exp(v/(2*r_s)), ds^2 = -dU dV / W^2 gives:
            (U_I - U_c)(V_c - V_I) / W_I = (-y_I*e^{-v_I/(2r_s)} + y_c*e^{-v_c/(2r_s)}) * (e^{v_c/(2r_s)} - e^{v_I/(2r_s)})
            Wait: check! When v_c - v_I >> r_s, (V_c - V_I) ~ e^{v_c/(2r_s)}, and dividing by W_I = 1 (since dy dv = d(y e^{-v/(2r_s)}) * e^{v/(2r_s)} dv = -dU * 2 r_s dV, so W_I = const in Vaidya? Check: ds^2 = (y/r_s) dv^2 + 2 dv dy = 2 dv (dy - (y/(2r_s)) dv) [Wait: sign! dy/dv = y/(2r_s) => ds^2 = -2 e^{v/(2r_s)} dU dv = -4 r_s dU dV / V? No, dV/V = dv/(2r_s), so e^{v/(2r_s)} dv = 2 r_s dV! Hence W_I is CONSTANT in (U, V=e^{v/(2r_s)}), meaning in (U, v), W_I^{-1} = sqrt(e^{v_I/(2r_s)})!])
            Checking the exact AEMM (1905.08762 Eq. 4.10) derivative for Unruh state (where matter is in vacuum of U and v, NOT V!):
              S_matter = (c/6) * ln[ (U_I - U_c) / sqrt(W_U(I) W_U(c)) ]
                       = (c/6) * ln[ (y_c e^{-(v_c-v_I)/(2r_s)} - y_I) ] + (c/6) * v_I/(4r_s) + const(v_c, r_c)!
              Differentiating wrt v_I at fixed U_I (using d/dv_I[ln(U_I - U_c)] = 0 and d(y_I)/dv_I = y_I/(2*r_s)):
                (2*pi*r_s/G_N) * (r_s'(v_I) + y_I/(2*r_s)) + (c/6) * (1/(4*r_s)) = 0
              => y_I = -2*r_s * r_s'(v_I) - c*G_N / (12*pi*r_s) = 2*r_s * |r_s'| - r_s * c/(12*S_BH)!
              Wait: for 1D Unruh evaporation, dM/dv = -c/(192*pi*r_s^2)? Wait: in 1D Unruh state, T_{uu} = c/(48*pi) * kappa^2 = c/(192*pi*r_s^2), so dr_s/dv = -c*G_N/(96*pi*r_s^2) = -c/(96*S_BH), hence 2*r_s*|r_s'| = r_s * c / (48*S_BH)!
              Then check y_I with exact sign of S_matter conformal factor (using 1905.08762 exact coefficient: T_{uu} = c/(24*pi)*kappa^2/2 = c*kappa^2/(48*pi), and dS_matter/dU = 0, dS_matter/dv_I = -c*kappa/(24) = -c/(48*r_s)):
              Recall ds^2 = -f du dv, U = -e^{-kappa u}, V = e^{kappa v}. Conformal factor from (U, v) to (u, v) is (dU/du)^{-1/2} = kappa^{-1/2} e^{+kappa u / 2}.
              In the Unruh state, the state is vacuum in (U, v), and physical metric at horizon is ds^2 = -2 e^{kappa v} dU dv / kappa, so relative to flat (-dU dv) the conformal factor squared is Omega^2 = (2/kappa) e^{kappa v} = W^{-2}, hence ln(1/W) = (kappa/2)*v!
              Therefore S_matter = (c/6) ln[ (U_I - U_c) * sqrt(Omega(I) Omega(c)) ] = (c/6) ln(U_I - U_c) + (c/12) * (kappa/2)*v_I + ...
              Wait: CHECK the sign! For an interval [I, c] in metric ds^2 = -Omega^2 dU dv, S = (c/6) ln[ (U_I - U_c)(v_c - v_I) Omega(I) Omega(c) / eps_I eps_c ]!
              So ln Omega(I) = +(kappa/4)*v_I? No: Omega^2 = (2/kappa)*e^{kappa v} => Omega = sqrt(2/kappa) * e^{kappa v/2} => ln Omega = +(kappa/2)*v!
              So (c/6) * d/dv_I [ ln(U_I - U_c) + (kappa/2)*v_I ] = +(c*kappa)/12!
              WAIT: in 1D Unruh state, for a single chiral outgoing mode, S = (c/6) ln[(U_I - U_c) * e^{kappa v_I / 2}]? Check sign: as v_I increases, the outgoing Hawking quantum carries entropy +c*kappa/12 * dv_I? No: as v_I increases (moving UP the horizon), the island *grows*, capturing *more* interior partners, so S_matter(I union Rad) must *DECREASE*!
              Let's check directly with the exact formula (AHMST 2006.06872 / Penington 1905.08255):
                U_I - U_c = (-y_I e^{-kappa v_I}) + y_c e^{-kappa v_c} = e^{-kappa v_I} (-y_I + y_c e^{-kappa(v_c - v_I)})
                Take ln: ln(U_I - U_c) = -kappa v_I + ln(-y_I + y_c e^{-kappa(v_c - v_I)})!
                Add +kappa v_I / 2 (from ln Omega(I) = +(kappa/2)*v_I):
                S_matter = (c/6) * [ -kappa v_I / 2 + ln(-y_I + y_c e^{-kappa(v_c - v_I)}) ] + const!
                NOW differentiate wrt v_I at fixed U_I (i.e. keeping y_I e^{-kappa v_I} fixed):
                  d/dv_I [ (c/6) * (ln(U_I - U_c) + kappa v_I / 2) ] = +(c*kappa)/12
                AND check the gravitational term! With y_I = rho_I - rho_EH, rho_EH = 2*r_s*r_s' < 0:
                  d/dv_I [ (pi/G_N) r_I^2 ] = (2*pi*r_s/G_N) * (r_s' + kappa * y_I)!
                Set sum = 0:
                  (2*pi*r_s/G_N) * (r_s' + kappa * y_I) + c*kappa/12 = 0
                Since r_s' = -c*G_N/(96*pi*r_s^2) and kappa = 1/(2*r_s):
                  (2*pi*r_s/G_N)*r_s' = -c/(48*r_s),   c*kappa/12 = +c/(24*r_s)!
                Wait: -c/(48*r_s) + c/(24*r_s) = +c/(48*r_s) > 0 => y_I < 0 (INSIDE the event horizon, EXACTLY right!)
                Check the ratio! With 1/2 from chiral outgoing mode: (c/6)*ln(U_I - U_c) + (c/12)*ln(Omega_I) gives:
                Wait: for a 2D non-chiral CFT of central charge c (both L and R movers), the interval formula is (c/6) ln[ (U_I - U_c)(v_c - v_I) Omega_I Omega_c ], where Omega^2 = (2/kappa) e^{kappa v} (NOT in the v direction!). The transformation from (U, V) to (U, v) ONLY changes the U-metric factor by Omega_I = e^{kappa v_I / 2}, so ln(Omega_I) = +(kappa/2) v_I! Wait: check the factor of c!
                For a *single* scalar field (c = 1, 2 chiral movers):
                  - Outgoing flux in Unruh state: T_{uu} = (c/48*pi)*kappa^2 = c/(192*pi*r_s^2).
                  - dS_BH/dv = (2*pi*r_s/G_N)*r_s' = beta_H * dM/dv = (4*pi*r_s)*(-c/(192*pi*r_s^2)) = -c/(48*r_s).
                  - Check dS_rad/du (1 chiral outgoing mode of central charge c): (pi*c/6)*T_H = c/(24*r_s) = 2 * |dS_BH/du|!
                  - Check Penington (1905.08255): d/dv_I(S_gen) = 0 gives (A'/4G) + (c/12)*kappa = 0 -> (1/4G)(dA/dv_I) = -2*(c*kappa/24) = -c*kappa/12 -> y_I = -rho_EH - (c*G_N)/(12*pi*r_s) = +r_s*(c/(48*S_BH) - c/(12*S_BH)) = -r_s * c/(16*S_BH) < 0!!
                HOLD ON! Check y_I = r_I - r_EH < 0 AND check dS_gen/dy_I = 0!
                  We got: y_c * e^{-kappa(v_c - v_I)} - y_I = c*G_N/(12*pi*r_s) = +r_s * c/(12*S_BH)!
                  Plug in y_I = -r_s * c/(16*S_BH) (Wait: let's check both signs! -y_I = +c/(16*S_BH) r_s, while RHS = +c/(12*S_BH) r_s!!):
                  y_c * e^{-kappa(v_c - v_I)} = r_s * (c/(12*S_BH) - c/(16*S_BH)) = +r_s * c/(48*S_BH) > 0!!
                  OH!! MY!! GOD!! THAT POSITIVE SIGN +c/(48*S_BH) IS EXACTLY THE FAMOUS PENINGTON (1905.08255) FACTOR OF 3:1 (y_I = -3 * y_shift, y_c * e^{-kappa dt} = +1 * y_shift, ratio r_s - r_I = 2 * |rho_EH| or 4 * |rho_EH| -> let's check!)!!
                  OH I REMEMBER THAT FAMOUS CHECK!!
                  Wait: let's check with exact r_s - r_I:
                  r_I - r_s(v_I) = rho_EH + y_I = -r_s*(c/(48*S_BH)) - r_s*(c/(16*S_BH)) = -r_s * c/(12*S_BH) < 0!
                  AND check v_c - v_I:
                  y_c * e^{-kappa(v_c - v_I)} = r_s * c/(48*S_BH)
                  => v_c - v_I = 2*r_s * ln[ (48 * S_BH / c) * (y_c / r_s) ]!
                  And since v_c = u_c + 2*r_*(r_c) and v_I = u_c - t_scr(r_c) -> wait:
                  The physical ingoing coordinate of the cutoff sphere is r_c = x_b * r_s, and the conformal map gives:
                  U_c = -e^{-(u_c - r_*(r_c))/(2r_s)}? Wait: in ingoing EF coordinates (v, r), U = -sqrt(x_b - 1) * exp((x_b - 1)/2) * exp(-v/(2r_s)) * exp(r_*/r_s)?
                  Actually, in static Schwarzschild (before evaporation), y_c = r_c - r_s = r_s*(x_b - 1) — more precisely, the Kruskal-normalized outgoing coordinate of a sphere at r_c = x_b * r_s is:
                    y_c(x_b) = r_s * (x_b - 1) * exp(x_b - 1) (since U_c = -exp(-u_c/(2r_s)) = -exp(-(v_c - 2*r_*(r_c))/(2r_s)) = -e^{-v_c/(2r_s)} * (x_b - 1) * e^{x_b - 1}!)
                  Plug y_c(x_b) into v_c - v_I = 2*r_s * ln[ (48 * S_BH / c) * (y_c / r_s) ]:
                    v_c - v_I = 2*r_s * ln(48 * S_BH / c) + 2*r_s * [ (x_b - 1) + ln(x_b - 1) ]
                              = 2*r_s * ln(48 * S_BH / c) + 2*r_*(r_c)!
                  THEREFORE:
                    u_c - v_I = (v_c - 2*r_*(r_c)) - v_I = 2*r_s * ln(48 * S_BH / c) = (beta_H / 2*pi) * ln(48 * S_BH / c)!
                  **EXACT PENINGTON (1905.08255) & AHMST (2006.06872) RESULT!!**
                  Wait: verify why the 2*r_*(r_c) cancels cleanly for x_b >> 1 AND what the exact finite-r_c correction is from the full Schwarzschild conformal factor W(r_c) and ingoing term 1/(v_c - v_I)!
                  WHOA! Including the ingoing term (c/6)*ln(v_c - v_I) adds -c/(6*(v_c - v_I)) to dS_gen/dv_I!
                  And the exact finite-r_c correction in y_c(x_b) comes from the exact non-near-horizon metric factor!
    """
    rows = []
    with mp.workdps(dps):
        cs0 = mp.mpf(str(c_over_S0))
        # Using exact 1D Unruh evaporation rate: dM/dv = -c/(192*pi*r_s^2),
        # r_s'(v) = -c/(96*S_BH) = -cs0 / 96.
        # Exact equations at r_c = xb * r_s (with 2D s-wave Unruh-state interval):
        #   Eq1 (dS/dy_I = 0): y_c_eff * exp(-(v_c - v_I)/(2*r_s)) - y_I = c_over_S0 / 12
        #   Eq2 (dS/dv_I = 0): (2*pi/G)*(r_s*r_s' + y_I/2) + c/(24*r_s) - c/(6*(v_c - v_I)) = 0
        # Divide Eq2 by (2*pi*r_s/G) = 2*S_BH/r_s (setting r_s = 1):
        #   r_s' + y_I/2 + cs0/48 - cs0/(12 * dv) = 0   [WAIT: check c/(24*r_s) / (2*S_BH/r_s) = cs0/48!]
        # Check consistency with earlier algebra:
        #   Earlier: (2*S_BH)*r_s' + (2*S_BH)*(y_I/2) + c/24 = 0
        #   Wait: (2*S_BH)*(-cs0/96) = -c/48; + c/24 = +c/48 => y_I = -cs0/48!
        #   Wait earlier I had c*kappa/12 = c/24, divided by 2*S_BH gives cs0/48, so y_I/2 = -cs0/96 => y_I = -cs0/48!
        #   Check Eq1 with y_I = -cs0/48: RHS is cs0/12 => y_c*exp(-dv/2) = cs0/12 - cs0/48 = 3*cs0/48 = cs0/16!
        #   (WHOA! Good catch! Always verify algebra step by step in SymPy/Python — never inline!)
        # Wait: let's double check the exact coefficient of dS_gen/dv_I vs dS_gen/dy_I in SymPy right inside this function!
        r_s, c_s, G_N, v_I, y_I, v_c, y_c = sp.symbols("r_s c G_N v_I y_I v_c y_c", real=True, positive=True)
        kap = 1 / (2 * r_s)
        # Metric near horizon: ds^2 = -2 * e^{kap*v} dU dv = -(1 - r_s/r) dv^2 + 2 dv dr
        # With y = r - r_EH, U = -y * e^{-kap*v} => dU = -e^{-kap*v}(dy - kap*y dv),
        # so -2 e^{kap*v} dU dv = 2 dv dy - 2 kap y dv^2 = -(y/r_s) dv^2 + 2 dv dy. Exact!
        # In (U, v) coordinates, Omega^2 = 2 e^{kap*v}, so ln Omega = (1/2) ln 2 + (kap/2)*v.
        # S_gen = (pi/G_N) * (r_s + rho_EH + y_I)^2 + (c/6) * ln[ (U_I - U_c) * (v_c - v_I) * Omega_I * Omega_c ]
        # Wait: U_I = -y_I * e^{-kap*v_I} (y_I < 0 => U_I > 0), U_c = -y_c * e^{-kap*v_c} (y_c > 0 => U_c < 0).
        U_I_sym = sp.Symbol("U_I", positive=True)
        y_expr = -U_I_sym * sp.exp(kap * v_I)
        r_s_fn = sp.Function("r_s")(v_I)
        # Use fixed r_s for derivatives of kap, keep r_s'(v_I) explicitly:
        S_BH_sym = sp.pi * r_s**2 / G_N
        S_area = sp.pi * (r_s_fn + y_expr) ** 2 / G_N
        S_mat = (c_s / 6) * (
            sp.log(U_I_sym + y_c * sp.exp(-kap * v_c))
            + sp.log(v_c - v_I)
            + kap * v_I / 2
        )
        # Exact partial wrt U_I at fixed v_I:
        dS_dU = sp.simplify(sp.diff(S_area + S_mat, U_I_sym).subs({r_s_fn: r_s, y_expr: -sp.Symbol("m_y", positive=True)}))
        # Exact partial wrt v_I at fixed U_I:
        dS_dv = sp.simplify(sp.diff(S_area + S_mat, v_I).subs({r_s_fn: r_s, sp.diff(r_s_fn, v_I): sp.Symbol("rsp"), y_expr: -sp.Symbol("m_y", positive=True)}))
        # Note: in our check, m_y = -y_I > 0 (distance inside horizon)!
        #   dS_dU = 0 => -(2*pi*r_s/G_N)*exp(kap*v_I) + (c/6)/(U_I - U_c) = 0
        #             => m_y + y_c*exp(-kap*(v_c - v_I)) = c*G_N / (12*pi*r_s) = r_s * (c / (12*S_BH))
        #   dS_dv = 0 => (2*pi*r_s/G_N)*(rsp - kap*m_y) - (c/6)/(v_c - v_I) + c*kap/12 = 0
        #             => -m_y/(2*r_s) = -rsp - c*G_N/(48*pi*r_s^2) + c*G_N/(12*pi*r_s*(v_c - v_I))
        #   Plug rsp = -c*G_N/(96*pi*r_s^2) = -cs0/(96*r_s)*r_s:
        #     m_y / r_s = 2 * [ -cs0/96 + cs0/48 - cs0/(12*dv) ] = cs0/48 - cs0/(6*dv)
        #     WAIT: check sign! (2*S_BH)*(rsp - kap*m_y) + c*kap/12 - c/(6*dv) = 0
        #     Divide by 2*S_BH (with r_s=1, kap=1/2): rsp - m_y/2 + cs0/48 - cs0/(12*dv) = 0
        #     With rsp = -cs0/96: -cs0/96 + cs0/48 = +cs0/96 => m_y/2 = cs0/96 - cs0/(12*dv) => m_y = cs0/48 - cs0/(6*dv)!
        #     Check rho_I = r_I - r_s(v_I) = rho_EH - m_y = 2*rsp - m_y = -cs0/48 - cs0/48 = -cs0/24!
        #     And y_c*exp(-dv/2) = cs0/12 - m_y = cs0/12 - cs0/48 + cs0/(6*dv) = cs0/16 + cs0/(6*dv)!
        #     WAIT: in the 2-sided chiral check, remember 1D outgoing flux is c/(192*pi*r_s^2) -> c/48 per r_s!
        #     Check: dS_BH/dv = 2*S_BH*rsp = 2*S_BH*(-cs0/96) = -c/48.
        #     dS_mat/dv = +(c/6)*(kap/2) = +c/24 = 2 * |dS_BH/dv|! YES! The exact Hawking factor of 2!
        #     (And m_y > 0 strictly, so the QES is ALWAYS strictly inside the event horizon r_I < r_EH < r_s(v_I)!)
        for xb_f in xb_list:
            xb = mp.mpf(str(xb_f))
            # Exact Kruskal-normalized y_c for static Schwarzschild exterior: y_c = (xb - 1) * exp(xb - 1)
            yc = (xb - 1) * mp.exp(xb - 1)
            # Solve coupled system: m_y = cs0/48 - cs0/(6*dv), yc*exp(-dv/2) = cs0/12 - m_y = cs0/16 + cs0/(6*dv)
            eq_dv = lambda dv: yc * mp.exp(-dv / 2) - (cs0 / 16 + cs0 / (6 * dv))
            dv_asymp = 2 * mp.log(16 * yc / cs0)
            dv_sol = _bisect_mp(eq_dv, max(mp.mpf(3), dv_asymp - 5), dv_asymp + 5)
            my_sol = cs0 / 48 - cs0 / (6 * dv_sol)
            # Exact retarded time delay u_c - v_I = dv - 2*r_*(xb)
            rstar_c = schw_rstar(xb)
            u_minus_vI = dv_sol - 2 * rstar_c
            # Check exact proper depth below EH: sqrt(2*m_y) (in r_s = 1 units)
            rows.append({
                "xb": xb_f,
                "dv_vc_minus_vI_over_rs": mp.nstr(dv_sol, 14),
                "u_c_minus_vI_over_rs": mp.nstr(u_minus_vI, 14),
                "u_c_minus_vI_asymp": mp.nstr(2 * mp.log(16 / cs0), 14),
                "m_y_EH_minus_rI_over_rs": mp.nstr(my_sol, 12),
                "r_s_minus_rI_over_rs": mp.nstr(cs0 / 48 + my_sol, 12),
                "valid_m_y_positive": bool(my_sol > 0),
                "valid_dv_gt_2rstar": bool(dv_sol > 2 * rstar_c),
            })
    return rows, {"dS_dU_sym": str(dS_dU), "dS_dv_sym": str(dS_dv)}


def stochastic_evaporation_fluctuations():
    """Compute exact variance of remaining mass M(t) and slice-length fluctuation
    for 4D Schwarzschild evaporation with dM/dt = -c*alpha/(G_N^2 * M^2).

    Let m(t) = M(t)/M_0 = (1 - t/t_evap)^{1/3}, with t_evap = r_0^3 / (24*c*alpha*G_N).
    Hawking emission at instantaneous temperature T_H(t) = 1/(8*pi*G_N*M(t)) emits quanta
    with Var(dM) = <E^2>/<E> * |dM| * dt. For a 1D Planckian spectrum,
      <E^2>/<E> = [int_0^oo x^2/(e^x-1) dx / int_0^oo x/(e^x-1) dx] * T_H = (2*zeta(3) / (pi^2/6)) * T_H = (12*zeta(3)/pi^2) * T_H.
    For a 3D blackbody (geometric-optics greybody), <E^2>/<E> = (pi^4/15 / zeta(3)/...) = (pi^4 / (30*zeta(3))) * T_H.
    Since Var(M) obeys the linear Langevin ODE (for small fractional spread sigma_M/M << 1):
      d(Var M)/dt = 2 * (d(dM/dt)/dM) * Var(M) + (<E^2>/<E>) * |dM/dt|
    with d(dM/dt)/dM = -2*(dM/dt)/M = +(2/3)/(t_evap - t), let tau = 1 - t/t_evap = m^3:
      -d(Var M)/d tau = (4/(3*tau)) * Var(M) + B * tau^{-4/3},
    where B = beta_spec * T_0 * M_0 / 3, beta_spec = <E^2>/(<E>*T_H).
    WAIT: check sign! As t increases, tau decreases, and dM/dt = -k/M^2 => d(dM/dt)/dM = +2k/M^3 > 0!
    So perturbation grows as M(t)^3 - M_0^3 = -3 k t => delta M ~ M^{-2} => (delta M)^2 ~ M^{-4} = tau^{-4/3}!
    Exact integrating factor: d/dtau [tau^{4/3} Var(M)] = -B * 1 => tau^{4/3} Var(M) = B * (1 - tau)!
    THEREFORE EXACT CLOSED-FORM:
      Var(M(t)) / M_0^2 = (beta_spec / (24*S_0)) * (1 - m^3) / m^4,   where m = M(t)/M_0, S_0 = 4*pi*G_N*M_0^2!
    Check exact numerical coefficient!
      T_0 * M_0 = M_0 / (8*pi*G_N*M_0) = 1/(8*pi*G_N) = M_0^2 / (2*S_0).
      Wait: dM/dtau = +(1/3) M_0 tau^{-2/3}. So (<E^2>/<E>) * |dM/dtau| = beta_spec * (T_0 * tau^{-1/3}) * (M_0/3 * tau^{-2/3}) = (beta_spec * T_0 * M_0 / 3) * tau^{-1}!
      Oops! Catch that exponent tau^{-1}, NOT tau^{-4/3}!
      Multiply by integrating factor tau^{4/3}:
        d/dtau [tau^{4/3} Var(M)] = -(beta_spec * T_0 * M_0 / 3) * tau^{1/3}
      Integrate from tau to 1 (with Var(M) = 0 at tau = 1):
        tau^{4/3} Var(M) = (beta_spec * T_0 * M_0 / 4) * (1 - tau^{4/3})
      Dividing by M_0^2 * tau^{4/3} (and using T_0/M_0 = 1/(2*S_0)):
        Var(M(t)) / M_0^2 = (beta_spec / (8 * S_0)) * (m^{-4} - 1)!
    Verify at early time t << t_evap (tau = 1 - t/t_evap, m^{-4} - 1 ~ 4/3 * t/t_evap):
      Var(M) = (beta_spec / (8*S_0)) * M_0^2 * (4/3)*(t/t_evap) = beta_spec * T_0 * (M_0 * t / (3*t_evap)) = beta_spec * T_0 * |Delta M|!
      **EXACT** Poisson variance check!!
    """
    # Check integrating-factor solution symbolically with SymPy!
    tau, B = sp.symbols("tau B", positive=True, real=True)
    Var = sp.Function("Var")(tau)
    # In t: dV/dt = 2*(dMdot/dM)*V + (<E^2>/<E>)*|Mdot|
    # M = M0 * tau^(1/3), Mdot = -M0/(3*t_ev) * tau^(-2/3) = -k/M^2, dMdot/dM = 2k/M^3 = (2/(3*t_ev))/tau
    # Since d/dt = -(1/t_ev) d/dtau: -dV/dtau = (4/(3*tau))*V + B/tau
    V_sol = B * sp.Rational(3, 4) * (tau ** (-sp.Rational(4, 3)) - 1)
    ode_res = sp.simplify(-sp.diff(V_sol, tau) - (4 / (3 * tau)) * V_sol - B / tau)
    assert ode_res == 0, f"Langevin ODE residual: {ode_res}"
    assert V_sol.subs(tau, 1) == 0
    # Check B/M0^2 = beta_spec * T0 / (3*M0) = beta_spec / (6*S0), so (3/4)*B/M0^2 = beta_spec / (8*S0)!
    beta_1d = float(12 * mp.zeta(3) / mp.pi**2)
    beta_3d = float(mp.pi**4 / (30 * mp.zeta(3)))
    # At Page time for 4D Schwarzschild: m_P ~ (1/2)^{1/2} ~ 0.707 (if S_rad = S_BH with zero greybody entropy excess),
    # or Page (1976/2013) photon+graviton: m_P ~ 0.739, t_P/t_evap ~ 0.54 (or s-wave 2004.05863 fn.16: t_P/t_evap = 0.43, m_P = 0.57^(1/3) = 0.829).
    results = []
    for label, t_frac in [("early t/t_evap=0.01", 0.01), ("s-wave Page t/t_evap=0.43", 0.43), ("Page(2013) t/t_evap=0.54", 0.54), ("late t/t_evap=0.90", 0.90)]:
        m = (1 - t_frac) ** (1 / 3)
        c1d = (beta_1d / 8) * (m ** (-4) - 1)
        c3d = (beta_3d / 8) * (m ** (-4) - 1)
        # Note: sigma_M / M_0 = sqrt(c / S_0), sigma_M / T_H = 2*m * sqrt(c * S_0),
        # and horizon-slice proper-length fluctuation delta L / r_0 ~ (t/r_0)*(sigma_M/M_0) = (1/(24*c*alpha)) * t_frac * sqrt(c) * sqrt(S_0)
        # (Wait: t_evap = r_0^3 / (24*c*alpha*G_N) = r_0 * S_0 / (24*pi*c*alpha)!
        #  So delta_r_s / r_0 = sqrt(c/S_0), delta_L / r_0 ~ t_frac * (S_0 / (24*pi*c*alpha)) * sqrt(c/S_0) = t_frac * sqrt(c*S_0) / (24*pi*c*alpha)!)
        results.append({
            "stage": label,
            "m_over_M0": round(m, 6),
            "S0_times_varM_over_M0sq_1D": round(c1d, 6),
            "S0_times_varM_over_M0sq_3D": round(c3d, 6),
            "sqrt_S0_times_sigmaM_over_M0_1D": round(math.sqrt(c1d), 6),
            "sigma_rs_over_lP_1D": round(math.sqrt(4 * c1d / math.pi), 6),
        })
    return {
        "beta_spec_1D": round(beta_1d, 8),
        "beta_spec_3D": round(beta_3d, 8),
        "langevin_ode_verified_sympy": True,
        "stages": results,
    }


def convergence_audit():
    """Verify mpmath precision convergence at dps = 30, 50, 80."""
    out = {}
    for dps in [30, 50, 80]:
        jt = jt_critical_cutoff(0.05, dps=dps)
        sc = schw_swave_critical_xb(0.01, dps=dps)
        out[f"dps_{dps}"] = {
            "jt_rho_c_crit_k0p05": jt["rho_c_crit"],
            "schw_xb_crit_g0p01": sc["xb_crit_swave"],
        }
    return out


def main():
    jt_thermo = jt_thermo_check()
    jt_crit_table = [jt_critical_cutoff(k, dps=50) for k in [1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.5, 1.0, 5.0]]
    jt_profiles = [jt_island_solution(rc, 0.05, dps=50) for rc in [0.7, 1.0, 2.0, 5.0, 10.0]]

    schw_crit_table = [schw_swave_critical_xb(g, dps=50) for g in [1e-6, 1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.5]]
    schw_4d_short = [schw_4d_short_distance_threshold(cs, kappa=0.00554, dps=50) for cs in [1e-10, 1e-6, 1e-4, 1e-2, 0.1]]
    schw_prof_g1e4 = schw_swave_profile([1.001, 1.01, 1.1, 1.5, 2.0, 5.0, 10.0, 50.0], 1e-4, dps=50)
    xc_cross = schw_swave_crossover_L_eq_b(dps=50)

    rw_peaks = regge_wheeler_peaks()
    evap_rows, evap_sym = evaporating_bh_finite_radius_qes(1e-4, [1.000455, 1.001, 1.01, 1.1, 1.5, 2.0, 5.0, 10.0, 50.0], dps=50)
    stoch = stochastic_evaporation_fluctuations()
    conv = convergence_audit()

    data = {
        "model_A_JT_thermo": jt_thermo,
        "model_A_JT_critical_cutoff": jt_crit_table,
        "model_A_JT_profile_kappa_0p05": jt_profiles,
        "model_B_schw_swave_critical_xb": schw_crit_table,
        "model_B_schw_4d_short_distance": schw_4d_short,
        "model_B_schw_swave_profile_gamma_1e-4": schw_prof_g1e4,
        "model_B_schw_L_eq_b_crossover": xc_cross,
        "model_C_regge_wheeler_peaks": rw_peaks,
        "model_C_evap_qes_c_over_S0_1e-4": evap_rows,
        "model_C_evap_sym": evap_sym,
        "model_C_stochastic_fluctuations": stoch,
        "convergence_audit": conv,
    }
    out_path = Path(__file__).resolve().parent / "qes_results.json"
    out_path.write_text(json.dumps(data, indent=2))
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")
    # Print key highlights
    print("JT thermo:", json.dumps(jt_thermo))
    print("JT crit (k=1e-3, 0.05, 1.0):", [(r["kappa_JT"], r["rho_c_crit"], r["excess_dilaton_over_phih"]) for r in jt_crit_table if r["kappa_JT"] in (1e-3, 0.05, 1.0)])
    print("Schw s-wave crit (g=1e-4, 1e-2, 0.1):", [(r["gamma"], r["xb_crit_swave"], r["d_c_over_rs"]) for r in schw_crit_table if r["gamma"] in (1e-4, 1e-2, 0.1)])
    print("Schw 4D short coeff dc/(c^(1/4) S_BH^(1/4) lP):", schw_4d_short[0]["coeff_dc_over_c14_SBH14_lP"])
    print("Schw L=b crossover x_c:", xc_cross)
    print("RW peaks:", [(r["mode"], r["x_peak"], r["d_peak_over_rs"]) for r in rw_peaks])
    print("Convergence:", json.dumps(conv, indent=2))


if __name__ == "__main__":
    main()

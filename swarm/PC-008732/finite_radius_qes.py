#!/usr/bin/env python3
"""Numerical and symbolic checks for the conditional functionals in Section 4.

A: late-time JT interval. B: Schwarzschild interval and short-distance
mutual information. C: adiabatic s-wave Unruh approximation. The numerical
precision tests concern these equations only. No island prescription,
gravitational entropy of collected radiation or Page curve is inferred.

Run python3 finite_radius_qes.py to regenerate qes_results.json.
"""
import json
from pathlib import Path

import mpmath as mp
import sympy as sp


def number(value):
    """Convert a decimal input without importing binary floating-point error."""
    return mp.mpf(str(value))


def _bisect_mp(function, lo, hi):
    """Bisection with both endpoints checked, at current working precision."""
    lo, hi = mp.mpf(lo), mp.mpf(hi)
    fl, fh = function(lo), function(hi)
    if fl == 0:
        return lo
    if fh == 0:
        return hi
    if not lo < hi or fl * fh >= 0:
        raise ValueError(f"root not bracketed on [{lo}, {hi}]")
    for _ in range(5 * mp.mp.dps + 100):
        mid = (lo + hi) / 2
        fm = function(mid)
        if fm == 0 or hi - lo <= 16 * mp.eps * (1 + abs(mid)):
            return mid
        if fl * fm < 0:
            hi = mid
        else:
            lo, fl = mid, fm
    raise ArithmeticError("bisection did not meet tolerance")


# A. JT
def jt_thermo_check():
    """Vacuum thermodynamics and linear error propagation in a JT cavity."""
    h, b, r, rho = sp.symbols("phi_h phi_b phi_r rho_c", positive=True)
    lam = 2 * sp.pi * r / b**2
    adm = h**2 / (4 * sp.pi * r)
    by = (1 - sp.sqrt(1 - 2 * lam * adm)) / lam
    prop = b / (2 * sp.pi) * (1 - sp.sqrt(1 - h**2 / b**2))
    assert sp.simplify(by - b * prop / r) == 0
    assert sp.simplify(sp.limit(by, b, sp.oo) - adm) == 0
    # S = constant + h.
    temperature = sp.diff(prop, h)
    assert sp.simplify(temperature - h/(2 * sp.pi * sp.sqrt(b**2 - h**2))) == 0
    capacity = sp.simplify(temperature / sp.diff(temperature, h))
    C = sp.simplify(capacity.subs(b, h * sp.cosh(rho)))
    assert sp.simplify(C - h * sp.tanh(rho)**2) == 0
    spread = sp.simplify(sp.sqrt(h) * sp.tanh(rho))
    assert sp.simplify(spread**2 - C) == 0
    gap_ratio = spread / (h * (sp.cosh(rho) - 1))
    assert sp.simplify(sp.limit(rho * gap_ratio, rho, 0) - 2 / sp.sqrt(h)) == 0
    return {"E_prop_JT": str(prop), "C_phib_JT": str(C),
            "sigma_phih_JT": str(spread), "near_horizon_fluct_to_gap_ratio": "2/(rho_c*sqrt(phi_h))"}


def jt_gmax(rho_c):
    """Unique maximum in Eq. (4.1)."""
    ra = _bisect_mp(lambda x: mp.sinh(rho_c - x) - mp.tanh(x), 0, rho_c)
    return ra, mp.sinh(ra) * mp.tanh((rho_c - ra) / 2)


def jt_critical_cutoff(kappa_jt, dps=50):
    """Solve Eq. (4.1) at its maximum and check with independent bisection."""
    with mp.workdps(dps):
        k = number(kappa_jt)
        if k <= 0:
            raise ValueError("kappa must be positive")
        # u=cosh(rho_a). At the maximum k=sqrt(2u^2-1)-u.
        u = k + mp.sqrt(1 + 2*k**2)
        ra = mp.acosh(u)
        rc = ra + mp.asinh(mp.tanh(ra))
        ra_num, gmax = jt_gmax(rc)
        residual = max(abs(ra_num - ra), abs(gmax - k))
        assert residual < 10**(8-dps)
        approx = mp.sqrt(8*k)
        return {
            "kappa_JT": float(k),
            "rho_c_crit": mp.nstr(rc, 20),
            "rho_a_star": mp.nstr(ra, 20),
            "excess_dilaton_over_phih": mp.nstr(mp.cosh(rc) - 1, 20),
            "small_k_asymp_sqrt_8k": mp.nstr(approx, 20),
            "rel_diff_from_small_k": mp.nstr(abs(rc - approx) / rc, 10),
            "max_residual": mp.nstr(residual, 6),
        }


def jt_island_solution(rho_c, kappa_jt, dps=50):
    """Find the two radial stationary points and check the curvature signs."""
    with mp.workdps(dps):
        rc, k = number(rho_c), number(kappa_jt)
        ra_star, gstar = jt_gmax(rc)
        if gstar < k:
            return {"rho_c": float(rc), "roots": 0}
        if gstar == k:
            return {"rho_c": float(rc), "roots": 1, "degenerate_at": mp.nstr(ra_star, 16)}

        def eq(x):
            return mp.sinh(x) * mp.tanh((rc - x)/2) - k

        def entropy(x):
            return mp.cosh(x) + 2*k * mp.log(2 * mp.sinh((rc - x)/2))

        rmin = _bisect_mp(eq, 0, ra_star)
        rmax = _bisect_mp(eq, ra_star, rc)
        curvatures = [mp.diff(entropy, r, 2) for r in [rmin, rmax]]
        assert curvatures[0] > 0 > curvatures[1]
        return {"rho_c": float(rc), "roots": 2,
                "rho_a_min": mp.nstr(rmin, 16), "rho_a_max": mp.nstr(rmax, 16),
                "d2_min": mp.nstr(curvatures[0], 10), "d2_max": mp.nstr(curvatures[1], 10)}


# B. Schwarzschild interval. Work with d=x_a-1, b=x_b-1 throughout
# to resolve roots with d << machine epsilon, even when x_b is large.
def proper(d):
    """Schwarzschild proper radial distance from the horizon in r_s units."""
    return mp.sqrt(d * (1 + d)) + mp.asinh(mp.sqrt(d))


def schw_d_sq_same_side(d, b):
    """Dimensionless conformal distance squared in Eq. (4.3)."""
    diff = mp.sqrt(b)*mp.exp((b-d)/4) - mp.sqrt(d)*mp.exp((d-b)/4)
    return 4 * diff**2 / mp.sqrt((1+d)*(1+b))


def schw_interval_entropy(d, b, gamma):
    return (1+d)**2 + gamma * mp.log(schw_d_sq_same_side(d, b))


def fold_coefficients(g):
    """Highest to lowest powers of d in the stationarity test for log(v)."""
    return [16, 64, 96-16*g-g**2, 64-40*g-4*g**2, 16-32*g-6*g**2, 4*g**2-8*g]


def check_fold_polynomial():
    """Check the change of variables and polynomial used for the minimum."""
    d, g, p = sp.symbols("d gamma p", positive=True)
    x = 1 + d
    T = 2/g - (x+1)/(2*x**2)
    # p=sqrt(d exp(d)/(b exp(b))). After factoring out sqrt(b)exp((b-d)/4)
    # from Eq. (4.3), d log(distance^2)/dd = -1/(2x)-1/2-2 p'/(1-p).
    pprime = x*p/(2*d)
    ds = 2*x + g*(-1/(2*x) - sp.Rational(1,2) - 2*pprime/(1-p))
    assert sp.simplify(ds.subs(p, d*T/(1+d*T))) == 0
    # log v = d - log d + 2 log(1+dT) - 2 log T
    L = d - sp.log(d) + 2*sp.log(1+d*T) - 2*sp.log(T)
    scaled = sp.cancel(sp.diff(L, d) * 4*g**2*x**3*d*T*(1+d*T))
    poly = sp.Poly(scaled, d)
    assert all(sp.simplify(a-b) == 0 for a,b in zip(poly.all_coeffs(), fold_coefficients(g)))
    assert poly.degree() == 5
    return [str(a) for a in poly.all_coeffs()]


def log_v(d, g):
    """On a stationary point v=b exp(b). See Section 4.2."""
    T = 2/g - (2+d)/(2*(1+d)**2)
    return d - mp.log(d) + 2*mp.log1p(d*T) - 2*mp.log(T)


def minimum_v(g):
    if not 0 < g <= mp.mpf("0.5"):
        raise ValueError("fold analysis uses 0 < gamma <= 1/2")
    coeffs = fold_coefficients(g)
    assert min(coeffs[:4]) > 0 and coeffs[-1] < 0
    d = _bisect_mp(lambda z: mp.polyval(coeffs, z), 0, 1)
    return d, log_v(d, g)


def schw_swave_critical_xb(gamma, dps=50):
    """Check the coalescence using derivatives of the input entropy itself."""
    with mp.workdps(dps):
        g = number(gamma)
        d, lv = minimum_v(g)
        b = mp.lambertw(mp.exp(lv))
        assert 0 < d < b
        S = lambda z: schw_interval_entropy(z, b, g)
        first = mp.diff(S, d)
        second = mp.diff(S, d, 2)
        third = mp.diff(S, d, 3)
        # Use d to measure errors in slope from the curvature.
        assert max(abs(first), abs(d*second)) < 10**(12-dps)
        assert third < 0
        return {
            "gamma": float(g), "c_over_S_BH": float(6*g),
            "xb_crit_swave": mp.nstr(1+b, 20), "xb_crit_minus_1": mp.nstr(b, 16),
            "xa_star": mp.nstr(1+d, 18),
            "d_c_over_rs": mp.nstr(proper(b), 14),
            "L_sep_over_rs": mp.nstr(proper(b) - proper(d), 14),
            "ratio_dx_to_2gamma": mp.nstr(b/(2*g), 12),
            "abs_slope": mp.nstr(abs(first), 6),
            "abs_scaled_curvature": mp.nstr(abs(d*second), 6),
            "third_derivative": mp.nstr(third, 8),
        }


def schw_swave_profile(xb_list, gamma, dps=50):
    """Both radial roots, with a comparison to the large-distance expansion.

    Use log(d) for the smaller root. The time in the last columns is an
    equality of specified model entropy curves, not a Page time prediction.
    """
    rows = []
    with mp.workdps(dps):
        g = number(gamma)
        star, lower = minimum_v(g)
        for xb_f in xb_list:
            xb = number(xb_f)
            b = xb - 1
            level = b + mp.log(b)
            if level < lower:
                rows.append({"xb": float(xb), "roots": 0})
                continue
            if level == lower:
                rows.append({"xb": float(xb), "roots": 1, "xa_minus_1": mp.nstr(star, 16)})
                continue

            def root_eq(log_d):
                return log_v(mp.exp(log_d), g) - level

            # On each side of the unique minimum the function is monotone.
            center = mp.log(star)
            lo = center - 1
            while root_eq(lo) < 0:
                lo -= 2
            d = mp.exp(_bisect_mp(root_eq, lo, center))
            high = mp.exp(_bisect_mp(root_eq, center, mp.log(b)))
            S = lambda z: schw_interval_entropy(z, b, g)
            assert 0 < d < star < high < b
            # An absolute step of order 10^-30 can exceed d itself for
            # x_b=50. Reduce the step and add guard bits for that scale.
            guard = max(20, 16 - mp.mag(d))
            assert mp.diff(S, d, 2, addprec=guard) > 0 > mp.diff(S, high, 2, addprec=guard)
            residual = max(abs(mp.diff(S, root, addprec=guard)) for root in [d, high])
            assert residual < 10**(12-dps)
            # Hashimoto, Iizuka and Matsuo (HIM) v2, Eqs. (3.15) and (3.18).
            d_asymp = (g**2 / (4*b)) * mp.exp(-b)
            s_min = S(d)
            s_asymp = 1 + (g/2)*(mp.log(16*b**2/xb) + b)
            # Stable difference S - S_asymp when d is tiny.
            shift = mp.sqrt(d/b) * mp.exp((d-b)/2)
            s_diff = 2*d + d**2 + g*(-mp.log1p(d)/2 - d/2 + 2*mp.log1p(-shift))
            assert abs(s_min - s_asymp - s_diff) < 10**(8-dps)
            # HIM (2.7) with the same dimensionless subtraction convention.
            # Solve (g/2)*log(16*b/xb*cosh(t/2)^2) = s_min in r_s units.
            rhs = (2/g)*s_min - mp.log(16*b/xb)
            cross = 2*mp.acosh(mp.exp(rhs/2))
            rows.append({
                "xb": float(xb), "roots": 2,
                "xa_min_minus_1": mp.nstr(d, 16), "xa_max_minus_1": mp.nstr(high, 16),
                "asymptotic_min_minus_1": mp.nstr(d_asymp, 12),
                "rel_err_asymptotic_min_offset": mp.nstr(abs(d - d_asymp)/d, 10),
                "S_isl_over_2SBH": mp.nstr(s_min, 16),
                "S_asymptotic_over_2SBH": mp.nstr(s_asymp, 16),
                "abs_err_normalized_entropy": mp.nstr(abs(s_diff), 10),
                "model_crossing_over_rs": mp.nstr(cross, 14),
                "crossing_minus_lead_over_rs": mp.nstr(cross - 2/g, 10),
                "t_scr_over_rs": mp.nstr(b - d + mp.log(b/d), 12),
                "L_sep_over_xb": mp.nstr((proper(b) - proper(d))/xb, 10),
                "max_abs_slope": mp.nstr(residual, 6),
            })
    return rows


def schw_swave_crossover_L_eq_b(dps=50):
    """Where the horizon-to-collector distance equals its radius."""
    with mp.workdps(dps):
        b = _bisect_mp(lambda z: proper(z) - (1+z), 0, 2)
        return mp.nstr(1+b, 20)


def schw_4d_short_distance_threshold(c_over_S_BH, kappa=0.00554, dps=50):
    """Leading merger for HIM v2 (3.4), x*(D-x)^3=alpha."""
    with mp.workdps(dps):
        ratio, kap = number(c_over_S_BH), number(kappa)
        alpha = mp.pi*kap*ratio/2
        D = (256*alpha/27)**mp.mpf("0.25")
        # Check the original short-distance polynomial and both derivatives.
        f = lambda x: x*(D-x)**3
        assert abs(f(D/4)/alpha-1) < 10**(8-dps)
        assert abs(mp.diff(f, D/4)) < 10**(8-dps)
        assert mp.diff(f, D/4, 2) < 0
        coeff = 2*(128*kap/(27*mp.pi))**mp.mpf("0.25")
        dc_c1 = 2 * D / mp.sqrt(ratio*mp.pi)
        assert abs(dc_c1 * ratio**mp.mpf("0.25") - coeff) < 10**(8-dps)
        return {
            "c_over_S_BH": float(ratio), "kappa": float(kap), "alpha": mp.nstr(alpha, 12),
            "dx_crit_4d_short": mp.nstr(D**2, 14),
            "dc_over_rs_4d_short": mp.nstr(2*D, 14),
            "dc_over_lP_4d_short_at_c1": mp.nstr(dc_c1, 14),
            "coeff_dc_over_c14_SBH14_lP": mp.nstr(coeff, 14),
            "coeff_2d_over_sqrt_c_lP": mp.nstr(mp.sqrt(4/(3*mp.pi)), 14),
        }


# C. Approximate evaporation with a CFT matter interval
def check_evaporating_equations():
    """Differentiate the leading near-horizon functional at fixed U or v.

    All coordinates are in units of the frozen r_s. eps=c/S0; the drift
    r_s'=-eps/96 is kept. Time-independent terms in S_gen/S0 are omitted.
    """
    U, v, Y, vc, eps, s, u, m = sp.symbols("U v Y v_c eps s u m", real=True)
    area = 2*(-eps*v/96 - U*sp.exp(v/2))
    matter = eps/6 * (sp.log(U + Y*sp.exp(-vc/2)) + sp.log(vc-v) + v/4)
    # m=U exp(v/2), u=Y exp(-s/2), s=vc-v.
    substitutions = {U:m*sp.exp(-v/2), Y:u*sp.exp(s/2), vc:v+s}
    dU = sp.simplify((sp.exp(-v/2) * sp.diff(area+matter,U)).subs(substitutions))
    dv = sp.simplify(sp.diff(area+matter,v).subs(substitutions))
    my = eps/48 - eps/(6*s)
    y_eff = eps/16 + eps/(6*s)
    assert sp.simplify(dU - (-2 + eps/(6*(m + u)))) == 0
    assert sp.simplify(dv - (eps/48 - m - eps/(6*s))) == 0
    assert sp.simplify(dU.subs({m:my, u:y_eff})) == 0
    assert sp.simplify(dv.subs(m,my)) == 0
    Y_of_s = sp.exp(s/2) * y_eff
    assert sp.simplify(sp.diff(Y_of_s,s) - eps*sp.exp(s/2)*(3*s-4)*(s+4)/(96*s**2)) == 0
    assert sp.simplify(Y_of_s.subs(s,8) - eps*sp.exp(4)/12) == 0
    return {"scaled_dS_dU":str(dU), "scaled_dS_dv":str(dv),
            "m_y":str(my), "Y":str(Y_of_s), "horizon_crossing_s":8,
            "Y_over_eps_at_crossing":mp.nstr(mp.exp(4)/12,12),
            "formal_static_distance_coefficient":mp.nstr(2*mp.sqrt(mp.exp(4)/(12*mp.pi)),12)}


def evaporating_bh_finite_radius_qes(c_over_S0, xb_list, dps=50):
    """Large-delay branch of Eq. (4.5), with the specified static matching.

    The adiabatic event-horizon shift and static cutoff matching are not
    uniformly accurate when x_b-1 is comparable to c/S0. These are solver
    tests of the assumed model including that formal regime.
    """
    rows = []
    with mp.workdps(dps):
        eps = number(c_over_S0)
        smin = mp.mpf(4)/3

        def log_Y(s):
            s = mp.mpf(s)
            return s/2 + mp.log(eps*(1/mp.mpf(16) + 1/(6*s)))

        for xb_input in xb_list:
            xb = number(xb_input)
            b = xb - 1
            y = b + mp.log(b)  # log[(x_b-1) exp(x_b-1)], static normalization
            if y < log_Y(smin):
                rows.append({"xb":float(xb), "large_delay_root":False})
                continue
            upper = max(2*mp.log(16/eps) + 2*y + 1, 2*smin)
            s = _bisect_mp(lambda z: log_Y(z)-y, smin, upper)
            m = eps/48 - eps/(6*s)
            residual = abs((m + mp.exp(y-s/2))*12/eps - 1)
            assert residual < 10**(8-dps)
            assert (m > 0) == (s > 8) == (y > log_Y(8))
            rows.append({
                "xb":float(xb), "large_delay_root":True,
                "dv_vc_minus_vI_over_rs":mp.nstr(s,14),
                "u_c_minus_vI_over_rs":mp.nstr(s-2*y,14),
                "u_c_minus_vI_asymp":mp.nstr(2*mp.log(16/eps),14),
                "m_y_EH_minus_rI_over_rs":mp.nstr(m,12),
                "r_s_minus_rI_over_rs":mp.nstr(eps/48+m,12),
                "inside_EH_in_model":bool(m > 0),
                "relative_residual":mp.nstr(residual,6),
            })
        return rows, check_evaporating_equations()


def regge_wheeler_peaks():
    """Extrema of the spin-dependent Schwarzschild potentials of Section 4.3."""
    x = sp.Symbol("x", positive=True)
    rows = []
    for label, spin, ell in [("scalar",0,0),("scalar",0,1),("scalar",0,2),
                             ("EM",1,1),("EM",1,2),("graviton",2,2),("graviton",2,3)]:
        V = (1 - 1/x)*(ell*(ell+1)/x**2 + (1-spin**2)/x**3)
        eq = sp.numer(sp.together(sp.diff(V,x)))
        peaks = [rt for rt in sp.solve(eq, x)
                 if rt > 1 and sp.diff(V, x, 2).subs(x, rt) < 0]
        assert len(peaks) == 1
        xp = peaks[0]
        rows.append({
            "mode":label, "s":spin, "l":ell, "x_exact":str(xp),
            "x_peak":round(float(xp),12),
            "d_peak_over_rs":round(float(proper(mp.mpf(str(xp.evalf(20)))-1)),12),
            "V_peak_rs2":round(float(V.subs(x,xp)),12),
        })
    return rows


def stochastic_evaporation_fluctuations():
    """Linearized mass variance for a specified Poisson emission model."""
    tau, B = sp.symbols("tau B", positive=True)
    # tau=1-t/t_evap=(M/M0)^3, B=beta_spec*T0*M0/3.
    V_sol = B * sp.Rational(3,4) * (tau**(-sp.Rational(4,3)) - 1)
    residual = sp.simplify(-sp.diff(V_sol,tau) - 4*V_sol/(3*tau) - B/tau)
    assert residual == 0 and V_sol.subs(tau,1) == 0
    # For a d-dimensional Planck number spectrum proportional to
    # x^(d-1)/(exp(x)-1), the ratio of second to first energy moments
    # divided by T is (d+1)*zeta(d+2)/zeta(d+1).
    with mp.workdps(40):
        def moment(power):
            return mp.quad(lambda x: x**power / mp.expm1(x), [0,1,mp.inf])

        spec_1 = 12 * mp.zeta(3) / mp.pi**2
        spec_3 = 360 * mp.zeta(5) / mp.pi**4
        assert abs(moment(2)/moment(1) - spec_1) < number("1e-30")
        assert abs(moment(4)/moment(3) - spec_3) < number("1e-30")
        rows = []
        for frac in ["0.01", "0.43", "0.54", "0.90"]:
            m = (1 - number(frac))**(mp.mpf(1)/3)
            c1, c3 = [spec*(m**(-4)-1)/8 for spec in [spec_1, spec_3]]
            # r_s0/l_P=sqrt(S0/pi) so sigma_rs/l_P=sqrt(c1/pi).
            rows.append({
                "time_fraction":float(frac), "m_over_M0":mp.nstr(m,10),
                "S0_times_varM_over_M0sq_1D":mp.nstr(c1,10),
                "S0_times_varM_over_M0sq_3D":mp.nstr(c3,10),
                "sqrt_S0_times_sigmaM_over_M0_1D":mp.nstr(mp.sqrt(c1),10),
                "sigma_rs_over_lP_1D":mp.nstr(mp.sqrt(c1/mp.pi),10),
            })
        return {"beta_spec_1D":mp.nstr(spec_1,12), "beta_spec_3D":mp.nstr(spec_3,12),
                "ode_residual":str(residual), "stages":rows}


def convergence_audit():
    """Re-evaluate the critical cutoffs and a tiny offset at three precisions."""
    out = {}
    for dps in [30, 50, 80]:
        jt = jt_critical_cutoff(0.05, dps=dps)
        sc = schw_swave_critical_xb(0.01, dps=dps)
        profile = schw_swave_profile([50], 1e-4, dps=dps)[0]
        out[f"dps_{dps}"] = {
            "jt_rho_c_crit_k0p05": jt["rho_c_crit"],
            "schw_xb_crit_g0p01": sc["xb_crit_swave"],
            "schw_xa_minus_1_xb50_g1e-4": profile["xa_min_minus_1"],
        }
    assert out["dps_30"] == out["dps_50"] == out["dps_80"]
    return out


def main():
    profiles = [1.001, 1.01, 1.1, 1.5, 2, 5, 10, 50]
    evap_rows, evap_sym = evaporating_bh_finite_radius_qes(1e-4, [1.00045, 1.000455] + profiles)
    data = {
        "scope": "Stationarity and consistency checks of the stated effective models only",
        "model_A_JT_thermo": jt_thermo_check(),
        "model_A_JT_critical_cutoff": [
            jt_critical_cutoff(k) for k in [1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.5, 1, 5]],
        "model_A_JT_profile_kappa_0p05": [
            jt_island_solution(rc, 0.05) for rc in [0.6, 0.7, 1, 2, 5, 10]],
        "model_B_fold_polynomial_descending": check_fold_polynomial(),
        "model_B_schw_swave_critical_xb": [
            schw_swave_critical_xb(g) for g in [1e-6, 1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.5]],
        "model_B_schw_4d_short_distance": [
            schw_4d_short_distance_threshold(cs) for cs in [1e-10, 1e-6, 1e-4, 1e-2, 0.1]],
        "model_B_schw_swave_profile_gamma_1e-4": schw_swave_profile([1.0001] + profiles, 1e-4),
        "model_B_horizon_distance_eq_b": schw_swave_crossover_L_eq_b(),
        "model_C_regge_wheeler_peaks": regge_wheeler_peaks(),
        "model_C_evap_qes_c_over_S0_1e-4": evap_rows,
        "model_C_evap_sym": evap_sym,
        "model_C_stochastic_fluctuations": stochastic_evaporation_fluctuations(),
        "convergence_audit": convergence_audit(),
    }
    dest = Path(__file__).with_name("qes_results.json")
    dest.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print("Precision checks:", json.dumps(data["convergence_audit"], indent=2))
    print("4D distance coefficient:",
          data["model_B_schw_4d_short_distance"][0]["coeff_dc_over_c14_SBH14_lP"])
    print("Evaporating model, s at horizon crossing:", evap_sym["horizon_crossing_s"])
    print("Spectrum moment ratios:", [data["model_C_stochastic_fluctuations"][f"beta_spec_{d}D"]
                                      for d in [1,3]])


if __name__ == "__main__":
    main()

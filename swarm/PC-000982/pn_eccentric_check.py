"""Auxiliary small-e checks for the leading flux model in solution.md.

Nonspinning PN coefficients follow Arun et al., arXiv:0711.0302 (8.9)
and arXiv:0908.3854 (4.11), (7.1)-(7.2). The comparison uses the test
mass limit. It is neither a fit nor a strong-field 2GSF calculation.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

import kerr_geodesics as kg
import kerr_sn_solver as snm
import two_timescale_1pa as tt

BASE = Path(__file__).resolve().parent


def pn_eccentric_flux_o_e2_xe(x, nu=0., chi1=0., chi2=0.):
    """Nonspinning instantaneous 0/1PN and leading 1.5PN tail coefficients.

    Return coefficients of nu^0 and nu^1 separately, after factoring out
    (32/5)*nu^2*x^5 or (32/5)*nu^2*x^(7/2). The arguments nu and chi1,
    chi2 retain the original interface. No eccentric spin terms are used.
    """
    if chi1 != 0 or chi2 != 0:
        raise ValueError("This diagnostic is restricted to nonspinning bodies.")
    c0 = -1247./336.
    c1 = -35./12.
    tail = 4*np.pi*x**1.5
    return dict(
        FE0_nu0=1 + x*c0 + tail, FE0_nu1=x*c1,
        FL0_nu0=1 + x*c0 + tail, FL0_nu1=x*c1,
        FE2_nu0=157./24. + x*(10475./672. + 4.5*c0) + tail*(2335./192.),
        FE2_nu1=x*(-1081./36. + 4.5*c1),
        FL2_nu0=23./8. + x*(3019./336. + 3*c0) + tail*(209./32.),
        FL2_nu1=x*(-335./24. + 3*c1),
    )


def verify_sn_vs_pn_eccentric():
    """Compare infinity-flux ratios to the original weak-field proxy."""
    print("Schwarzschild eccentric flux ratios and weak-field proxy")
    rows = []
    for p in [15.0, 20.0, 30.0, 40.0]:
        r = snm.kerr_eccentric_flux_o_e2(0.0, p, l_max=5, e_probe=0.01, n_chi=24, rtol=1e-10, atol=1e-12)
        sn_fe_ratio = r["dE_inf2"] / r["dE_inf0"]
        sn_fl_ratio = r["dL_inf2"] / r["dL_inf0"]
        x0 = 1.0 / p
        # Use the geodesic d(ln x)/dy. Keep the original proxy for
        # e_t^2/e^2. Only 1-6/p is treated as 1PN. The additional 1/p^2
        # is a convention of this mixed-order diagnostic, not a 2PN fit.
        ex_g = kg.kerr_y_expansion(p, 0.0)
        d_ln_x = (2.0 / 3.0) * ex_g["Omega_phi1"] / ex_g["Omega_phi0"]
        et2_over_y = 1.0 - 6.0 * x0 + x0 * x0
        f_pn = pn_eccentric_flux_o_e2_xe(x0, 0.0)
        d_ln_fe0_dx = (-1247.0/336.0 + 6.0 * np.pi * np.sqrt(x0)) / f_pn["FE0_nu0"]
        d_ln_fl0_dx = (-1247.0/336.0 + 6.0 * np.pi * np.sqrt(x0)) / f_pn["FL0_nu0"]
        pn_fe_ratio = 5.0 * d_ln_x + x0 * d_ln_fe0_dx * d_ln_x + (f_pn["FE2_nu0"] / f_pn["FE0_nu0"]) * et2_over_y
        pn_fl_ratio = 3.5 * d_ln_x + x0 * d_ln_fl0_dx * d_ln_x + (f_pn["FL2_nu0"] / f_pn["FL0_nu0"]) * et2_over_y
        # Report residuals without attributing them to a unique source.
        diff_e = sn_fe_ratio - pn_fe_ratio
        diff_l = sn_fl_ratio - pn_fl_ratio
        print(f"  p={p:4.1f}: FE2/FE0 SN={sn_fe_ratio:+.6f} proxy={pn_fe_ratio:+.6f} (diff={diff_e:+.5f}, diff*p^2={diff_e*p*p:+.1f}) | FL2/FL0 SN={sn_fl_ratio:+.6f} proxy={pn_fl_ratio:+.6f} (diff={diff_l:+.5f}, diff*p^2={diff_l*p*p:+.1f})")
        rows.append(dict(p=p, sn_fe=sn_fe_ratio, pn_fe=pn_fe_ratio, sn_fl=sn_fl_ratio, pn_fl=pn_fl_ratio))
    return rows


def check_o_e4_truncation():
    """Quantify the O(e_i^4) remainder when truncating the exact 0PA evolution at O(e_i^2)
    using Peters-Mathews 0PN orbit-averaged evolution
    over the example interval p: 12 -> 6.5.
    """
    print("\n=== O(e_i^4) Remainder Check (Exact PM 0PN vs O(e_i^2) Truncation, p: 12 -> 6.5) ===")
    p_i, p_f = 12.0, 6.5
    # Exact 0PN PM rates in (p, y=e^2):
    #   dp/dt = -(64/5) p^{-3} (1 - y)^{3/2} (1 + (7/8) y)
    #   dy/dt = -(608/15) p^{-4} y (1 - y)^{3/2} (1 + (121/304) y)
    #   Om0   = p^{-3/2} (1 - y)^{3/2}  [exact Newtonian mean motion in (p, y)!]
    from scipy.integrate import solve_ivp
    def run_pm(yi, trunc_y1=False):
        def rhs(t, st):
            pv, yv, _ = st
            if trunc_y1:
                dp = -(64.0 / 5.0) * (pv ** -3) * (1.0 + (-1.5 + 0.875) * yv)
                dy = -(608.0 / 15.0) * (pv ** -4) * yv
                om = (pv ** -1.5) * (1.0 - 1.5 * yv)
            else:
                dp = -(64.0 / 5.0) * (pv ** -3) * ((1.0 - yv) ** 1.5) * (1.0 + (7.0 / 8.0) * yv)
                dy = -(608.0 / 15.0) * (pv ** -4) * yv * ((1.0 - yv) ** 1.5) * (1.0 + (121.0 / 304.0) * yv)
                om = (pv ** -1.5) * ((1.0 - yv) ** 1.5)
            return [dp, dy, om]
        def stop(t, st): return st[0] - p_f
        stop.terminal = True
        stop.direction = -1.0
        sol = solve_ivp(rhs, (0, 1e6), [p_i, yi, 0.0], method="DOP853", rtol=1e-12, atol=1e-14, events=stop)
        if sol.status != 1:
            raise RuntimeError("0PN trajectory did not reach final radius")
        return float(sol.y_events[0][0][2]), float(sol.y_events[0][0][1])

    phi_circ, _ = run_pm(0.0, False)
    rows = []
    for ei in [0.05, 0.10, 0.15, 0.20, 0.30]:
        yi = ei * ei
        phi_ex, yf_ex = run_pm(yi, False)
        phi_tr, yf_tr = run_pm(yi, True)
        dphi_e2 = phi_tr - phi_circ
        rem_e4 = phi_ex - phi_tr
        frac = abs(rem_e4) / max(1e-15, abs(dphi_e2))
        print(f"  e_i={ei:.2f}: dPhi_O(e^2)={dphi_e2:+.4f}, O(e^4) rem={rem_e4:+.4f} (rel={frac:.4f}, rem/e_i^4={rem_e4/ei**4:+.2f}), e_f={math.sqrt(yf_ex):.4f}")
        rows.append(dict(e_i=ei, dPhi_e2_0pa=dphi_e2, rem_e4_0pa=rem_e4, rel_rem=frac, e_f=math.sqrt(yf_ex)))
    return rows


def refined_pcrit():
    """Locate the zero of a local spline through four Schwarzschild rates."""
    settings = dict(l_max=7, e_probe=.005, n_chi=24, n_asym=6,
                    rtol=1.e-10, atol=1.e-12)
    rows = []
    for p in (6.60, 6.66, 6.679, 6.72):
        r = snm.kerr_eccentric_flux_o_e2(0., p, **settings)
        rates = tt.flux_to_py_rates(p, 0., r["dE_tot0"], r["dE_tot2"],
                                    r["dL_tot0"], r["dL_tot2"])
        rows.append(dict(p=p, alpha0=rates["alpha0"],
                         FE2_over_FE0=r["dE_tot2"]/r["dE_tot0"],
                         FL2_over_FL0=r["dL_tot2"]/r["dL_tot0"]))
        print(f"l_max=7, p={p:g}, alpha_0={rates['alpha0']:.10g}", flush=True)
    rate = CubicSpline([r["p"] for r in rows], [r["alpha0"] for r in rows])
    root = brentq(rate, rows[0]["p"], rows[-1]["p"])
    print(f"Refined p_crit(0)={root:.9f}")
    return dict(p_crit_schw_l7=root, p_crit_schw_l7_rows=rows,
                p_crit_settings=settings)


if __name__ == "__main__":
    data = dict(o_e4_remainder=check_o_e4_truncation(),
                **refined_pcrit(), pn_comparison=verify_sn_vs_pn_eccentric())
    (BASE / "data").mkdir(exist_ok=True)
    (BASE / "data/o_e4_and_pcrit.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n")

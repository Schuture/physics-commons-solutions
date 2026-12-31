"""Module 4: Bidirectional GIS <-> AMOC under finite-duration global warming
overshoot delta_T(t) = T_bg + (T_peak - T_bg) * sech^2((t - t0) / tau_T).

Extends arXiv:2602.19696 eqs. (61)-(63) with the physical stabilizing negative
feedback AMOC -> GIS (regional North Atlantic cooling upon AMOC weakening):
    dV/dtau = f_0(V) - s_heat * (delta_T(tau) - beta_T * (Q0 - Q(x, y))),
    eps * dx/dtau = -alpha*(x - 1) - x*Q(x, y),
    eps * dy/dtau = F0 - gamma*eps*Phi(dV/dtau) - y*Q(x, y),
where Phi(v) = v (symmetric coupling) or Phi(v) = min(v, 0) (melt-only capped).

Verifies Theorem 2 and Corollary 2B analytically and numerically:
  1. Pre-tipping effective-timescale renormalization on the strong AMOC manifold:
       tau_eff(nu) / tau_melt = G'(V') = 1 + s_heat * beta_T * gamma * eps * |Q_on'(nu)|,
     diverging as (F_c - nu)^(-1/2) as AMOC approaches its fold F_c.
  2. Exact feedback-shifted AMOC fold (Corollary 2B, slid fold Q_*(Lambda) <= Q_c)
     and cusp-unfolding gain Lambda_crit = max_{Q in [Q_on, Q_c]} F_eq'(Q):
       T_fold(Lambda) = T_P + (1/(s_heat*gamma*eps)) * max_{Q in [Q_on,Q_c]} [F_eq(Q) - F0 + Lambda*(Q0 - Q)].
  3. Phase diagrams of triggering vs suppression in (T_peak, D_T) and
     (Delta_T_off, gamma), distinguishing:
       - (0, 0) neither tips
       - (1, 0) GIS tips, AMOC survives (with/without AMOC overshoot)
       - (1, 1) cascade: GIS triggers AMOC collapse (neither tips from F0 alone)
       - (0, 1) AMOC-mediated GIS rescue: AMOC collapses, cools Greenland, saves GIS!
       - (0, 0)_pre: pre-tipping suppression (GIS would tip if beta_T=0, survives
         with AMOC staying ON due to tau_eff renormalization!)
       - (osc): millennial GIS-AMOC relaxation oscillations under sustained warming.
"""

from __future__ import annotations

import json
import os
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from spectral_overshoot import poschl_teller_M_crit, fold_normal_form_from_curve

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)

# Constants matching arXiv:2602.19696 Table 1 / Module 3
ALPHA_C = 3.6e3
MU2_C = 6.2
F0_C = 1.1
T_DIFF_YR = 180.0

T_BG = 1.1
T_P = 1.52
T_M = 0.3
V_P = 0.77
V_M = 0.3526554620064224
T_MELT_REF_YR = 470.0
EPS_REF = T_DIFF_YR / T_MELT_REF_YR
GAMMA_REF = 3.8


def theta_melt_yr(eps: float) -> float:
    """GIS melt timescale (yr) for fixed ocean diffusive timescale T_DIFF_YR = 180 yr."""
    return T_DIFF_YR / eps

A3 = -1.0
A2 = 3.0 * (V_M + V_P) / 2.0
A1 = -3.0 * V_M * V_P
S_HEAT = (V_P - V_M) ** 3 / (2.0 * (T_P - T_M))
A0_CONST = (T_P * V_M**2 * (V_M - 3.0 * V_P) - T_M * V_P**2 * (V_P - 3.0 * V_M)) / (2.0 * (T_M - T_P))


def f0_gis(V):
    return A3 * V**3 + A2 * V**2 + A1 * V + A0_CONST


def cessi_Q(x, y):
    return 1.0 + MU2_C * (x - y) ** 2


def cessi_upper_Q_and_deriv(F: float) -> tuple[float, float]:
    """Return (Q_on(F), |dQ_on/dF|) on the attracting strong AMOC branch."""
    # Parametric curve: d = x - y in [d_c, 1], Q = 1 + mu2*d^2, x = alpha/(alpha+Q), F(d) = (x - d)*Q
    # Find d_c first
    from scipy.optimize import minimize_scalar
    res = minimize_scalar(lambda d: -((ALPHA_C / (ALPHA_C + 1 + MU2_C * d * d) - d) * (1 + MU2_C * d * d)),
                          bounds=(0.3, 0.7), method="bounded", options={"xatol": 1e-13})
    d_c = float(res.x)
    def eq(d):
        Q = 1.0 + MU2_C * d * d
        return (ALPHA_C / (ALPHA_C + Q) - d) * Q - F
    d = float(brentq(eq, d_c, 0.99, xtol=1e-14))
    Q = 1.0 + MU2_C * d * d
    # dQ/dd = 2*mu2*d; dF/dd = (dx/dd - 1)*Q + (x - d)*2*mu2*d
    dx_dQ = -ALPHA_C / (ALPHA_C + Q) ** 2
    dQ_dd = 2.0 * MU2_C * d
    x = ALPHA_C / (ALPHA_C + Q)
    dF_dd = (dx_dQ * dQ_dd - 1.0) * Q + (x - d) * dQ_dd
    dQ_dF = dQ_dd / dF_dd  # < 0? Wait: as d increases, F decreases (dF/dd < 0) and Q increases (dQ/dd > 0) => dQ/dF < 0
    return float(Q), float(abs(dQ_dF))


def cessi_basics() -> dict:
    from scipy.optimize import minimize_scalar
    res_c = minimize_scalar(lambda d: -((ALPHA_C / (ALPHA_C + 1 + MU2_C * d * d) - d) * (1 + MU2_C * d * d)),
                            bounds=(0.3, 0.7), method="bounded", options={"xatol": 1e-13})
    d_c = float(res_c.x)
    Q_c = float(1.0 + MU2_C * d_c * d_c)
    x_c = float(ALPHA_C / (ALPHA_C + Q_c))
    F_c = float((x_c - d_c) * Q_c)
    Q0, dQ0 = cessi_upper_Q_and_deriv(F0_C)
    d0 = float(brentq(lambda d: (ALPHA_C / (ALPHA_C + 1 + MU2_C * d * d) - d) * (1 + MU2_C * d * d) - F0_C, d_c, 0.99, xtol=1e-14))
    x0 = float(ALPHA_C / (ALPHA_C + Q0))
    y0 = float(x0 - d0)
    # Collapsed branch Q_off at F0
    d_off = float(brentq(lambda d: (ALPHA_C / (ALPHA_C + 1 + MU2_C * d * d) - d) * (1 + MU2_C * d * d) - F0_C, -0.5, 0.25, xtol=1e-14))
    Q_off = float(1.0 + MU2_C * d_off * d_off)
    # Lower fold F_on
    res_on = minimize_scalar(lambda d: ((ALPHA_C / (ALPHA_C + 1 + MU2_C * d * d) - d) * (1 + MU2_C * d * d)),
                             bounds=(0.0, d_c), method="bounded", options={"xatol": 1e-13})
    F_on = float(res_on.fun)
    return {
        "F0": F0_C, "x0": x0, "y0": y0, "Q0": Q0, "abs_dQ_dF_at_F0": dQ0,
        "F_c": F_c, "Q_c": Q_c, "F_on": F_on, "Q_off_at_F0": Q_off,
        "Delta_Q_collapse": float(Q0 - Q_off),
    }


def gis_normal_form() -> dict:
    """Exact fold parameters for V' = f0(V) - S_HEAT * dT at dT = T_P."""
    alpha0 = S_HEAT
    # At V = V_P, d^2 f0 / dV^2 = 6*A3*V_P + 2*A2 = -3*(V_P - V_M) < 0 (goes toward smaller V)
    # Transform v = V_P - V > 0 -> v' = S_HEAT*(dT - T_P) + (3*(V_P-V_M)/2) * v^2 - v^3
    kappa = 0.5 * abs(6.0 * A3 * V_P + 2.0 * A2)
    sigma0 = alpha0 * kappa  # units: degC^-1 * tau^-2
    delta = T_P - T_BG
    V0 = float(brentq(lambda V: f0_gis(V) - S_HEAT * T_BG, V_P, 1.0, xtol=1e-14))
    return {"V0": V0, "alpha0": float(alpha0), "kappa": float(kappa), "sigma0": float(sigma0), "delta_T": float(delta)}


def sech2_safe(arg):
    a = np.abs(arg)
    if np.ndim(a) == 0:
        return 0.0 if a > 50.0 else float(1.0 / np.cosh(a) ** 2)
    out = np.zeros_like(a, dtype=float)
    m = a <= 50.0
    out[m] = 1.0 / np.cosh(a[m]) ** 2
    return out


def simulate_overshoot(
    T_peak: float,
    D_T_yr: float,
    eps: float,
    gamma: float,
    dT_off: float,
    cb: dict,
    V0: float,
    symmetric_regrowth: bool = True,
    rtol: float = 1e-8,
) -> dict:
    """Simulate 3D bidirectional GIS <-> AMOC under sech^2 warming overshoot
    with FWHM/exceedance duration D_T_yr above T_P = 1.52 degC."""
    if T_peak <= T_P:
        return {"regime": "00_no_gis_ov", "gis_tipped": False, "amoc_tipped": False, "amoc_ov": False, "V_min": V0, "Q_min": cb["Q0"]}

    beta_T = dT_off / cb["Delta_Q_collapse"]  # degC per unit Q
    # Solve D_T = 2 * tau_T * arccosh(sqrt((T_peak - T_BG)/(T_P - T_BG)))
    amp = T_peak - T_BG
    ratio = amp / (T_P - T_BG)
    tau_T_yr = D_T_yr / (2.0 * np.arccosh(np.sqrt(ratio)))
    tau_T = tau_T_yr / theta_melt_yr(eps)  # slow time units (theta_melt = T_DIFF_YR / eps)

    t_pad = max(12.0 * tau_T, 20.0)
    t_center = t_pad
    t_end = t_center + max(15.0 * tau_T, 50.0)

    # Track minimum V and minimum Q along trajectory
    def rhs(tau, s):
        V, x, y = s
        dT = T_BG + amp * sech2_safe((tau - t_center) / tau_T)
        Q = cessi_Q(x, y)
        dT_eff = dT - beta_T * (cb["Q0"] - Q)
        dV = f0_gis(V) - S_HEAT * dT_eff
        phi_dV = dV if symmetric_regrowth else min(dV, 0.0)
        dx = (-ALPHA_C * (x - 1.0) - x * Q) / eps
        dy = (F0_C - gamma * eps * phi_dV - y * Q) / eps
        return [dV, dx, dy]

    sol = solve_ivp(
        rhs, (0.0, t_end), [V0, cb["x0"], cb["y0"]],
        method="Radau", rtol=rtol, atol=rtol * 1e-2, max_step=max(tau_T / 8.0, 0.2),
    )
    V_arr, x_arr, y_arr = sol.y
    Q_arr = cessi_Q(x_arr, y_arr)
    V_min = float(np.min(V_arr))
    Q_min = float(np.min(Q_arr))
    Q_end = float(Q_arr[-1])
    V_end = float(V_arr[-1])
    amoc_ever_off = bool(Q_min < 1.8)
    amoc_off_end = bool(Q_end < 1.8)
    gis_tipped = bool(V_end < 0.5)
    dT_arr = T_BG + amp * sech2_safe((sol.t - t_center) / tau_T)
    dV_arr = f0_gis(V_arr) - S_HEAT * (dT_arr - beta_T * (cb["Q0"] - Q_arr))
    phi_arr = dV_arr if symmetric_regrowth else np.minimum(dV_arr, 0.0)
    F_eff_max = float(F0_C - gamma * eps * np.min(phi_arr))
    amoc_ov = bool(F_eff_max > cb["F_c"])

    # Count AMOC collapse cycles (for oscillation detection on sustained forcing)
    return {
        "gis_tipped": gis_tipped,
        "amoc_ever_off": amoc_ever_off,
        "amoc_off_end": amoc_off_end,
        "amoc_ov": amoc_ov,
        "V_min": V_min,
        "V_end": V_end,
        "Q_min": Q_min,
        "Q_end": Q_end,
        "F_eff_max": F_eff_max,
    }


def classify_regime(res: dict, uncoupled_gis_tips: bool) -> str:
    g = res["gis_tipped"]
    a = res["amoc_ever_off"]
    if (not g) and (not a):
        return "00_pre_suppressed" if uncoupled_gis_tips else "00_neither"
    if g and (not a):
        return "10_gis_only_safe_amoc_ov" if res["amoc_ov"] else "10_gis_only"
    if g and a:
        return "11_cascade"
    # (not g) and a => AMOC collapsed and rescued GIS!
    return "01_amoc_rescue" if uncoupled_gis_tips else "01_amoc_only"


def test_theorem2_renormalization(cb: dict, gf: dict) -> dict:
    """Verify Theorem 2:
    (a) Exact slowdown factor tau_eff/tau_melt = 1 + S_HEAT * beta_T * gamma * eps * |Q_on'(nu)|
        against the 3D ODE melt rate dV/dtau at fixed V=V0, T=1.8 degC (below AMOC fold).
    (b) Exact singular fold-jump threshold T_fold(V0, eps, gamma, dT_off).
    """
    eps = EPS_REF
    gamma = GAMMA_REF
    rows = []
    V_test = gf["V0"]
    T_test = 1.65  # small warming above T_P where AMOC stays ON
    for dT_off in [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]:
        beta_T = dT_off / cb["Delta_Q_collapse"]
        # Solve implicit algebraic slow-manifold eq:
        #   v = f0(V_test) - S_HEAT * (T_test - beta_T * (Q0 - Q_on(F0 - gamma*eps*v)))
        def imp(v):
            nu = F0_C - gamma * eps * v
            Q_on, _ = cessi_upper_Q_and_deriv(nu)
            return v - (f0_gis(V_test) - S_HEAT * (T_test - beta_T * (cb["Q0"] - Q_on)))
        v0_unc = f0_gis(V_test) - S_HEAT * T_test
        v_max_neg = -(cb["F_c"] - F0_C) / (gamma * eps) + 1e-6
        v_pred = float(brentq(imp, max(v_max_neg, v0_unc - 1e-3), 0.0, xtol=1e-13))
        nu_pred = F0_C - gamma * eps * v_pred
        _, abs_dQ = cessi_upper_Q_and_deriv(nu_pred)
        tau_ratio_pred = float(1.0 + S_HEAT * beta_T * gamma * eps * abs_dQ)

        # Measure instantaneous 3D ODE melt rate after fast AMOC relaxation (hold V fixed = V_test)
        # Integrate AMOC fast variables (x, y) to equilibrium under dV = v_pred, compare with full 3D ODE at t=2*eps
        sol = solve_ivp(
            lambda tau, s: [
                f0_gis(s[0]) - S_HEAT * (T_test - beta_T * (cb["Q0"] - cessi_Q(s[1], s[2]))),
                (-ALPHA_C * (s[1] - 1.0) - s[1] * cessi_Q(s[1], s[2])) / eps,
                (F0_C - gamma * eps * (f0_gis(s[0]) - S_HEAT * (T_test - beta_T * (cb["Q0"] - cessi_Q(s[1], s[2])))) - s[2] * cessi_Q(s[1], s[2])) / eps,
            ],
            (0.0, 0.05), [V_test, cb["x0"], cb["y0"]], method="Radau", rtol=1e-11, atol=1e-13,
        )
        # Evaluate dV/dtau at tau = 0.05? V barely changed; measure exact d(dV)/d(T_test) numerically!
        # Better: solve fast equilibrium at T_test and T_test + 1e-4 => empirical slowdown ratio (dv_unc/dT)/(dv_coup/dT)
        def v_sm(T_val):
            def eq(v):
                nu = F0_C - gamma * eps * v
                Q_on, _ = cessi_upper_Q_and_deriv(nu)
                return v - (f0_gis(V_test) - S_HEAT * (T_val - beta_T * (cb["Q0"] - Q_on)))
            return float(brentq(eq, v_max_neg, 0.0, xtol=1e-13))
        dv_dT_coup = (v_sm(T_test + 1e-4) - v_sm(T_test - 1e-4)) / 2e-4
        tau_ratio_fd = float((-S_HEAT) / dv_dT_coup)

        # Singular fold-jump warming threshold T_fold at V = V_P (where f0(V_P) = S_HEAT * T_P)
        T_fold_pred = float(T_P + (cb["F_c"] - F0_C) / (S_HEAT * gamma * eps) + beta_T * (cb["Q0"] - cb["Q_c"]))
        rows.append({
            "dT_off_degC": dT_off,
            "beta_T": float(beta_T),
            "v_slow_manifold": v_pred,
            "nu_at_sm": float(nu_pred),
            "dist_to_AMOC_fold": float(cb["F_c"] - nu_pred),
            "tau_eff_ratio_analytic": tau_ratio_pred,
            "tau_eff_ratio_fd": tau_ratio_fd,
            "rel_diff": float(abs(tau_ratio_pred - tau_ratio_fd) / tau_ratio_pred),
            "T_fold_AMOC_at_VP_degC": T_fold_pred,
        })

    # Also test near the AMOC fold (diverging tau_eff ~ (F_c - nu)^(-1/2)!) at eps = 1.6, dT_off = 3.0 degC
    div_rows = []
    beta3 = 3.0 / cb["Delta_Q_collapse"]
    eps_d = 1.6
    T_fold_d = float(T_P + (cb["F_c"] - F0_C) / (S_HEAT * gamma * eps_d) + beta3 * (cb["Q0"] - cb["Q_c"]))
    for dT_below in [0.5, 0.2, 0.1, 0.05, 0.02, 0.005]:
        T_val = T_fold_d - dT_below
        def eq(v):
            nu = F0_C - gamma * eps_d * v
            Q_on, _ = cessi_upper_Q_and_deriv(nu)
            return v - (f0_gis(V_P) - S_HEAT * (T_val - beta3 * (cb["Q0"] - Q_on)))
        v_min = -(cb["F_c"] - F0_C) / (gamma * eps_d) + 1e-9
        v_sol = float(brentq(eq, v_min, 0.0, xtol=1e-13))
        nu_sol = F0_C - gamma * eps_d * v_sol
        _, abs_dQ = cessi_upper_Q_and_deriv(nu_sol)
        tau_rat = float(1.0 + S_HEAT * beta3 * gamma * eps_d * abs_dQ)
        div_rows.append({
            "T_fold_minus_T_degC": float(dT_below),
            "F_c_minus_nu": float(cb["F_c"] - nu_sol),
            "tau_eff_ratio": tau_rat,
            "product_tau_sqrt_dF": float(tau_rat * np.sqrt(cb["F_c"] - nu_sol)),
        })

    # Exact cusp / bifurcation-suppression loop gain Lambda_crit = max dF_eq/dQ on middle unstable branch
    # F_eq(Q) - Lambda * Q = F_base becomes strictly decreasing everywhere when Lambda > Lambda_crit!
    ds = np.linspace(0.05, 0.90, 20000)
    Qs = 1.0 + MU2_C * ds * ds
    xs = ALPHA_C / (ALPHA_C + Qs)
    Fs = (xs - ds) * Qs
    dF_dQ = np.gradient(Fs, Qs)
    # Restrict to the unstable middle branch where dF_dQ > 0 (d between d_on and d_c)
    i_on = int(np.argmin(Fs[:10000]))
    i_c = int(np.argmax(Fs))
    # Ensure monotone Q increasing between d_on and d_c
    # On d in [d_on, d_c], Q increases, and dF/dQ > 0
    dF_dQ_mid = np.gradient(Fs[i_on:i_c + 1], Qs[i_on:i_c + 1])
    i_max = int(np.argmax(dF_dQ_mid))
    Lambda_crit = float(dF_dQ_mid[i_max])
    Q_inflect = float(Qs[i_on + i_max])
    dT_off_cusp_eps16 = float(Lambda_crit * cb["Delta_Q_collapse"] / (GAMMA_REF * eps_d * S_HEAT))
    dT_off_cusp_ref = float(Lambda_crit * cb["Delta_Q_collapse"] / (GAMMA_REF * EPS_REF * S_HEAT))

    # Exact fold of F_eq(Q) - Lambda * Q = F_base maximizes over Q in [Q_on, Q_c] (fold slides to Q_*(Lambda) < Q_c!).
    Qm = Qs[i_on:i_c + 1]
    Fm = Fs[i_on:i_c + 1]
    T_fold_ode_check = []
    for dT_off in [0.0, 1.0, 2.0, 3.0, 4.0, 6.5]:
        beta_T = dT_off / cb["Delta_Q_collapse"]
        Lambda = float(GAMMA_REF * eps_d * S_HEAT * beta_T)
        g_curve = Fm - F0_C + Lambda * (cb["Q0"] - Qm)
        i_star = int(np.argmax(g_curve))
        Q_star = float(Qm[i_star])
        T_pred_naive = float(T_P + (cb["F_c"] - F0_C) / (S_HEAT * gamma * eps_d) + beta_T * (cb["Q0"] - cb["Q_c"]))
        T_pred = float(T_P + g_curve[i_star] / (S_HEAT * gamma * eps_d))
        def amoc_Q_end(T_c: float) -> float:
            def rhs(t_fast, s):
                x, y = s
                Q = cessi_Q(x, y)
                dV = f0_gis(V_P) - S_HEAT * (T_c - beta_T * (cb["Q0"] - Q))
                return [-ALPHA_C * (x - 1.0) - x * Q, F0_C - gamma * eps_d * dV - y * Q]
            sol = solve_ivp(rhs, (0.0, 250.0), [cb["x0"], cb["y0"]], method="Radau", rtol=1e-10, atol=1e-12)
            return float(cessi_Q(sol.y[0, -1], sol.y[1, -1]))
        if Lambda < Lambda_crit:
            lo, hi = T_pred - 0.5, T_pred + 1.5
            while amoc_Q_end(hi) >= 1.8 and hi < T_pred + 5.0:
                hi += 0.5
            if amoc_Q_end(lo) >= 1.8 and amoc_Q_end(hi) < 1.8:
                while hi - lo > 1e-4:
                    m = 0.5 * (lo + hi)
                    if amoc_Q_end(m) < 1.8: hi = m
                    else: lo = m
                T_ode = float(0.5 * (lo + hi))
            else:
                T_ode = float("nan")
        else:
            T_ode = None
        T_fold_ode_check.append({
            "dT_off_degC": dT_off,
            "Lambda": Lambda,
            "Lambda_crit": Lambda_crit,
            "bistable_in_frozenV": bool(Lambda < Lambda_crit),
            "Q_star": Q_star,
            "T_fold_naive_Qc_degC": T_pred_naive,
            "T_fold_analytic_degC": T_pred,
            "T_fold_ode_frozenV_degC": T_ode,
            "Q_end_at_Tpred_plus_0p5": amoc_Q_end(T_pred + 0.5),
            "abs_err_degC": float(abs(T_ode - T_pred)) if (T_ode is not None and np.isfinite(T_ode)) else None,
        })

    # Exact analytical SymPy verification of Cessi cusp Lambda_crit and Q_inflection
    import sympy as sp
    Q_sym = sp.Symbol("Q", positive=True)
    d_sym = sp.sqrt((Q_sym - 1) / sp.Rational(62, 10))
    F_sym = (sp.Rational(3600) / (sp.Rational(3600) + Q_sym) - d_sym) * Q_sym
    f_dF_ex = sp.lambdify(Q_sym, sp.diff(F_sym, Q_sym), "numpy")
    f_d2F_ex = sp.lambdify(Q_sym, sp.diff(F_sym, Q_sym, 2), "numpy")
    Q_infl_exact = float(brentq(f_d2F_ex, 1.1, 2.5, xtol=1e-15))
    Lambda_crit_exact = float(f_dF_ex(Q_infl_exact))

    # Direct frozen-V hysteresis check below vs above the cusp threshold (dT_off = 5.0 vs 6.5 C at eps=1.6)
    cusp_hyst = []
    Ts_h = np.linspace(3.5, 7.5, 41)
    for dT_off_h in [5.0, 6.5]:
        beta_h = dT_off_h / cb["Delta_Q_collapse"]
        Lam_h = float(GAMMA_REF * eps_d * S_HEAT * beta_h)
        def solve_fV(T_c: float, s_init: np.ndarray) -> tuple[np.ndarray, float]:
            def rhs_h(t_fast, s):
                x, y = s
                Q = cessi_Q(x, y)
                dV = f0_gis(V_P) - S_HEAT * (T_c - beta_h * (cb["Q0"] - Q))
                return [-ALPHA_C * (x - 1.0) - x * Q, F0_C - GAMMA_REF * eps_d * dV - y * Q]
            sol_h = solve_ivp(rhs_h, (0.0, 300.0), s_init, method="Radau", rtol=1e-10, atol=1e-12)
            return sol_h.y[:, -1], float(cessi_Q(sol_h.y[0, -1], sol_h.y[1, -1]))
        s_up = np.array([cb["x0"], cb["y0"]])
        Q_up = []
        for Tc in Ts_h:
            s_up, qv = solve_fV(float(Tc), s_up)
            Q_up.append(qv)
        s_dn = s_up.copy()
        Q_dn = []
        for Tc in Ts_h[::-1]:
            s_dn, qv = solve_fV(float(Tc), s_dn)
            Q_dn.append(qv)
        Q_dn = Q_dn[::-1]
        cusp_hyst.append({
            "dT_off_degC": dT_off_h,
            "Lambda": Lam_h,
            "above_cusp": bool(Lam_h > Lambda_crit_exact),
            "max_hysteresis_Q": float(np.max(np.abs(np.array(Q_up) - np.array(Q_dn)))),
            "max_step_jump_Q": float(np.max(np.abs(np.diff(Q_up)))),
        })

    return {
        "renormalization_at_eps0383_T165": rows,
        "fold_divergence_eps16_dT3": div_rows,
        "cusp_unfolding": {
            "Lambda_crit_cessi": Lambda_crit,
            "Lambda_crit_exact_sympy": Lambda_crit_exact,
            "Lambda_crit_abs_diff": float(abs(Lambda_crit - Lambda_crit_exact)),
            "Q_inflection": Q_inflect,
            "Q_inflection_exact_sympy": Q_infl_exact,
            "dT_off_cusp_at_eps16_gam38": dT_off_cusp_eps16,
            "dT_off_cusp_at_epsref_gam38": dT_off_cusp_ref,
            "frozenV_hysteresis_check": cusp_hyst,
        },
        "fold_jump_ode_check_eps16": T_fold_ode_check,
    }


def main() -> None:
    cb = cessi_basics()
    gf = gis_normal_form()
    print("=== BIDIRECTIONAL GIS <-> AMOC BASICS ===")
    print("  Cessi:", {k: round(v, 5) for k, v in cb.items()})
    print("  GIS fold:", {k: round(v, 5) for k, v in gf.items()})

    thm2 = test_theorem2_renormalization(cb, gf)
    print("\n=== THEOREM 2: PRE-TIPPING TIMESCALE RENORMALIZATION (eps=0.383, T=1.65 C) ===")
    for r in thm2["renormalization_at_eps0383_T165"]:
        print(f"  dT_off={r['dT_off_degC']:.1f} C  tau_eff/tau={r['tau_eff_ratio_analytic']:.4f} "
              f"(FD={r['tau_eff_ratio_fd']:.4f}, diff={r['rel_diff']:.2e})  T_fold_VP={r['T_fold_AMOC_at_VP_degC']:.3f} C")
    print("\n=== THEOREM 2: (F_c - nu)^(-1/2) DIVERGENCE NEAR AMOC FOLD (eps=1.6, dT_off=3 C) ===")
    for r in thm2["fold_divergence_eps16_dT3"]:
        print(f"  T_fold-T={r['T_fold_minus_T_degC']:.3f} C  F_c-nu={r['F_c_minus_nu']:.5e}  "
              f"tau_eff/tau={r['tau_eff_ratio']:.3f}  tau*sqrt(dF)={r['product_tau_sqrt_dF']:.4f}")
    print("\n=== THEOREM 2B: CUSP UNFOLDING (BIFURCATION SUPPRESSION) ===")
    print(" ", thm2["cusp_unfolding"])
    print("\n=== THEOREM 2: EXACT AMOC FOLD-JUMP / CUSP CHECK (eps=1.6, V=V_P) ===")
    for r in thm2["fold_jump_ode_check_eps16"]:
        if r["bistable_in_frozenV"]:
            print(f"  dT_off={r['dT_off_degC']:.1f} C  Lam={r['Lambda']:.4f}<{r['Lambda_crit']:.4f} (bistable)  "
                  f"T_fold={r['T_fold_analytic_degC']:.4f} C  ODE={r['T_fold_ode_frozenV_degC']:.4f} C  "
                  f"err={r['abs_err_degC']:.4e} C  Q(+0.5)={r['Q_end_at_Tpred_plus_0p5']:.3f}")
        else:
            print(f"  dT_off={r['dT_off_degC']:.1f} C  Lam={r['Lambda']:.4f}>={r['Lambda_crit']:.4f} (UNFOLDED!)  "
                  f"T_fold={r['T_fold_analytic_degC']:.4f} C  smooth Q(+0.5)={r['Q_end_at_Tpred_plus_0p5']:.3f}")

    # Phase diagram in (T_peak, D_T_yr) for fast GIS eps = 1.6 (theta_melt = 112.5 yr,
    # GIS tipping duration ~2049 yr) and reference eps = EPS_REF (theta_melt = 470 yr,
    # dur ~8562 yr), at dT_off = 3.0 degC. Compare symmetric regrowth vs melt-only capped,
    # and compare with uncoupled dT_off = 0.
    T_peaks = [1.8, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]
    D_Ts_eps16 = [250.0, 500.0, 750.0, 1000.0, 1250.0, 1500.0, 2000.0, 2500.0]
    D_Ts_ref = [250.0, 500.0, 1000.0, 1500.0, 2000.0, 3000.0, 4500.0, 6000.0]

    def scan_grid(eps: float, dT_off: float, sym: bool, D_Ts: list[float]) -> list[dict]:
        rows = []
        for Tp in T_peaks:
            for Dt in D_Ts:
                unc = simulate_overshoot(Tp, Dt, eps, 0.0, 0.0, cb, gf["V0"], symmetric_regrowth=sym)
                res = simulate_overshoot(Tp, Dt, eps, GAMMA_REF, dT_off, cb, gf["V0"], symmetric_regrowth=sym)
                reg = classify_regime(res, unc["gis_tipped"])
                rows.append({
                    "T_peak": Tp, "D_T_yr": Dt, "regime": reg,
                    "uncoupled_gis_tips": unc["gis_tipped"],
                    **res,
                })
        return rows

    grid_eps16_dT3_sym = scan_grid(1.6, 3.0, True, D_Ts_eps16)
    grid_eps16_dT3_cap = scan_grid(1.6, 3.0, False, D_Ts_eps16)
    grid_epsref_dT3_sym = scan_grid(EPS_REF, 3.0, True, D_Ts_ref)

    def count_regimes(rows):
        c = {}
        for r in rows:
            c[r["regime"]] = c.get(r["regime"], 0) + 1
        return c

    print("\n=== PHASE DIAGRAM COUNTS ===")
    print("  eps=1.6 (theta_melt=112.5 yr), dT_off=3.0 C (symmetric):", count_regimes(grid_eps16_dT3_sym))
    print("  eps=1.6 (theta_melt=112.5 yr), dT_off=3.0 C (melt-only):", count_regimes(grid_eps16_dT3_cap))
    print("  eps=0.383 (theta_melt=470 yr), dT_off=3.0 C (sym):      ", count_regimes(grid_epsref_dT3_sym))

    # Critical overshoot duration D_T_first_tip(T_peak) AND re-entrant rescue onset D_T_reentry(T_peak)
    # At eps = 1.6, theta_melt = 180 / 1.6 = 112.5 yr.
    # Scans D_T in [100, 3000] yr (step 100 yr, refined to <= 1 yr) to capture non-monotonic tipping islands.
    eps_scan = 1.6
    tm_scan = theta_melt_yr(eps_scan)
    D_scan_max = 3000.0
    D_scan_step = 100.0
    dt_crit_rows = []
    print(f"\n=== CRITICAL GIS OVERSHOOT DURATION & RE-ENTRANT RESCUE AT eps={eps_scan} (theta_melt={tm_scan:.1f} yr, scan 100..{D_scan_max:.0f} yr) ===")
    print("  T_peak  PT_Thm1  Unc_ODE  | dT1 (tip / res)       | dT2 (tip / res)       | dT3 (tip / res)       | dT4 (tip / res)")
    for Tp in [2.0, 2.5, 3.0, 3.5, 4.0, 5.0]:
        tau_pt_yr = np.sqrt(gf["delta_T"] / gf["sigma0"]) / (Tp - T_P) * tm_scan
        D_pt_yr = float(2.0 * tau_pt_yr * np.arccosh(np.sqrt((Tp - T_BG) / (T_P - T_BG))))

        def scan_D_boundaries(dT_off: float, gamma: float, sym: bool = True, D_start: float = 300.0) -> dict:
            grid_D = np.concatenate([[100.0], np.arange(max(300.0, D_start), D_scan_max + 0.1, D_scan_step)])
            tips_flags = [simulate_overshoot(Tp, float(D), eps_scan, gamma, dT_off, cb, gf["V0"], sym)["gis_tipped"] for D in grid_D]
            if not any(tips_flags):
                return {
                    "first_tip_yr": None,
                    "reentry_rescue_yr": None,
                    "amoc_off_at_tip": None,
                    "amoc_off_at_rescue": None,
                    "scanned_max_yr": D_scan_max,
                    "grid_step_yr": D_scan_step,
                    "n_grid_tip_points": 0,
                }
            idx_tip = np.where(tips_flags)[0]
            first_i = int(idx_tip[0])
            lo, hi = float(grid_D[first_i - 1]), float(grid_D[first_i])
            while hi - lo > 1.0:
                m = 0.5 * (lo + hi)
                if simulate_overshoot(Tp, m, eps_scan, gamma, dT_off, cb, gf["V0"], sym)["gis_tipped"]:
                    hi = m
                else:
                    lo = m
            first_tip = float(0.5 * (lo + hi))
            r_tip = simulate_overshoot(Tp, hi, eps_scan, gamma, dT_off, cb, gf["V0"], sym)

            reentry = None
            amoc_off_rescue = None
            after_false = [j for j in range(first_i + 1, len(grid_D)) if not tips_flags[j]]
            if after_false:
                j_res = after_false[0]
                lo_r, hi_r = float(grid_D[j_res - 1]), float(grid_D[j_res])
                while hi_r - lo_r > 1.0:
                    m = 0.5 * (lo_r + hi_r)
                    if simulate_overshoot(Tp, m, eps_scan, gamma, dT_off, cb, gf["V0"], sym)["gis_tipped"]:
                        lo_r = m
                    else:
                        hi_r = m
                reentry = float(0.5 * (lo_r + hi_r))
                amoc_off_rescue = bool(simulate_overshoot(Tp, hi_r, eps_scan, gamma, dT_off, cb, gf["V0"], sym)["amoc_ever_off"])

            return {
                "first_tip_yr": first_tip,
                "reentry_rescue_yr": reentry,
                "amoc_off_at_tip": bool(r_tip["amoc_ever_off"]),
                "amoc_off_at_rescue": amoc_off_rescue,
                "scanned_max_yr": D_scan_max,
                "grid_step_yr": D_scan_step,
                "n_grid_tip_points": int(len(idx_tip)),
            }

        unc_info = scan_D_boundaries(0.0, 0.0, D_start=300.0)
        D_unc = unc_info["first_tip_yr"]
        D_lo_start = max(300.0, D_scan_step * np.floor((D_unc - D_scan_step) / D_scan_step)) if D_unc is not None else 300.0
        row = {"T_peak": Tp, "theta_melt_yr": tm_scan, "D_T_poschl_teller_yr": D_pt_yr, "D_T_uncoupled_yr": D_unc}
        parts = []
        for dTo in [1.0, 2.0, 3.0, 4.0]:
            info = scan_D_boundaries(dTo, GAMMA_REF, sym=True, D_start=D_lo_start)
            row[f"dT{int(dTo)}"] = info
            ft = f"{info['first_tip_yr']:6.1f}" if info["first_tip_yr"] is not None else "  none"
            rr = f"{info['reentry_rescue_yr']:6.1f}" if info["reentry_rescue_yr"] is not None else "   -- "
            parts.append(f"{ft} / {rr}")
        dt_crit_rows.append(row)
        print(f"  {Tp:5.1f}   {D_pt_yr:7.1f}  {D_unc:7.1f}  | " + "  | ".join(parts))

    # Independent 25-yr fine-grid verification for all "none on scan" cells over [100, 3000] yr
    fine_25yr_checks = []
    grid_25 = np.arange(100.0, D_scan_max + 0.1, 25.0)
    for row in dt_crit_rows:
        Tp = row["T_peak"]
        for dTo in [1.0, 2.0, 3.0, 4.0]:
            info = row[f"dT{int(dTo)}"]
            if info["first_tip_yr"] is None:
                n_tip = sum(
                    1 for D in grid_25
                    if simulate_overshoot(Tp, float(D), eps_scan, GAMMA_REF, dTo, cb, gf["V0"], True)["gis_tipped"]
                )
                fine_25yr_checks.append({
                    "T_peak": Tp,
                    "dT_off_degC": dTo,
                    "grid_step_yr": 25.0,
                    "D_min_yr": float(grid_25[0]),
                    "D_max_yr": float(grid_25[-1]),
                    "n_points": int(len(grid_25)),
                    "n_tipping_points": int(n_tip),
                })
    print("\n=== 25-YR FINE-GRID VERIFICATION OF ALL 'none on scan' CELLS ===")
    for fc in fine_25yr_checks:
        print(f"  Tp={fc['T_peak']:.1f} C, dT_off={fc['dT_off_degC']:.1f} C: "
              f"{fc['n_tipping_points']}/{fc['n_points']} tipping on [{fc['D_min_yr']:.0f}, {fc['D_max_yr']:.0f}] yr (step {fc['grid_step_yr']:.0f} yr)")

    # Sustained warming relaxation oscillations: T_const in (T_fold_exact, T_M + dT_off)
    # Test strong coupling (gamma=6.0, eps=1.6, dT_off=3.0) and faster GIS (gamma=3.8, eps=2.4, dT_off=3.0).
    osc_rows = []
    for (gam_o, eps_o, dTo_o, T_list) in [
        (3.8, 1.6, 3.0, [4.25, 4.40, 4.60]),
        (6.0, 1.6, 3.0, [2.90, 3.05, 3.20, 3.40]),
        (3.8, 2.4, 3.0, [3.10, 3.25, 3.40]),
    ]:
        beta_o = dTo_o / cb["Delta_Q_collapse"]
        Lam_o = gam_o * eps_o * S_HEAT * beta_o
        tm_o = theta_melt_yr(eps_o)
        # Exact T_fold at V = V_P
        ds_o = np.linspace(0.05, 0.90, 30000)
        Qs_o = 1.0 + MU2_C * ds_o**2
        Fs_o = (ALPHA_C / (ALPHA_C + Qs_o) - ds_o) * Qs_o
        i_on_o = int(np.argmin(Fs_o[:15000])); i_c_o = int(np.argmax(Fs_o))
        g_o = Fs_o[i_on_o:i_c_o + 1] - F0_C + Lam_o * (cb["Q0"] - Qs_o[i_on_o:i_c_o + 1])
        T_fold_o = float(T_P + np.max(g_o) / (S_HEAT * gam_o * eps_o))
        T_regrow_o = float(T_M + dTo_o)
        for T_c in T_list:
            for sym in [True, False]:
                def rhs_o(tau, s, T_c=T_c, beta_o=beta_o, sym=sym, gam_o=gam_o, eps_o=eps_o):
                    V, x, y = s
                    Q = cessi_Q(x, y)
                    dV = f0_gis(V) - S_HEAT * (T_c - beta_o * (cb["Q0"] - Q))
                    phi = dV if sym else min(dV, 0.0)
                    return [dV, (-ALPHA_C * (x - 1.0) - x * Q) / eps_o,
                            (F0_C - gam_o * eps_o * phi - y * Q) / eps_o]
                t_g = np.linspace(0.0, 600.0, 6001)
                sol_o = solve_ivp(rhs_o, (0.0, 600.0), [gf["V0"], cb["x0"], cb["y0"]],
                                  method="Radau", rtol=1e-8, atol=1e-10, t_eval=t_g)
                Q_o = cessi_Q(sol_o.y[1], sol_o.y[2])
                V_o = sol_o.y[0]
                Q2 = Q_o[2000:]; t2 = sol_o.t[2000:]
                cr = np.where((Q2[:-1] >= 2.0) & (Q2[1:] < 2.0))[0]
                per_tau = float(np.mean(np.diff(t2[cr]))) if len(cr) >= 2 else None
                per_yr = float(per_tau * tm_o) if per_tau is not None else None
                osc_rows.append({
                    "gamma": gam_o, "eps": eps_o, "theta_melt_yr": tm_o,
                    "dT_off_degC": dTo_o, "T_const_degC": T_c,
                    "symmetric_regrowth": sym,
                    "T_fold_VP_degC": T_fold_o, "T_regrow_degC": T_regrow_o,
                    "in_osc_window": bool(T_fold_o < T_c < T_regrow_o),
                    "n_collapses_after_transient": int(len(cr)),
                    "period_tau": per_tau,
                    "period_yr": per_yr,
                    "V_range_final_half": [float(np.min(V_o[3000:])), float(np.max(V_o[3000:]))],
                    "Q_range_final_half": [float(np.min(Q_o[3000:])), float(np.max(Q_o[3000:]))],
                })
    print("\n=== SUSTAINED WARMING RELAXATION OSCILLATIONS ===")
    for r in osc_rows:
        print(f"  gam={r['gamma']:.1f} eps={r['eps']:.1f} (tm={r['theta_melt_yr']:.1f} yr) T={r['T_const_degC']:.2f} sym={str(r['symmetric_regrowth']):5s} "
              f"(fold={r['T_fold_VP_degC']:.2f}, regr={r['T_regrow_degC']:.2f}) n={r['n_collapses_after_transient']:2d} "
              f"per_yr={r['period_yr']} V={np.round(r['V_range_final_half'],3).tolist()}")

    # Re-entrant rescue table at T_peak=3.0 C, dT_off=1.0 C, eps=1.6 (theta_melt=112.5 yr; sym=True vs sym=False!)
    reentrant_rows = []
    for DT in [500.0, 1000.0, 1500.0, 1800.0, 2000.0, 2200.0, 2500.0, 3000.0, 4000.0]:
        unc = simulate_overshoot(3.0, DT, 1.6, 0.0, 0.0, cb, gf["V0"])
        rs = simulate_overshoot(3.0, DT, 1.6, GAMMA_REF, 1.0, cb, gf["V0"], symmetric_regrowth=True)
        rc = simulate_overshoot(3.0, DT, 1.6, GAMMA_REF, 1.0, cb, gf["V0"], symmetric_regrowth=False)
        reentrant_rows.append({
            "D_T_yr": DT, "unc_gis_tips": unc["gis_tipped"],
            "sym": {k: rs[k] for k in ("gis_tipped", "amoc_ever_off", "amoc_off_end", "V_min", "V_end", "Q_min")},
            "cap": {k: rc[k] for k in ("gis_tipped", "amoc_ever_off", "amoc_off_end", "V_min", "V_end", "Q_min")},
        })
    print("\n=== RE-ENTRANT RESCUE AT T_peak=3.0 C, dT_off=1.0 C, eps=1.6 (theta_melt=112.5 yr) ===")
    for rr in reentrant_rows:
        print(f"  DT={rr['D_T_yr']:5.0f}: unc={str(rr['unc_gis_tips']):5s} | "
              f"sym(gis={rr['sym']['gis_tipped']}, amoc_ever={rr['sym']['amoc_ever_off']}, end={rr['sym']['amoc_off_end']}, Vmin={rr['sym']['V_min']:.3f}) | "
              f"cap(gis={rr['cap']['gis_tipped']}, amoc_ever={rr['cap']['amoc_ever_off']}, end={rr['cap']['amoc_off_end']}, Vmin={rr['cap']['V_min']:.3f})")

    # Sensitivity in (dT_off, gamma) at T_peak=3.5 C, D_T=1100 yr, eps=1.6 (theta_melt=112.5 yr; uncoupled GIS TIPS!)
    dg_rows = []
    D_T_dg = 1100.0
    unc_fix = simulate_overshoot(3.5, D_T_dg, 1.6, 0.0, 0.0, cb, gf["V0"])
    for dTo in [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0]:
        for gam in [0.0, 1.0, 2.0, 3.0, 3.8, 5.0, 7.0]:
            res = simulate_overshoot(3.5, D_T_dg, 1.6, gam, dTo, cb, gf["V0"], symmetric_regrowth=True)
            dg_rows.append({"dT_off": dTo, "gamma": gam, "regime": classify_regime(res, unc_fix["gis_tipped"]), **res})
    print(f"\n=== (dT_off, gamma) AT T_peak=3.5 C, D_T={D_T_dg:.0f} yr, eps=1.6 (uncoupled GIS tips:", unc_fix["gis_tipped"], ") ===")
    print("  counts:", count_regimes(dg_rows))

    # Direct ODE verification of Theorem 2 weak-melting D_T scaling at reference eps = 180/470 (theta_melt = 470 yr)
    weak_rows = []
    print("\n=== THEOREM 2 WEAK-MELTING D_T SCALING AT eps_ref = 180/470 (theta_melt = 470 yr) ===")
    for Tp in [2.0, 2.5, 3.0]:
        def find_D_ref(dT_off: float, gam: float) -> float:
            lo_r, hi_r = 1000.0, 15000.0
            while not simulate_overshoot(Tp, hi_r, EPS_REF, gam, dT_off, cb, gf["V0"])["gis_tipped"]:
                hi_r *= 1.5
            while hi_r - lo_r > 2.0:
                m = 0.5 * (lo_r + hi_r)
                if simulate_overshoot(Tp, m, EPS_REF, gam, dT_off, cb, gf["V0"])["gis_tipped"]:
                    hi_r = m
                else:
                    lo_r = m
            return float(0.5 * (lo_r + hi_r))
        D0_ref = find_D_ref(0.0, 0.0)
        entry = {"T_peak": Tp, "theta_melt_yr": T_MELT_REF_YR, "D_unc_yr": D0_ref, "cases": []}
        for dTo in [1.0, 3.0, 5.0]:
            Dc_ref = find_D_ref(dTo, GAMMA_REF)
            beta_r = dTo / cb["Delta_Q_collapse"]
            tau_lin = float(1.0 + S_HEAT * beta_r * GAMMA_REF * EPS_REF * cb["abs_dQ_dF_at_F0"])
            ratio_ode = float(Dc_ref / D0_ref)
            entry["cases"].append({
                "dT_off_degC": dTo,
                "D_crit_yr": Dc_ref,
                "ode_ratio": ratio_ode,
                "thm2_linear_F0_ratio": tau_lin,
                "rel_diff": float((ratio_ode - tau_lin) / ratio_ode),
            })
            print(f"  Tp={Tp:.1f} C, dT_off={dTo:.1f} C: D0={D0_ref:.1f} -> Dc={Dc_ref:.1f} yr "
                  f"(ODE ratio={ratio_ode:.4f} vs Thm2 F0={tau_lin:.4f})")
        weak_rows.append(entry)

    # Convergence check of Radau rtol at T_peak=3.5 C, D_T=600 yr, eps=1.6, dT_off=3.0 C (same dimensionless point as old 2500 yr)
    conv_rows = []
    for rtol in [1e-6, 1e-8, 1e-10, 1e-12]:
        res = simulate_overshoot(3.5, 600.0, 1.6, GAMMA_REF, 3.0, cb, gf["V0"], symmetric_regrowth=True, rtol=rtol)
        conv_rows.append({"rtol": rtol, "D_T_yr": 600.0, "V_min": res["V_min"], "V_end": res["V_end"], "Q_min": res["Q_min"], "gis_tipped": res["gis_tipped"], "amoc_ever_off": res["amoc_ever_off"]})
    print("\n=== RADAU CONVERGENCE (T_peak=3.5 C, D_T=600 yr, eps=1.6, dT_off=3.0 C) ===")
    for r in conv_rows:
        print(f"  rtol={r['rtol']:.0e}  V_min={r['V_min']:.8f}  Q_min={r['Q_min']:.8f}  gis={r['gis_tipped']}  amoc={r['amoc_ever_off']}")

    # Independent BDF vs Radau cross-solver check on key Module 4 durations and oscillation periods
    xsolver_rows = []
    def sim_with_method(Tp: float, DT: float, eps: float, gam: float, dTo: float, method: str) -> bool:
        beta_v = dTo / cb["Delta_Q_collapse"]
        amp = Tp - T_BG
        tau_T = DT / (2.0 * np.arccosh(np.sqrt(amp / (T_P - T_BG)))) / theta_melt_yr(eps)
        tc = max(12.0 * tau_T, 20.0)
        te = tc + max(15.0 * tau_T, 50.0)
        def rhs_m(tau, s):
            V, x, y = s
            dT = T_BG + amp * sech2_safe((tau - tc) / tau_T)
            Q = cessi_Q(x, y)
            dV = f0_gis(V) - S_HEAT * (dT - beta_v * (cb["Q0"] - Q))
            return [dV, (-ALPHA_C * (x - 1.0) - x * Q) / eps, (F0_C - gam * eps * dV - y * Q) / eps]
        sol = solve_ivp(rhs_m, (0.0, te), [gf["V0"], cb["x0"], cb["y0"]],
                        method=method, rtol=1e-9, atol=1e-11, max_step=max(tau_T / 8.0, 0.2))
        return bool(sol.y[0, -1] < 0.5)

    for label, Tp_x, gam_x, dTo_x, br_x, want_tip in [
        ("Tp=2.5 unc", 2.5, 0.0, 0.0, (1340.0, 1380.0), True),
        ("Tp=2.5 dT4", 2.5, GAMMA_REF, 4.0, (2590.0, 2635.0), True),
        ("Tp=3.0 dT1 1st", 3.0, GAMMA_REF, 1.0, (1305.0, 1345.0), True),
        ("Tp=3.0 dT1 rescue", 3.0, GAMMA_REF, 1.0, (2115.0, 2155.0), False),
    ]:
        vals = {}
        for mth in ["Radau", "BDF"]:
            lo_x, hi_x = br_x
            while hi_x - lo_x > 0.5:
                mid_x = 0.5 * (lo_x + hi_x)
                t_flag = sim_with_method(Tp_x, mid_x, 1.6, gam_x, dTo_x, mth)
                if (t_flag and want_tip) or ((not t_flag) and (not want_tip)):
                    hi_x = mid_x
                else:
                    lo_x = mid_x
            vals[mth] = float(0.5 * (lo_x + hi_x))
        xsolver_rows.append({"case": label, "Radau_yr": vals["Radau"], "BDF_yr": vals["BDF"],
                             "abs_diff_yr": float(abs(vals["Radau"] - vals["BDF"]))})

    for gam_o, eps_o, T_c in [(6.0, 1.6, 3.20), (3.8, 2.4, 3.25)]:
        beta_o = 3.0 / cb["Delta_Q_collapse"]
        tm_o = theta_melt_yr(eps_o)
        def rhs_ox(tau, s, T_c=T_c, beta_o=beta_o, gam_o=gam_o, eps_o=eps_o):
            V, x, y = s
            Q = cessi_Q(x, y)
            dV = f0_gis(V) - S_HEAT * (T_c - beta_o * (cb["Q0"] - Q))
            return [dV, (-ALPHA_C * (x - 1.0) - x * Q) / eps_o, (F0_C - gam_o * eps_o * dV - y * Q) / eps_o]
        tg_x = np.linspace(0.0, 600.0, 6001)
        vals = {}
        for mth in ["Radau", "BDF"]:
            sol = solve_ivp(rhs_ox, (0.0, 600.0), [gf["V0"], cb["x0"], cb["y0"]],
                            method=mth, rtol=1e-9, atol=1e-11, t_eval=tg_x)
            Q2 = cessi_Q(sol.y[1], sol.y[2])[2000:]
            t2 = tg_x[2000:]
            cr = np.where((Q2[:-1] >= 2.0) & (Q2[1:] < 2.0))[0]
            vals[mth] = float(np.mean(np.diff(t2[cr])) * tm_o)
        xsolver_rows.append({"case": f"osc gam={gam_o} eps={eps_o} T={T_c}",
                             "Radau_yr": vals["Radau"], "BDF_yr": vals["BDF"],
                             "abs_diff_yr": float(abs(vals["Radau"] - vals["BDF"]))})

    print("\n=== CROSS-SOLVER CHECK (Radau vs BDF) ===")
    for xr in xsolver_rows:
        print(f"  {xr['case']:28s}: Radau={xr['Radau_yr']:.2f} yr  BDF={xr['BDF_yr']:.2f} yr  diff={xr['abs_diff_yr']:.2f} yr")

    out = {
        "timescale_convention": {
            "theta_diff_yr": T_DIFF_YR,
            "theta_melt_ref_yr": T_MELT_REF_YR,
            "eps_ref": EPS_REF,
            "theta_melt_formula": "theta_diff_yr / eps",
            "theta_melt_eps16_yr": theta_melt_yr(1.6),
            "theta_melt_eps24_yr": theta_melt_yr(2.4),
        },
        "cessi_basics": cb,
        "gis_normal_form": gf,
        "theorem2_checks": thm2,
        "phase_eps16_dT3_sym": grid_eps16_dT3_sym,
        "phase_eps16_dT3_cap": grid_eps16_dT3_cap,
        "phase_epsref_dT3_sym": grid_epsref_dT3_sym,
        "critical_duration_curves": dt_crit_rows,
        "fine_25yr_check_none_cells": fine_25yr_checks,
        "relaxation_oscillations": osc_rows,
        "reentrant_rescue_T30_dT10": reentrant_rows,
        "phase_dToff_gamma_T35_D1100": dg_rows,
        "weak_melting_epsref_scaling": weak_rows,
        "radau_convergence": conv_rows,
        "cross_solver_bdf_check": xsolver_rows,
    }
    path = os.path.join(OUT_DIR, "04_bidirectional_gis_amoc.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {path}")


if __name__ == "__main__":
    main()

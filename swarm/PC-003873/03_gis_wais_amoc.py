"""Module 3: GIS -> AMOC (arXiv:2602.19696 Sec. 4.2) and competing-pulse
GIS + WAIS -> AMOC suppression (5-box Cimatoribus model from
Sinet et al. 2024, ESD 15:859-873).

Part 3A: Exact 3D GIS -> AMOC model from Sinet et al. (2026) / CascAnalytics.jl.
  Compares full 3D ODE boundary gamma_c(eps), Corollary 3.1, Result 3.1,
  Theorem 1 (Schrodinger on exact meltwater pulse -V'(t)), and the safe-volume
  bound gamma * Delta_V <= 2*sqrt(delta/sigma0) (following from the sharp 1D
  eigenvalue bound of Hundertmark, Lieb & Thomas 1998, arXiv:math-ph/9806012).
  Verifies both the adiabatic limit (eps -> 0) and the impulsive limit (eps -> inf).

Part 3B: Reproduction and dynamical lag-shift analysis of competing-pulse
  GIS + WAIS -> AMOC suppression in the exact 5-box Cimatoribus (2014) AMOC
  model from Sinet et al. (2024, ESD 15:859-873, Secs. 3-4, Figs. 2 & 4,
  Appendix A; with physical units Sv, m^3, yr and eq. A14 typo fixed to
  V_ts = (L_xA * L_y / 2) * D consistent with eq. A5).
  Reproduces the P_N = 1000 yr stabilization region across P_S in [90, 1612] yr
  (matching their Fig. 2d, upper limit P_S ~ 1600 yr, and small-P_S tip near
  Delta_t_max ~ -150 yr vs intermediate-P_S midpoint near -95 yr), contrasts it
  with Theorem 1's 1D-fold parity symmetry (Delta_t_max <-> -Delta_t_max),
  extracts the linearized 5-box differential first-moment lag (tau_S - tau_N),
  extends Sinet et al.'s (2024, Sec. 4 & Fig. 4) slow-forcing rate scaling
  from r = 0.25 down to r = 0.03125 to compare with -r*(tau_S - tau_N), and
  runs an internal 5-box same-box routing ablation at P_N = 1000 yr.
"""

from __future__ import annotations

import json
import os
import numpy as np
from scipy.integrate import solve_ivp, trapezoid
from scipy.optimize import brentq, root

from spectral_overshoot import (
    analytic_bounds,
    fold_normal_form_from_curve,
    schrodinger_critical_scale,
    schrodinger_ground_shift,
)

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)

# === Part 3A constants (arXiv:2602.19696 Table 1 & CascAnalytics.jl) ===
ALPHA_C = 3.6e3
MU2_C = 6.2
F0_C = 1.1
T_DIFF_YR = 180.0

T_F = 1.1
T_P = 1.52
T_M = 0.3
V_P = 0.77
V_M = 0.3526554620064224
T_MELT_YR = 470.0
EPS_REF = T_DIFF_YR / T_MELT_YR
GAMMA_REF = 3.8

A3 = -1.0
A2 = 3.0 * (V_M + V_P) / 2.0
A1 = -3.0 * V_M * V_P
S_HEAT = (V_P - V_M) ** 3 / (2.0 * (T_P - T_M))  # > 0 so f_G = f0(V) - S_HEAT * dT
A0_CONST = (T_P * V_M**2 * (V_M - 3.0 * V_P) - T_M * V_P**2 * (V_P - 3.0 * V_M)) / (2.0 * (T_M - T_P))


def gis_rhs(V: float | np.ndarray, dT: float | np.ndarray) -> float | np.ndarray:
    return A3 * V**3 + A2 * V**2 + A1 * V - S_HEAT * dT + A0_CONST


def cessi_Q(x, y):
    return 1.0 + MU2_C * (x - y) ** 2


def cessi_fold_and_normal_form() -> dict:
    ds = np.linspace(0.05, 0.95, 20000)
    Qs = 1.0 + MU2_C * ds**2
    xs = ALPHA_C / (ALPHA_C + Qs)
    ys = xs - ds
    Fs = ys * Qs
    i_fc = int(np.argmax(Fs))
    # Refine fold with scipy
    from scipy.optimize import minimize_scalar

    def neg_F(d):
        Q = 1.0 + MU2_C * d * d
        x = ALPHA_C / (ALPHA_C + Q)
        return -((x - d) * Q)

    res = minimize_scalar(neg_F, bounds=(ds[i_fc - 2], ds[i_fc + 2]), method="bounded", options={"xatol": 1e-13})
    d_c = float(res.x)
    Q_c = float(1.0 + MU2_C * d_c * d_c)
    x_c = float(ALPHA_C / (ALPHA_C + Q_c))
    y_c = float(x_c - d_c)
    F_c = float(y_c * Q_c)

    # Reference at F0
    def eq_F0(d):
        Q = 1.0 + MU2_C * d * d
        x = ALPHA_C / (ALPHA_C + Q)
        return (x - d) * Q - F0_C

    d0 = float(brentq(eq_F0, d_c, 0.95, xtol=1e-14))
    Q0 = float(1.0 + MU2_C * d0 * d0)
    x0 = float(ALPHA_C / (ALPHA_C + Q0))
    y0 = float(x0 - d0)

    # Lower fold (AMOC recovery threshold F_on)
    i_on = int(np.argmin(Fs[:i_fc]))
    res_on = minimize_scalar(lambda d: -neg_F(d), bounds=(ds[max(i_on - 2, 0)], ds[i_on + 2]),
                             method="bounded", options={"xatol": 1e-13})
    d_on = float(res_on.x)
    Q_on = float(1.0 + MU2_C * d_on * d_on)
    F_on = float(-neg_F(d_on))

    # Leading eigenvalue along strong branch near F_c -> sigma0 and F
    dnu_arr = np.logspace(-7, -3, 12)
    lam_arr = np.empty_like(dnu_arr)
    for i, dnu in enumerate(dnu_arr):
        Fi = F_c - dnu
        di = float(brentq(lambda d: (ALPHA_C / (ALPHA_C + 1 + MU2_C * d**2) - d) * (1 + MU2_C * d**2) - Fi, d_c, d0, xtol=1e-14))
        Qi = 1.0 + MU2_C * di**2
        xi = ALPHA_C / (ALPHA_C + Qi)
        yi = xi - di
        J = np.array([
            [-ALPHA_C - Qi - 2 * xi * di * MU2_C, 2 * xi * di * MU2_C],
            [-2 * yi * di * MU2_C, -Qi + 2 * yi * di * MU2_C],
        ])
        lam_arr[i] = float(np.max(np.real(np.linalg.eigvals(J))))
    sigma0 = fold_normal_form_from_curve(F_c - dnu_arr, lam_arr, F_c)

    # Exact A1 center-manifold check at (x_c, y_c, F_c)
    Jc = np.array([
        [-ALPHA_C - Q_c - 2 * x_c * d_c * MU2_C, 2 * x_c * d_c * MU2_C],
        [-2 * y_c * d_c * MU2_C, -Q_c + 2 * y_c * d_c * MU2_C],
    ])
    ev, ec = np.linalg.eig(Jc)
    v0 = np.real(ec[:, np.argmin(np.abs(ev))])
    evL, ecL = np.linalg.eig(Jc.T)
    w0 = np.real(ecL[:, np.argmin(np.abs(evL))])
    w0 /= float(np.dot(w0, v0))
    alpha0 = float(np.dot(w0, np.array([0.0, 1.0])))
    if alpha0 < 0:
        v0, w0, alpha0 = -v0, -w0, -alpha0
    h = 1e-5
    def g(x, y):
        Q = 1.0 + MU2_C * (x - y) ** 2
        return np.array([-ALPHA_C * (x - 1.0) - x * Q, F_c - y * Q])
    d2g = (g(x_c + h * v0[0], y_c + h * v0[1]) - 2 * g(x_c, y_c) + g(x_c - h * v0[0], y_c - h * v0[1])) / (h * h)
    sigma0_a1 = float(0.5 * alpha0 * np.dot(w0, d2g))

    return {
        "F0": F0_C, "x0": x0, "y0": y0, "Q0": Q0,
        "F_c": F_c, "x_c": x_c, "y_c": y_c, "Q_c": Q_c, "d_c": d_c,
        "F_on": F_on, "Q_on": Q_on,
        "delta": float(F_c - F0_C),
        "sigma0_limit": float(sigma0),
        "sigma0_a1": float(sigma0_a1),
        "F_sinet": float(np.sqrt(2.0 * sigma0_a1)),
        "k": float(np.sqrt(sigma0_a1 * (F_c - F0_C))),
        "eig_fast_at_fold": float(np.min(np.real(ev))),
    }


def run_part_3a(cf: dict) -> dict:
    """GIS -> AMOC (arXiv:2602.19696 Sec. 4.2)."""
    r = 1e-4
    # Reference GIS equilibrium at T_F = 1.1
    V0 = float(brentq(lambda V: gis_rhs(V, T_F), V_P, 1.0, xtol=1e-14))
    # Integrate GIS trajectory in slow time tau with dT = T_F + r*tau
    tau_end = 3.0 * 0.9 / r
    sol_g = solve_ivp(lambda tau, V: [gis_rhs(V[0], T_F + r * tau)],
                      (0.0, tau_end), [V0], method="Radau", rtol=1e-12, atol=1e-14, max_step=20.0)
    tau = sol_g.t
    V = sol_g.y[0]
    flux = -gis_rhs(V, T_F + r * tau)  # -V'(tau) > 0
    idmax = int(np.argmax(flux))
    tau_max = float(tau[idmax])
    # Re-integrate tightly around tau_max
    w_L = min(tau_max, 40.0)
    w_R = min(tau_end - tau_max, 30.0)
    sol_f = solve_ivp(lambda tau, V: [gis_rhs(V[0], T_F + r * tau)],
                      (0.0, tau_max + w_R), [V0], method="Radau", rtol=1e-12, atol=1e-14,
                      max_step=0.2, dense_output=True)
    tau_win = np.linspace(tau_max - w_L, tau_max + w_R, 4001)
    Vw = sol_f.sol(tau_win)[0]
    flux_w = -gis_rhs(Vw, T_F + r * tau_win)
    idmax2 = int(np.argmax(flux_w))
    tau_max = float(tau_win[idmax2])
    V_max = float(Vw[idmax2])
    flux_max = float(flux_w[idmax2])

    # GIS tipping duration at reference eps (30% of max flux)
    above = np.where(flux_w > 0.3 * flux_max)[0]
    tip_dur_ref_yr = float((tau_win[above[-1]] - tau_win[above[0]]) * T_MELT_YR)
    # Total GIS volume drop across transition window
    dV_total = float(trapezoid(np.maximum(flux_w, 0.0), tau_win))

    # Corollary 3.1 transformed parameters (Property 3.1 of arXiv:2602.19696)
    # eps_tilde = eps * (3*A3*A1 - A2^2) / (9*A3)
    # gamma_tilde = gamma * (A2^2 - 3*A3*A1)**0.5 / (3*|A3|)
    eps_fac = (3.0 * A3 * A1 - A2**2) / (9.0 * A3)
    gam_fac = np.sqrt(A2**2 - 3.0 * A3 * A1) / (3.0 * abs(A3))

    # Result 3.1 S coefficient (eq. 10) for c = -f(V, dT)
    df_V = 3 * A3 * V_max**2 + 2 * A2 * V_max + A1
    d2f_V = 6 * A3 * V_max + 2 * A2
    f_val = gis_rhs(V_max, T_F + r * tau_max)
    dc = -df_V
    d2c = -d2f_V
    d2f_t = -S_HEAT * r
    S_val = float(d2c * f_val**2 + dc * df_V * f_val + dc * d2f_t)  # < 0

    delta = cf["delta"]
    sigma0 = cf["sigma0_a1"]
    F_sinet = cf["F_sinet"]
    I_imp = 2.0 * np.sqrt(delta / sigma0)
    # Total dimensionless meltwater integral = gamma * dV_total
    gamma_sobolev = float(I_imp / dV_total)

    eps_list = [0.5, 1.0, 1.4, 1.6, 2.0, 2.4, 3.0, 3.3, 6.0, 12.0]
    rows = []
    print("\n=== PART 3A: GIS -> AMOC (r=1e-4, ref eps=%.4f, ref dur=%.0f yr, dV=%.4f) ===" % (EPS_REF, tip_dur_ref_yr, dV_total))
    print(f"  Cessi fold: F_c={cf['F_c']:.5f}, delta={delta:.5f}, sigma0={sigma0:.5f}, F={F_sinet:.5f}, I_imp={I_imp:.5f}")
    print(f"  Safe-volume limit (HLT 1998 / Sobolev, all speeds): gamma <= {gamma_sobolev:.4f}")
    print("  eps    dur_yr  g_3D     g_Thm1   g_Res31  g_Cor31  Thm1_err  Res31_err  V/I_imp")

    for eps in eps_list:
        t_fast = (tau_win - tau_max) / eps
        p_unit = eps * np.maximum(flux_w, 0.0)
        g_no = float(delta / (eps * flux_max))
        g_thm1 = schrodinger_critical_scale(t_fast, p_unit, delta, sigma0, bracket=(0.5 * g_no, 20.0 * g_no), rtol=1e-10, order=4)

        def res31_eq(g):
            return F_sinet * (g * eps * flux_max - delta) / np.sqrt(g * eps**3 * (-S_val)) - 1.0
        g_res31 = float(brentq(res31_eq, g_no + 1e-12, max(g_no * 50.0, 100.0), rtol=1e-12))

        et = eps * eps_fac
        def cor31_eq(g):
            gt = g * gam_fac
            return (F_sinet / 4.0) * (4.0 * gt * et - delta) / np.sqrt(6.0 * et**3 * gt) - 1.0
        g_no_cor = delta / (4.0 * et * gam_fac)
        g_cor31 = float(brentq(cor31_eq, g_no_cor + 1e-12, max(g_no_cor * 50.0, 100.0), rtol=1e-12))

        # Full 3D ODE bisection
        def tips_3d(g: float, eps=eps) -> bool:
            def rhs(tau_v, s):
                Vv, xv, yv = s
                dV = gis_rhs(Vv, T_F + r * tau_v)
                Q = cessi_Q(xv, yv)
                dx = (-ALPHA_C * (xv - 1.0) - xv * Q) / eps
                dy = (F0_C - g * eps * dV - yv * Q) / eps
                return [dV, dx, dy]
            ev = lambda tau_v, s: 1.0 - s[2]
            ev.terminal = True
            ev.direction = -1
            sol = solve_ivp(rhs, (tau_win[0], tau_win[-1]), [float(Vw[0]), cf["x0"], cf["y0"]],
                            method="Radau", rtol=1e-10, atol=1e-12, events=ev)
            return len(sol.t_events[0]) > 0 or sol.y[2, -1] > 1.0

        lo_b = max(0.5 * g_no, 0.5 * g_thm1)
        hi_b = max(1.8 * g_thm1, 2.0 * g_no)
        while tips_3d(lo_b):
            lo_b *= 0.7
        while not tips_3d(hi_b):
            hi_b *= 1.5
        while (hi_b - lo_b) / (0.5 * (hi_b + lo_b)) > 1e-5:
            mid = 0.5 * (lo_b + hi_b)
            if tips_3d(mid):
                hi_b = mid
            else:
                lo_b = mid
        g_3d = float(0.5 * (lo_b + hi_b))

        b_3d = analytic_bounds(t_fast, g_3d * p_unit, delta, sigma0)
        dur_yr = tip_dur_ref_yr * EPS_REF / eps
        rows.append({
            "eps": float(eps),
            "gis_tip_dur_yr": float(dur_yr),
            "gamma_3d": g_3d,
            "gamma_thm1": g_thm1,
            "gamma_res31": g_res31,
            "gamma_cor31": g_cor31,
            "gamma_no_overshoot": g_no,
            "rel_err_thm1": float((g_thm1 - g_3d) / g_3d),
            "rel_err_res31": float((g_res31 - g_3d) / g_3d),
            "rel_err_cor31": float((g_cor31 - g_3d) / g_3d),
            "volume_over_impulsive": float(g_3d * eps * trapezoid(np.maximum(flux_w, 0.0), t_fast) / I_imp),
            "bounds_at_g3d": b_3d,
        })
        print(f"  {eps:5.2f}  {dur_yr:6.0f}  {g_3d:7.4f}  {g_thm1:7.4f}  {g_res31:7.4f}  {g_cor31:7.4f}  "
              f"{(g_thm1-g_3d)/g_3d:+8.2%}  {(g_res31-g_3d)/g_3d:+9.2%}  {rows[-1]['volume_over_impulsive']:.3f}")

    # Exact safe-overshoot GIS tipping-duration window at gamma = GAMMA_REF = 3.8
    eps_no_ref = float(delta / (GAMMA_REF * flux_max))
    def tips_3d_eps(eps_try: float) -> bool:
        def rhs(tau_v, s):
            Vv, xv, yv = s
            dV = gis_rhs(Vv, T_F + r * tau_v)
            Q = cessi_Q(xv, yv)
            return [dV, (-ALPHA_C * (xv - 1.0) - xv * Q) / eps_try,
                    (F0_C - GAMMA_REF * eps_try * dV - yv * Q) / eps_try]
        ev = lambda tau_v, s: 1.0 - s[2]
        ev.terminal = True
        ev.direction = -1
        sol = solve_ivp(rhs, (tau_win[0], tau_win[-1]), [float(Vw[0]), cf["x0"], cf["y0"]],
                        method="Radau", rtol=1e-10, atol=1e-12, events=ev)
        return len(sol.t_events[0]) > 0 or sol.y[2, -1] > 1.0
    lo_e, hi_e = eps_no_ref, 3.0
    while (hi_e - lo_e) / (0.5 * (hi_e + lo_e)) > 1e-5:
        mid = 0.5 * (lo_e + hi_e)
        if tips_3d_eps(mid):
            hi_e = mid
        else:
            lo_e = mid
    eps_safe_3d = float(0.5 * (lo_e + hi_e))
    # Also Theorem 1 prediction for eps_safe at GAMMA_REF
    def thm1_eps_eq(eps_try: float) -> float:
        t_fast = (tau_win - tau_max) / eps_try
        return schrodinger_ground_shift(t_fast, GAMMA_REF * eps_try * np.maximum(flux_w, 0.0), delta, sigma0, order=4)
    eps_safe_thm1 = float(brentq(thm1_eps_eq, eps_no_ref, 3.0, rtol=1e-9))

    dur_no = tip_dur_ref_yr * EPS_REF / eps_no_ref
    dur_safe_3d = tip_dur_ref_yr * EPS_REF / eps_safe_3d
    dur_safe_thm1 = tip_dur_ref_yr * EPS_REF / eps_safe_thm1
    print(f"\n  At gamma=3.8: eps_no={eps_no_ref:.4f} ({dur_no:.0f} yr), "
          f"eps_safe_3D={eps_safe_3d:.4f} ({dur_safe_3d:.0f} yr), window={dur_no-dur_safe_3d:.0f} yr; "
          f"Thm1 eps_safe={eps_safe_thm1:.4f} ({dur_safe_thm1:.0f} yr, window={dur_no-dur_safe_thm1:.0f} yr)")

    return {
        "r": r,
        "tip_dur_ref_yr": tip_dur_ref_yr,
        "dV_total": dV_total,
        "flux_max": flux_max,
        "S_val": S_val,
        "impulsive_volume_I": float(I_imp),
        "gamma_sobolev_all_speeds": gamma_sobolev,
        "ref_gamma_window": {
            "gamma": GAMMA_REF,
            "eps_no": eps_no_ref,
            "eps_safe_3d": eps_safe_3d,
            "eps_safe_thm1": eps_safe_thm1,
            "dur_no_yr": float(dur_no),
            "dur_safe_3d_yr": float(dur_safe_3d),
            "dur_safe_thm1_yr": float(dur_safe_thm1),
            "window_3d_yr": float(dur_no - dur_safe_3d),
            "window_thm1_yr": float(dur_no - dur_safe_thm1),
        },
        "sweep": rows,
        "_conv_ctx": {"tau_max": tau_max, "w_L": w_L, "w_R": w_R, "V0": V0},
    }


# === Part 3B: Exact 5-box Cimatoribus (2014) AMOC model (ESD 15:859-873 Appendix A) ===
SEC_PER_YR = 365.25 * 86400.0
CIM = {
    "V0": 3.0e17,
    "Vn": 3.0e15,
    "Vs": 9.0e15,
    "A": 1.0e14,
    "LxA": 1.0e7,
    "Ly": 1.0e6,
    "LxS": 3.0e7,
    "tau": 0.1,
    "AGM": 1700.0,
    "fS": -1.0e-4,
    "rho0": 1027.5,
    "kappa": 1.0e-5,
    "S0": 35.0,
    "T0": 5.0,
    "Tn": 5.0,
    "Tts": 10.0,
    "eta": 3.0e4,
    "alpha": 2.0e-4,
    "beta": 8.0e-4,
    "rs": 1.0e7,
    "rn": 5.0e6,
    "Es": 0.17e6,
    "Ea": 0.31e6,
    "VN": 2.99e15,  # GIS volume [m^3]
    "VS": 3.39e15,  # WAIS volume [m^3]
}
CIM["qEk"] = CIM["tau"] * CIM["LxS"] / (CIM["rho0"] * abs(CIM["fS"]))
CIM["A_pyc"] = CIM["A"] + 0.5 * CIM["LxA"] * CIM["Ly"]  # Eq. (A5) & Cimatoribus (2014)


def cim_transports(Sn, Sts, D):
    rho_n = CIM["rho0"] * (1.0 - CIM["alpha"] * (CIM["Tn"] - CIM["T0"]) + CIM["beta"] * (Sn - CIM["S0"]))
    rho_ts = CIM["rho0"] * (1.0 - CIM["alpha"] * (CIM["Tts"] - CIM["T0"]) + CIM["beta"] * (Sts - CIM["S0"]))
    qe = CIM["AGM"] * (CIM["LxA"] / CIM["Ly"]) * D
    qs = CIM["qEk"] - qe
    qu = CIM["kappa"] * CIM["A"] / D
    qn = CIM["eta"] * ((rho_n - rho_ts) / CIM["rho0"]) * D * D
    return qu, qe, qs, qn


def cim_rhs_yr(t_yr: float, state: np.ndarray, FN_Sv: float, FS_Sv: float) -> np.ndarray:
    """State = [St, Sts, Sn, Ss, D] with D in m, S in psu, time in years."""
    St, Sts, Sn, Ss, D = state
    FN = FN_Sv * 1e6
    FS = FS_Sv * 1e6
    Vt = CIM["A"] * D
    Vts = 0.5 * CIM["LxA"] * CIM["Ly"] * D
    Vn = CIM["Vn"]
    Vs = CIM["Vs"]
    Vd = CIM["V0"] - Vt - Vts - Vn - Vs
    Sd = (CIM["S0"] * CIM["V0"] - Vn * Sn - Vt * St - Vts * Sts - Vs * Ss) / Vd
    qu, qe, qs, qn = cim_transports(Sn, Sts, D)
    qp = max(qn, 0.0)
    qsp = max(qs, 0.0)
    qsm = max(-qs, 0.0)
    dD = (qu + CIM["qEk"] - qe - qp) / CIM["A_pyc"]
    dVtSt = qsp * Sts - qsm * St + qu * Sd - qp * St + CIM["rs"] * (Sts - St) + CIM["rn"] * (Sn - St) + (2.0 * CIM["Es"] + FN + FS) * CIM["S0"]
    dVtsSts = CIM["qEk"] * Ss - qe * Sts - qsp * Sts + qsm * St + CIM["rs"] * (St - Sts)
    dVnSn = qp * (St - Sn) + CIM["rn"] * (St - Sn) - (CIM["Es"] + CIM["Ea"] + FN) * CIM["S0"]
    dVsSs = qsp * Sd - qsm * Ss + qe * Sts - CIM["qEk"] * Ss - (CIM["Es"] - CIM["Ea"] + FS) * CIM["S0"]
    dSt = (dVtSt - CIM["A"] * dD * St) / Vt
    dSts = (dVtsSts - 0.5 * CIM["LxA"] * CIM["Ly"] * dD * Sts) / Vts
    dSn = dVnSn / Vn
    dSs = dVsSs / Vs
    return np.array([dSt, dSts, dSn, dSs, dD]) * SEC_PER_YR


def cim_eq(FN_Sv: float, FS_Sv: float, guess=None) -> np.ndarray:
    if guess is None:
        guess = np.array([35.3, 34.8, 35.0, 34.5, 650.0])
    sol = root(lambda s: cim_rhs_yr(0.0, s, FN_Sv, FS_Sv), guess, tol=1e-12)
    if not sol.success:
        raise RuntimeError(f"Cimatoribus root failed at FN={FN_Sv}, FS={FS_Sv}: {sol.message}")
    return sol.x


def cim_jac(state: np.ndarray, FN_Sv: float, FS_Sv: float) -> np.ndarray:
    J = np.zeros((5, 5))
    eps = np.array([1e-6, 1e-6, 1e-6, 1e-6, 1e-3])
    for j in range(5):
        dp = np.zeros(5)
        dp[j] = eps[j]
        J[:, j] = (cim_rhs_yr(0.0, state + dp, FN_Sv, FS_Sv) - cim_rhs_yr(0.0, state - dp, FN_Sv, FS_Sv)) / (2.0 * eps[j])
    return J


def cim_fold_at_FS(FS_Sv: float, s0: np.ndarray) -> tuple[float, np.ndarray]:
    """Find fold F_N,c(F_S) on ON branch by stepping FN upward with continuation."""
    s = s0.copy()
    fn = 0.0
    step = 0.01
    while step > 1e-7:
        try:
            sol = root(lambda u: cim_rhs_yr(0.0, u, fn + step, FS_Sv), s, tol=1e-11)
            _, _, _, qn = cim_transports(sol.x[2], sol.x[1], sol.x[4])
            ev = np.max(np.real(np.linalg.eigvals(cim_jac(sol.x, fn + step, FS_Sv))))
            if sol.success and qn > 1e6 and ev < -1e-9:
                s = sol.x
                fn += step
            else:
                step *= 0.5
        except Exception:
            step *= 0.5
    return float(fn), s


def FN_parab_Sv(t_yr: float | np.ndarray, PN: float) -> float | np.ndarray:
    t = np.asarray(t_yr, dtype=float)
    val = np.where((t > 0.0) & (t < PN), -6.0 * CIM["VN"] / (PN**3) * t * (t - PN) / (SEC_PER_YR * 1e6), 0.0)
    return float(val) if np.ndim(t_yr) == 0 else val


def FS_parab_Sv(t_yr: float | np.ndarray, PS: float, Dt_max: float, PN: float = 1000.0) -> float | np.ndarray:
    t = np.asarray(t_yr, dtype=float)
    # Centered at t_peak_S = PN/2 + Dt_max
    u = t - (0.5 * PN + Dt_max) + 0.5 * PS
    val = np.where((u > 0.0) & (u < PS), -0.25 * 6.0 * CIM["VS"] / (PS**3) * u * (u - PS) / (SEC_PER_YR * 1e6), 0.0)
    return float(val) if np.ndim(t_yr) == 0 else val


def cim_impulse_lag(s0: np.ndarray) -> dict:
    """Measure effective transit lag of FS relative to FN on overturning qn(t)
    from the exact linearized 5-box Cimatoribus system at the ON reference state."""
    J = cim_jac(s0, 0.0, 0.0)
    # dq/dstate
    def qn_of(s):
        return cim_transports(s[2], s[1], s[4])[3] / 1e6
    c_q = np.zeros(5)
    eps = np.array([1e-6, 1e-6, 1e-6, 1e-6, 1e-3])
    for j in range(5):
        dp = np.zeros(5); dp[j] = eps[j]
        c_q[j] = (qn_of(s0 + dp) - qn_of(s0 - dp)) / (2.0 * eps[j])
    # Input vectors for unit +1 Sv FN and unit +1 Sv FS
    b_N = (cim_rhs_yr(0.0, s0, 1.0, 0.0) - cim_rhs_yr(0.0, s0, -1.0, 0.0)) / 2.0
    b_S = (cim_rhs_yr(0.0, s0, 0.0, 1.0) - cim_rhs_yr(0.0, s0, 0.0, -1.0)) / 2.0
    # Integrate impulse response h_N(t) = c_q^T exp(Jt) b_N, h_S(t) = c_q^T exp(Jt) b_S
    from scipy.linalg import expm
    ts = np.linspace(0.0, 800.0, 801)
    hN = np.array([float(c_q @ expm(J * ti) @ b_N) for ti in ts])  # negative (weakens qn)
    hS = np.array([float(c_q @ expm(J * ti) @ b_S) for ti in ts])  # positive (strengthens qn)
    # Zero-frequency static gains int h dt = -c_q^T J^{-1} b
    gN = float(-(c_q @ np.linalg.solve(J, b_N)))
    gS = float(-(c_q @ np.linalg.solve(J, b_S)))
    # First moments (mean response time): int t h(t) dt / int h(t) dt = c_q^T J^{-2} b / (-c_q^T J^{-1} b)
    tau_N_mean = float((c_q @ np.linalg.solve(J, np.linalg.solve(J, b_N))) / gN)
    tau_S_mean = float((c_q @ np.linalg.solve(J, np.linalg.solve(J, b_S))) / gS)
    # Also peak response time of -hN and +hS
    t_peak_N = float(ts[np.argmin(hN)])
    t_peak_S = float(ts[np.argmax(hS)])
    # Step-response quantiles and 5-box eigenvalue spectrum at FN=0 and FN=0.11
    sN = np.array([float(c_q @ np.linalg.solve(J, (expm(J * ti) - np.eye(5)) @ b_N)) / gN for ti in ts])
    sS = np.array([float(c_q @ np.linalg.solve(J, (expm(J * ti) - np.eye(5)) @ b_S)) / gS for ti in ts])
    ev0 = np.sort_complex(np.linalg.eigvals(J))
    s11 = cim_eq(0.11, 0.0, s0)
    ev11 = np.sort_complex(np.linalg.eigvals(cim_jac(s11, 0.11, 0.0)))
    return {
        "static_gain_N_Sv_per_Sv": gN,
        "static_gain_S_Sv_per_Sv": gS,
        "static_ratio_delta_S": float(-gS / gN),
        "hN_t0": float(hN[0]),
        "hN_t20": float(hN[20]),
        "hN_t150": float(hN[150]),
        "hS_t0": float(hS[0]),
        "hS_t5": float(hS[5]),
        "hS_t20": float(hS[20]),
        "hS_t300": float(hS[300]),
        "step_50pct_N_yr": float(ts[np.argmax(sN >= 0.5)]),
        "step_50pct_S_yr": float(ts[np.argmax(sS >= 0.5)]),
        "step_90pct_N_yr": float(ts[np.argmax(sN >= 0.9)]),
        "step_90pct_S_yr": float(ts[np.argmax(sS >= 0.9)]),
        "mean_lag_N_yr": tau_N_mean,
        "mean_lag_S_yr": tau_S_mean,
        "excess_lag_S_minus_N_yr": float(tau_S_mean - tau_N_mean),
        "peak_lag_N_yr": t_peak_N,
        "peak_lag_S_yr": t_peak_S,
        "excess_peak_lag_yr": float(t_peak_S - t_peak_N),
        "leading_eig_per_yr": float(np.max(np.real(ev0))),
        "eig_slow_FN0_re_im": [float(np.real(ev0[-1])), float(abs(np.imag(ev0[-1])))],
        "eig_slow_FN011_re_im": [float(np.real(ev11[-1])), float(abs(np.imag(ev11[-1])))],
    }


def run_part_3b(cf: dict) -> dict:
    print("\n=== PART 3B: COMPETING GIS + WAIS -> AMOC (5-box Cimatoribus, Sinet et al. 2024 reproduction + lag analysis) ===")
    s0 = cim_eq(0.0, 0.0)
    _, _, _, qn0 = cim_transports(s0[2], s0[1], s0[4])
    FN_c0, s_c0 = cim_fold_at_FS(0.0, s0)
    FN_c04, _ = cim_fold_at_FS(0.04, cim_eq(0.0, 0.04, s0))
    FN_c08, _ = cim_fold_at_FS(0.08, cim_eq(0.0, 0.08, s0))
    delta_S_fold = float((FN_c08 - FN_c0) / 0.08)
    lag = cim_impulse_lag(s0)
    # Extract 5-box fold normal form sigma0 (units: Sv^-1 yr^-2)
    dnu_arr = np.logspace(-5, -2.5, 10)
    lam_arr = np.empty_like(dnu_arr)
    s_cur = s0.copy()
    for i, dnu in enumerate(dnu_arr[::-1]):
        sol = root(lambda u: cim_rhs_yr(0.0, u, FN_c0 - dnu, 0.0), s_cur, tol=1e-12)
        s_cur = sol.x
        lam_arr[len(dnu_arr) - 1 - i] = float(np.max(np.real(np.linalg.eigvals(cim_jac(s_cur, FN_c0 - dnu, 0.0)))))
    sigma0_cim = fold_normal_form_from_curve(FN_c0 - dnu_arr, lam_arr, FN_c0)
    k_cim = float(np.sqrt(sigma0_cim * FN_c0))

    print(f"  5-box ref: D={s0[4]:.1f} m, qn={qn0/1e6:.2f} Sv, FN_c(0)={FN_c0:.4f} Sv, "
          f"FN_c(0.04)={FN_c04:.4f}, FN_c(0.08)={FN_c08:.4f}, delta_S={delta_S_fold:.3f}")
    print(f"  5-box normal form: sigma0={sigma0_cim:.5e} Sv^-1 yr^-2, k={k_cim:.5f} yr^-1 (1/(2k)={0.5/k_cim:.1f} yr)")
    print(f"  5-box impulse lags: tau_N={lag['mean_lag_N_yr']:.1f} yr, tau_S={lag['mean_lag_S_yr']:.1f} yr, "
          f"S-N={lag['excess_lag_S_minus_N_yr']:.1f} yr; peak N={lag['peak_lag_N_yr']:.0f}, S={lag['peak_lag_S_yr']:.0f} yr; "
          f"static ratio -gS/gN={lag['static_ratio_delta_S']:.3f}")

    # Test GIS-only critical PN in 5-box (ESD 15:859-873 reports 1284 yr!)
    def cim_tips(
        PN: float,
        PS: float,
        Dt_max: float,
        r_scale: float = 1.0,
        same_box: bool = False,
        rtol: float = 1e-8,
        max_step: float = 25.0,
    ) -> bool:
        t_start = min(0.0, 0.5 * PN + Dt_max - 0.5 * PS) / r_scale
        t_end = max(PN, 0.5 * PN + Dt_max + 0.5 * PS) / r_scale + 1500.0
        def rhs(t, s):
            fn = float(FN_parab_Sv(r_scale * t, PN))
            fs = float(FS_parab_Sv(r_scale * t, PS, Dt_max, PN)) if PS > 0 else 0.0
            if same_box:
                return cim_rhs_yr(t, s, fn - delta_S_fold * fs, 0.0)
            return cim_rhs_yr(t, s, fn, fs)
        sol = solve_ivp(
            rhs, (t_start, t_end), s0, method="Radau", rtol=rtol, atol=rtol * 1e-2, max_step=max_step,
        )
        _, _, _, qn_f = cim_transports(sol.y[2, -1], sol.y[1, -1], sol.y[4, -1])
        return qn_f <= 1e5

    def find_safe_window(
        PN: float,
        PS: float,
        dts: np.ndarray,
        r_scale: float = 1.0,
        same_box: bool = False,
        tol: float = 0.5,
    ) -> tuple[float, float, float]:
        safe = [not cim_tips(PN, PS, float(dt), r_scale=r_scale, same_box=same_box) for dt in dts]
        if not any(safe):
            return float("nan"), float("nan"), float("nan")
        idx = np.where(safe)[0]
        a_l, b_l = float(dts[max(idx[0] - 1, 0)]), float(dts[idx[0]])
        if idx[0] > 0:
            while b_l - a_l > tol:
                m = 0.5 * (a_l + b_l)
                if not cim_tips(PN, PS, m, r_scale=r_scale, same_box=same_box):
                    b_l = m
                else:
                    a_l = m
        a_r, b_r = float(dts[idx[-1]]), float(dts[min(idx[-1] + 1, len(dts) - 1)])
        if idx[-1] < len(dts) - 1:
            while b_r - a_r > tol:
                m = 0.5 * (a_r + b_r)
                if not cim_tips(PN, PS, m, r_scale=r_scale, same_box=same_box):
                    a_r = m
                else:
                    b_r = m
        dt_lo = 0.5 * (a_l + b_l)
        dt_hi = 0.5 * (a_r + b_r)
        return float(dt_lo), float(dt_hi), float(0.5 * (dt_lo + dt_hi))

    lo, hi = 900.0, 1700.0
    while hi - lo > 0.5:
        mid = 0.5 * (lo + hi)
        if cim_tips(mid, 0.0, 0.0):
            lo = mid
        else:
            hi = mid
    PN_crit_cim = float(0.5 * (lo + hi))
    print(f"  5-box GIS-only PN_crit = {PN_crit_cim:.1f} yr (ESD 15:859-873 published: 1284 yr)")

    # Theorem 1 GIS-only PN_crit in 5-box
    def thm1_cim_PN_shift(PN: float) -> float:
        t = np.linspace(-600.0, PN + 600.0, 2001)
        p = FN_parab_Sv(t, PN)
        return schrodinger_ground_shift(t, p, FN_c0, sigma0_cim, order=4)
    PN_crit_thm1 = float(brentq(thm1_cim_PN_shift, 800.0, 2000.0, rtol=1e-5))
    print(f"  5-box Theorem 1 GIS-only PN_crit = {PN_crit_thm1:.1f} yr")

    # Reproduction of Sinet et al. (2024) Fig. 2d stabilization region at PN = 1000 yr
    # spanning small PS (lower tip ~ -147 yr, matching quoted ~ -150 yr optimum) to upper cutoff (~1613 yr).
    PN_fix = 1000.0
    PS_list = [90.0, 100.0, 150.0, 200.0, 300.0, 400.0, 500.0, 600.0, 800.0, 1000.0, 1200.0, 1400.0, 1550.0, 1600.0, 1612.0]
    cim_dt_rows = []
    tau_diff = lag["excess_lag_S_minus_N_yr"]
    print("\n  5-box stabilization window [Dt_min, Dt_max] (yr) at PN=1000 yr (reproducing ESD 15:859 Fig. 2d):")
    print("    PS    5box_min  5box_max  5box_mid   5box_hw  Thm1_hw  NoOv_hw")
    for PS in PS_list:
        if PS <= 200.0:
            dts = np.linspace(-220.0, -60.0, 33)
        elif PS >= 1600.0:
            dts = np.linspace(-180.0, 0.0, 37)
        else:
            dts = np.linspace(-450.0, 250.0, 29)
        dt_lo, dt_hi, dt_mid = find_safe_window(PN_fix, PS, dts, tol=0.5)

        # Theorem 1 symmetric half-width (exact parity invariance => midpoint = 0!)
        t_g = np.linspace(-1500.0, 2500.0, 2501)
        fN_g = FN_parab_Sv(t_g, PN_fix)
        def e_thm1(dt):
            return schrodinger_ground_shift(t_g, fN_g - delta_S_fold * FS_parab_Sv(t_g, PS, dt, PN_fix), FN_c0, sigma0_cim, order=4)
        e0 = e_thm1(0.0)
        hw_thm1 = float(brentq(e_thm1, 0.0, 1200.0, rtol=1e-4)) if e0 > 0 else 0.0
        # Static no-overshoot half-width (symmetric around 0!)
        def no_ov_margin(dt):
            return float(FN_c0 - np.max(fN_g - delta_S_fold * FS_parab_Sv(t_g, PS, dt, PN_fix)))
        hw_noov = float(brentq(no_ov_margin, 0.0, 1200.0, rtol=1e-4)) if no_ov_margin(0.0) > 0 else 0.0

        hw_cim = float(0.5 * (dt_hi - dt_lo)) if not np.isnan(dt_lo) else 0.0
        cim_dt_rows.append({
            "PS": float(PS),
            "cim_dt_min": dt_lo,
            "cim_dt_max": dt_hi,
            "cim_dt_mid": dt_mid,
            "cim_half_width": hw_cim,
            "thm1_half_width": hw_thm1,
            "thm1_lag_mid_pred": float(-tau_diff),
            "no_ov_half_width": hw_noov,
        })
        print(f"  {PS:5.0f}  {dt_lo:8.1f}  {dt_hi:8.1f}  {dt_mid:8.1f}  {hw_cim:8.1f}  {hw_thm1:7.1f}  {hw_noov:7.1f}")

    # Locate exact lower and upper tips PS_min and PS_max of the stabilization region at PN = 1000 yr
    def has_safe_near(PS_val: float, dt_center: float, span: float = 20.0) -> tuple[bool, float]:
        dts_loc = np.linspace(dt_center - span, dt_center + span, 21)
        safe_loc = [not cim_tips(PN_fix, PS_val, float(dt)) for dt in dts_loc]
        if any(safe_loc):
            idx = np.where(safe_loc)[0]
            return True, float(0.5 * (dts_loc[idx[0]] + dts_loc[idx[-1]]))
        return False, float("nan")

    lo_p, hi_p = 80.0, 90.0
    dt_low_tip = -146.0
    while hi_p - lo_p > 0.25:
        m = 0.5 * (lo_p + hi_p)
        ok, dtm = has_safe_near(m, dt_low_tip, span=15.0)
        if ok:
            hi_p = m
            dt_low_tip = dtm
        else:
            lo_p = m
    PS_min_tip = float(0.5 * (lo_p + hi_p))

    lo_p, hi_p = 1612.0, 1616.0
    dt_hi_tip = -91.0
    while hi_p - lo_p > 0.25:
        m = 0.5 * (lo_p + hi_p)
        ok, dtm = has_safe_near(m, dt_hi_tip, span=20.0)
        if ok:
            lo_p = m
            dt_hi_tip = dtm
        else:
            hi_p = m
    PS_max_tip = float(0.5 * (lo_p + hi_p))
    print(f"  5-box stabilization region tips at PN=1000 yr: "
          f"lower tip PS_min={PS_min_tip:.1f} yr (Dt_max={dt_low_tip:.1f} yr), "
          f"upper tip PS_max={PS_max_tip:.1f} yr (Dt_max={dt_hi_tip:.1f} yr)")

    # Internal 5-box same-box routing ablation at the SAME PN = 1000 yr:
    # inject -delta_S * FS directly into the northern box (FS = 0, so differential inter-box lag = 0)
    # to isolate the contribution of Southern-to-Northern box routing inside the 5-box model.
    same_box_rows = []
    print("\n  Internal 5-box same-box routing ablation (FN_eff = FN - delta_S*FS, FS = 0, PN = 1000 yr):")
    for PS in [400.0, 600.0, 1000.0, 1200.0]:
        dts = np.linspace(-450.0, 450.0, 37)
        dt_lo, dt_hi, dt_mid = find_safe_window(PN_fix, PS, dts, same_box=True, tol=0.5)
        hw = float(0.5 * (dt_hi - dt_lo)) if not np.isnan(dt_lo) else 0.0
        same_box_rows.append({
            "PN": PN_fix,
            "PS": float(PS),
            "same_box_dt_min": dt_lo,
            "same_box_dt_max": dt_hi,
            "same_box_dt_mid": dt_mid,
            "same_box_half_width": hw,
        })
        print(f"    PS={PS:5.0f}: same-box [{dt_lo:+7.1f}, {dt_hi:+7.1f}] mid={dt_mid:+6.1f} yr  hw={hw:5.1f} yr")

    # Rate-scaling test r in {1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125} at PN = PS = 1000 yr
    # Verifies linear scaling Delta_t_max^mid(r) ~ O(r) and half-width convergence to static 278.1 yr as r -> 0.
    r_mid_rows = []
    for rs in [1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125]:
        PS = 1000.0
        dts = np.linspace(-450.0, 400.0, 35)
        dt_lo, dt_hi, mid_val = find_safe_window(1000.0, PS, dts, r_scale=rs, tol=0.25)
        r_mid_rows.append({
            "r_scale": rs,
            "dt_mid_norm": mid_val,
            "dt_mid_phys_yr": float(mid_val / rs),
            "half_width_norm": float(0.5 * (dt_hi - dt_lo)),
            "linear_pred_norm": float(-rs * tau_diff),
            "dt_min_norm": dt_lo,
            "dt_max_norm": dt_hi,
        })
    print("\n  5-box lag-shift scaling with forcing rate r (normalized to PN=PS=1000 yr):")
    for rr in r_mid_rows:
        print(f"    r={rr['r_scale']:.5f}: mid_norm={rr['dt_mid_norm']:+7.2f}  "
              f"(pred -r*(tau_S-tau_N)={rr['linear_pred_norm']:+7.2f}, phys={rr['dt_mid_phys_yr']:+7.1f} yr, hw={rr['half_width_norm']:5.1f})  "
              f"window=[{rr['dt_min_norm']:+7.2f}, {rr['dt_max_norm']:+7.2f}]")

    # Near-fold linearized differential first-moment lag (evaluated at FN = FN_c0 - 1e-4, FS = 0)
    s_nf = s0.copy()
    for frac in np.linspace(0.1, 1.0, 20):
        s_nf = root(lambda u: cim_rhs_yr(0.0, u, frac * (FN_c0 - 1e-4), 0.0), s_nf, tol=1e-13).x
    J_nf = cim_jac(s_nf, FN_c0 - 1e-4, 0.0)
    def qn_of_s(u): return cim_transports(u[2], u[1], u[4])[3] / 1e6
    c_q_nf = np.zeros(5)
    eps_fd = np.array([1e-6, 1e-6, 1e-6, 1e-6, 1e-3])
    for j in range(5):
        dp = np.zeros(5); dp[j] = eps_fd[j]
        c_q_nf[j] = (qn_of_s(s_nf + dp) - qn_of_s(s_nf - dp)) / (2.0 * eps_fd[j])
    bN_nf = (cim_rhs_yr(0.0, s_nf, FN_c0 - 1e-4 + 1.0, 0.0) - cim_rhs_yr(0.0, s_nf, FN_c0 - 1e-4 - 1.0, 0.0)) / 2.0
    bS_nf = (cim_rhs_yr(0.0, s_nf, FN_c0 - 1e-4, 1.0) - cim_rhs_yr(0.0, s_nf, FN_c0 - 1e-4, -1.0)) / 2.0
    gN_nf = float(-(c_q_nf @ np.linalg.solve(J_nf, bN_nf)))
    gS_nf = float(-(c_q_nf @ np.linalg.solve(J_nf, bS_nf)))
    tauN_nf = float((c_q_nf @ np.linalg.solve(J_nf, np.linalg.solve(J_nf, bN_nf))) / gN_nf)
    tauS_nf = float((c_q_nf @ np.linalg.solve(J_nf, np.linalg.solve(J_nf, bS_nf))) / gS_nf)
    lag["excess_lag_S_minus_N_near_fold_yr"] = float(tauS_nf - tauN_nf)
    lag["static_ratio_near_fold"] = float(-gS_nf / gN_nf)

    # Convergence checks of 5-box PN_crit and stabilization window across (max_step, rtol)
    conv_3b = []
    for max_step_yr, rtol_v in [(100.0, 1e-6), (50.0, 1e-7), (25.0, 1e-8), (12.5, 1e-10)]:
        lo_c, hi_c = 1260.0, 1310.0
        while hi_c - lo_c > 0.05:
            m = 0.5 * (lo_c + hi_c)
            if cim_tips(m, 0.0, 0.0, rtol=rtol_v, max_step=max_step_yr):
                lo_c = m
            else:
                hi_c = m
        conv_3b.append({"max_step_yr": max_step_yr, "rtol": rtol_v, "PN_crit_yr": float(0.5 * (lo_c + hi_c))})

    conv_3b_win = []
    for PS_c, br_l, br_r in [(100.0, (-165.0, -155.0), (-140.0, -130.0)),
                             (1000.0, (-350.0, -335.0), (150.0, 165.0)),
                             (1600.0, (-165.0, -150.0), (-30.0, -20.0))]:
        for ms, rt in [(50.0, 1e-7), (25.0, 1e-8), (10.0, 1e-10)]:
            al, bl = br_l
            while bl - al > 0.1:
                m = 0.5 * (al + bl)
                if not cim_tips(1000.0, PS_c, m, rtol=rt, max_step=ms):
                    bl = m
                else:
                    al = m
            ar, br = br_r
            while br - ar > 0.1:
                m = 0.5 * (ar + br)
                if not cim_tips(1000.0, PS_c, m, rtol=rt, max_step=ms):
                    ar = m
                else:
                    br = m
            lo_w, hi_w = 0.5 * (al + bl), 0.5 * (ar + br)
            conv_3b_win.append({
                "PS_yr": PS_c, "max_step_yr": ms, "rtol": rt,
                "dt_min_yr": float(lo_w), "dt_max_yr": float(hi_w), "dt_mid_yr": float(0.5 * (lo_w + hi_w)),
            })

    # Independent cross-solver check (Radau vs BDF vs DOP853) at PS = 100, 1000 yr
    conv_3b_xsolver = []
    for method in ["Radau", "BDF", "DOP853"]:
        for PS_c, br_l, br_r in [(100.0, (-165.0, -155.0), (-140.0, -130.0)),
                                 (1000.0, (-350.0, -335.0), (150.0, 165.0))]:
            def tips_m(dt_val, PS_c=PS_c, method=method):
                t0 = min(0.0, 500.0 + dt_val - 0.5 * PS_c)
                t1 = max(1000.0, 500.0 + dt_val + 0.5 * PS_c) + 1500.0
                sol = solve_ivp(
                    lambda t, s: cim_rhs_yr(t, s, float(FN_parab_Sv(t, 1000.0)), float(FS_parab_Sv(t, PS_c, dt_val, 1000.0))),
                    (t0, t1), s0, method=method, rtol=1e-9, atol=1e-11, max_step=20.0,
                )
                return cim_transports(sol.y[2, -1], sol.y[1, -1], sol.y[4, -1])[3] <= 1e5
            al, bl = br_l
            while bl - al > 0.1:
                m = 0.5 * (al + bl)
                if not tips_m(m): bl = m
                else: al = m
            ar, br = br_r
            while br - ar > 0.1:
                m = 0.5 * (ar + br)
                if not tips_m(m): ar = m
                else: br = m
            lo_w, hi_w = 0.5 * (al + bl), 0.5 * (ar + br)
            conv_3b_xsolver.append({
                "method": method, "PS_yr": PS_c,
                "dt_min_yr": float(lo_w), "dt_max_yr": float(hi_w), "dt_mid_yr": float(0.5 * (lo_w + hi_w)),
            })

    return {
        "cim_ref_D_m": float(s0[4]),
        "cim_ref_qn_Sv": float(qn0 / 1e6),
        "cim_FN_c0_Sv": FN_c0,
        "cim_FN_c04_Sv": FN_c04,
        "cim_FN_c08_Sv": FN_c08,
        "cim_delta_S": delta_S_fold,
        "cim_sigma0": float(sigma0_cim),
        "cim_k_per_yr": k_cim,
        "cim_impulse_lag": lag,
        "cim_PN_crit_yr": PN_crit_cim,
        "cim_PN_crit_thm1_yr": PN_crit_thm1,
        "cim_stab_region_tips_PN1000": {
            "PS_min_yr": PS_min_tip,
            "dt_max_at_PS_min_yr": float(dt_low_tip),
            "PS_max_yr": PS_max_tip,
            "dt_max_at_PS_max_yr": float(dt_hi_tip),
        },
        "cim_stab_window_PN1000": cim_dt_rows,
        "cim_same_box_ablation_PN1000": same_box_rows,
        "cim_rate_scaling_lag_shift": r_mid_rows,
        "_conv_3b": conv_3b,
        "_conv_3b_win": conv_3b_win,
        "_conv_3b_xsolver": conv_3b_xsolver,
    }


def main() -> None:
    cf = cessi_fold_and_normal_form()
    p3a = run_part_3a(cf)
    conv_ctx = p3a.pop("_conv_ctx")

    # Convergence check for Part 3A Theorem 1 at eps = 3.3 across N = 501..8001
    r = p3a["r"]
    sol_f = solve_ivp(
        lambda tau, V: [gis_rhs(V[0], T_F + r * tau)],
        (0.0, conv_ctx["tau_max"] + conv_ctx["w_R"]),
        [conv_ctx["V0"]],
        method="Radau", rtol=1e-12, atol=1e-14, max_step=0.2, dense_output=True,
    )
    conv_3a = []
    for N_c, ord_c in [(501, 4), (1001, 4), (2001, 4), (4001, 4), (8001, 2)]:
        tw = np.linspace(conv_ctx["tau_max"] - conv_ctx["w_L"], conv_ctx["tau_max"] + conv_ctx["w_R"], N_c)
        Vw = sol_f.sol(tw)[0]
        fw = -gis_rhs(Vw, T_F + r * tw)
        eps_c = 3.3
        tf = (tw - conv_ctx["tau_max"]) / eps_c
        pu = eps_c * np.maximum(fw, 0.0)
        g_no_c = cf["delta"] / (eps_c * float(np.max(fw)))
        gc = schrodinger_critical_scale(tf, pu, cf["delta"], cf["sigma0_a1"], bracket=(0.5 * g_no_c, 20.0 * g_no_c), rtol=1e-10, order=ord_c)
        conv_3a.append({"N": N_c, "order": ord_c, "gamma_thm1_eps33": float(gc)})

    p3b = run_part_3b(cf)
    conv_3b = p3b.pop("_conv_3b")
    conv_3b_win = p3b.pop("_conv_3b_win")
    conv_3b_xsolver = p3b.pop("_conv_3b_xsolver")

    out = {"cessi_fold": cf, "part_3a_gis_amoc": p3a, "part_3b_gis_wais_amoc": p3b}
    path = os.path.join(OUT_DIR, "03_gis_wais_amoc.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {path}")

    conv_path = os.path.join(OUT_DIR, "03_convergence.json")
    with open(conv_path, "w") as f:
        json.dump({
            "conv_3b_PN_crit": conv_3b,
            "conv_3b_window": conv_3b_win,
            "conv_3b_cross_solver": conv_3b_xsolver,
            "conv_3a_thm1_eps33": conv_3a,
        }, f, indent=2)
    print(f"Saved {conv_path}")


if __name__ == "__main__":
    main()

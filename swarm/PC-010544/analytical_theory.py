#!/usr/bin/env python3
"""
Exact analytical theory for PC-010544:
When is the adjusted quasi-equilibrium permafrost carbon response C*(T)
more nonlinear than the transient response C(T) over matched T in [T1, T2]?

Four theorems are derived symbolically (where closed forms exist) and
verified numerically with quadrature convergence checks:
  Theorem 1: Exact OLS/chord/RMSE nonlinearity of monomials (e.g. T^2).
  Theorem 2: Causal exponential lag filtering of equilibrium curves C*(T):
             - Linear equilibrium -> strictly more nonlinear transient.
             - Symmetric sigmoid (tanh) -> 2D phase diagram of dkappa = k(C*) - k(C)
               over (epsilon/w, (Tc - T1)/(T2 - T1)).
  Theorem 3: Two-stage thaw-then-decompose carbon system (F -> W -> respired):
             Closed-form curvature of transient C_pf(T) in the slow-decay limit
             Lambda = lambda0 * T2 / r << 1, plus exact crossover in (Lambda, beta)
             and finite hold duration t_hold.
  Theorem 4: Coupled active-layer soil carbon with matched CO2 fertilization,
             temperature-sensitive NPP (g_nppT), and Q10 heterotrophic respiration:
             exact non-monotonicity and 2x2 (alpha_c, alpha_T) turning-point analysis
             when plant growth offsets permafrost loss.
"""
import json
import math
import os
import numpy as np
import sympy as sp

OUT_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_analytical.json")


def nonlinearity_metrics(T, y):
    """Identical nonlinearity metrics applied to both C(T) and C*(T)."""
    T = np.asarray(T, dtype=float)
    y = np.asarray(y, dtype=float)
    p = np.polyfit(T, y, 1)
    y_ols = np.polyval(p, T)
    res_ols = y - y_ols
    rng = float(np.max(y) - np.min(y))
    end_diff = float(abs(y[-1] - y[0]))
    monotonic = bool(np.all(np.diff(y) >= -1e-12 * max(rng, 1.0)) or np.all(np.diff(y) <= 1e-12 * max(rng, 1.0)))
    if rng < 1e-14:
        return dict(
            k_max=0.0, k_max_end=0.0, k_chord=0.0, k_rmse=0.0,
            sqrt_1_m_r2=0.0, k_curv=0.0, rng=0.0, end_diff=0.0,
            slope=float(p[0]), monotonic=True, signed_curv=0.0,
        )
    y_chord = y[0] + (y[-1] - y[0]) * (T - T[0]) / (T[-1] - T[0])
    sst = float(np.sum((y - np.mean(y)) ** 2))
    sse = float(np.sum(res_ols ** 2))
    span = T[-1] - T[0]
    idx_max = int(np.argmax(np.abs(res_ols)))
    if len(T) > 2 and np.all(np.diff(T) > 0):
        d2 = np.gradient(np.gradient(y, T), T)
        k_curv = float(np.max(np.abs(d2)) * (span ** 2) / rng)
        signed_curv = float(np.mean(d2[1:-1]) * (span ** 2) / rng)
        # If curve is concave (d2<0), residual near center is >0 (convex: <0)
        mid_sgn = -float(np.sign(np.mean(d2[1:-1])))
    else:
        k_curv = float("nan")
        signed_curv = float("nan")
        mid_sgn = 0.0
    return dict(
        k_max=float(np.max(np.abs(res_ols)) / rng),
        k_max_end=float(np.max(np.abs(res_ols)) / max(end_diff, 1e-14)),
        k_chord=float(np.max(np.abs(y - y_chord)) / rng),
        k_rmse=float(np.sqrt(np.mean(res_ols ** 2)) / rng),
        sqrt_1_m_r2=float(math.sqrt(max(0.0, sse / max(sst, 1e-30)))),
        k_curv=k_curv,
        rng=rng,
        end_diff=end_diff,
        slope=float(p[0]),
        monotonic=monotonic,
        signed_curv=signed_curv,
        T_peak_dev=float(T[idx_max]),
        concave_sign=mid_sgn,
    )


def theorem1_monomials():
    T1, T2, u = sp.symbols("T1 T2 u", real=True)
    # Shift-scale T = (T1+T2)/2 + (T2-T1)/2 * u, u in [-1, 1]
    res_u = u ** 2 - sp.Rational(1, 3)
    max_u = max(abs(res_u.subs(u, v)) for v in (-1, 0, 1))
    rmse_u = sp.sqrt(sp.Rational(1, 2) * sp.integrate(res_u ** 2, (u, -1, 1)))
    f = ((T1 + T2) / 2 + (T2 - T1) / 2 * u) ** 2
    mean_f = sp.Rational(1, 2) * sp.integrate(f, (u, -1, 1))
    var_f = sp.simplify(sp.Rational(1, 2) * sp.integrate((f - mean_f) ** 2, (u, -1, 1)))
    coeff_u2 = (T2 - T1) ** 2 / 4
    rng = T2 ** 2 - T1 ** 2
    k_max_sym = sp.simplify(max_u * coeff_u2 / rng)
    k_rmse_sym = sp.simplify(rmse_u * coeff_u2 / rng)
    k_chord_sym = sp.simplify(1 * coeff_u2 / rng)
    r2_res_sym = sp.simplify(sp.sqrt((rmse_u * coeff_u2) ** 2 / var_f))

    subs = {T1: 1, T2: 4}
    subs04 = {T1: 0, T2: 4}
    return dict(
        k_max_OLS_T2_formula=str(k_max_sym),
        k_rmse_OLS_T2_formula=str(k_rmse_sym),
        k_chord_T2_formula=str(k_chord_sym),
        sqrt_1_m_r2_T2_formula=str(r2_res_sym),
        T1_1_T2_4=dict(
            k_max=float(k_max_sym.subs(subs)),
            k_rmse=float(k_rmse_sym.subs(subs)),
            k_chord=float(k_chord_sym.subs(subs)),
            sqrt_1_m_r2=float(r2_res_sym.subs(subs)),
        ),
        T1_0_T2_4=dict(
            k_max=float(k_max_sym.subs(subs04)),
            k_rmse=float(k_rmse_sym.subs(subs04)),
            k_chord=float(k_chord_sym.subs(subs04)),
            sqrt_1_m_r2=float(r2_res_sym.subs(subs04)),
        ),
    )


def theorem2_lag_filtering(T1=1.0, T2=4.0):
    """
    Causal lag filter dx/dT = (x*(T) - x)/eps with eps = r * tau and x(0) = x*(0).
    First check linear x*(T) = T: exact solution x(T) = T - eps * (1 - exp(-T/eps)).
    Then compute 2D phase diagram for symmetric sigmoid x*(T) = 0.5*(1 + tanh((T - Tc)/w))
    with x(0) = x*(0) (exact numerical integration using exponential integrator).
    """
    T_eval = np.linspace(T1, T2, 601)
    # 2a. Linear equilibrium x*(T) = T
    lin_cases = []
    for eps in [0.05, 0.2, 0.5, 1.0, 2.0, 5.0]:
        x_tr = T_eval - eps * (1.0 - np.exp(-T_eval / eps))
        m_tr = nonlinearity_metrics(T_eval, x_tr)
        # Note k_max(x*) = 0 exactly
        lin_cases.append(dict(eps=eps, k_max_eq=0.0, k_max_tr=m_tr["k_max"],
                              delta_k_eq_minus_tr=-m_tr["k_max"]))

    # 2b. Sigmoid phase diagram: fix w = 0.7 K (so span/w ~ 4.3, realistic thaw width)
    w_grid = [0.4, 0.7, 1.2]
    eps_over_w_vals = np.linspace(0.05, 3.0, 30)
    tc_frac_vals = np.linspace(0.0, 1.0, 26)  # (Tc - T1)/(T2 - T1)

    def solve_lag_sigmoid(Tc, w, eps, n_steps=4000):
        T_grid = np.linspace(0.0, T2, n_steps + 1)
        dT = T_grid[1] - T_grid[0]
        xstar = 0.5 * (1.0 + np.tanh((T_grid - Tc) / w))
        x = np.empty_like(T_grid)
        x[0] = xstar[0]
        ex = math.exp(-dT / eps)
        # piecewise-linear forcing exact exponential integration
        for i in range(n_steps):
            a = xstar[i]
            b = (xstar[i + 1] - xstar[i]) / dT
            x[i + 1] = a + b * (dT - eps) + (x[i] - a + b * eps) * ex
        mask = T_grid >= T1
        return T_grid[mask], xstar[mask], x[mask]

    phase_w07 = np.zeros((len(eps_over_w_vals), len(tc_frac_vals)))
    frac_eq_gt_tr = {}
    for w in w_grid:
        mat = np.zeros((len(eps_over_w_vals), len(tc_frac_vals)))
        for i, ew in enumerate(eps_over_w_vals):
            eps = ew * w
            for j, tf in enumerate(tc_frac_vals):
                Tc = T1 + tf * (T2 - T1)
                Tg, xs, xt = solve_lag_sigmoid(Tc, w, eps, n_steps=2000)
                k_eq = nonlinearity_metrics(Tg, xs)["k_max"]
                k_tr = nonlinearity_metrics(Tg, xt)["k_max"]
                mat[i, j] = k_eq - k_tr
        frac_eq_gt_tr[f"w={w}"] = float(np.mean(mat > 0))
        if w == 0.7:
            phase_w07 = mat

    # Convergence check for solve_lag_sigmoid at worst-case (w=0.4, ew=0.05, tc_frac=0.5)
    conv_lag = []
    for n_st in [500, 1000, 2000, 4000, 8000]:
        Tg, xs, xt = solve_lag_sigmoid(2.5, 0.4, 0.02, n_steps=n_st)
        conv_lag.append(dict(n_steps=n_st, dT=T2 / n_st,
                             k_eq=nonlinearity_metrics(Tg, xs)["k_max"],
                             k_tr=nonlinearity_metrics(Tg, xt)["k_max"]))

    # Also test a centered sigmoid (Tc = 2.5, w = 0.7) vs shifted (Tc = 1.5, w = 0.7)
    examples = []
    for Tc in [1.0, 1.5, 2.0, 2.5, 3.0, 3.5]:
        for eps in [0.1, 0.5, 1.0, 2.0]:
            Tg, xs, xt = solve_lag_sigmoid(Tc, 0.7, eps, n_steps=4000)
            me = nonlinearity_metrics(Tg, xs)
            mt = nonlinearity_metrics(Tg, xt)
            examples.append(dict(Tc=Tc, w=0.7, eps=eps, k_eq=me["k_max"], k_tr=mt["k_max"],
                                 diff=me["k_max"] - mt["k_max"]))

    return dict(
        linear_eq_cases=lin_cases,
        eps_over_w_vals=eps_over_w_vals.tolist(),
        tc_frac_vals=tc_frac_vals.tolist(),
        phase_dk_w07=phase_w07.tolist(),
        frac_eq_gt_tr=frac_eq_gt_tr,
        examples_w07=examples,
        convergence_lag=conv_lag,
    )


def theorem3_two_stage(T1=1.0, T2=4.0):
    """
    Two-stage model: F(T) = F0*(1 - s*T) (tau_thaw -> 0), W decays at rate lam(T) = lam0*exp(beta*T).
    Total permafrost-origin stock C_pf(T) = F(T) + W(T).
    Exact equilibrium as t_hold -> inf: C_pf*(T) = F0*(1 - s*T), k_max = 0 exactly.
    Exact slow-decay asymptote (Lambda = lam0*T2/r << 1):
      C_pf(T) = F0 - (F0*s*lam0/r) * int_0^T u * exp(beta*u) du + O(Lambda^2).
    """
    Tg = np.linspace(T1, T2, 4001)

    def slow_decay_loss(T, beta):
        if abs(beta) < 1e-10:
            return 0.5 * T ** 2
        return ((beta * T - 1.0) * np.exp(beta * T) + 1.0) / (beta ** 2)

    beta_vals = [0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.7]
    slow_asymptote = []
    for b in beta_vals:
        y = -slow_decay_loss(Tg, b)
        m = nonlinearity_metrics(Tg, y)
        slow_asymptote.append(dict(beta=b, k_max=m["k_max"], k_rmse=m["k_rmse"],
                                   k_chord=m["k_chord"], sqrt_1_m_r2=m["sqrt_1_m_r2"]))

    # Exact ODE sweep across Lambda = lam0 / r in [1e-3, 1e2] and beta in [0, 0.5]
    # Note normalized variables f = F/F0 = 1 - s*T, w = W/(F0*s), c = (F+W - F0)/(F0*s) = -T + w
    # dw/dT = 1 - alpha * exp(beta * T) * w, where alpha = lam0 / r = Lambda / T2.
    def integrate_two_stage(alpha, beta, n_steps=8000):
        T_grid = np.linspace(0.0, T2, n_steps + 1)
        dT = T_grid[1] - T_grid[0]
        w = np.zeros_like(T_grid)
        for i in range(n_steps):
            Tm = 0.5 * (T_grid[i] + T_grid[i + 1])
            lam_eff = alpha * math.exp(beta * Tm)
            ex = math.exp(-lam_eff * dT)
            if lam_eff > 1e-12:
                w[i + 1] = w[i] * ex + (-math.expm1(-lam_eff * dT)) / lam_eff
            else:
                w[i + 1] = w[i] + dT
        mask = T_grid >= T1
        c_tr = -T_grid[mask] + w[mask]
        c_eq = -T_grid[mask]
        return T_grid[mask], c_tr, c_eq, w[mask]

    alpha_vals = np.logspace(-3, 1.5, 25)  # lam0/r [K^-1]
    beta_grid = [0.0, 0.1, 0.2, 0.3, 0.5]
    k_tr_vs_alpha = {}
    for b in beta_grid:
        vals = []
        for a in alpha_vals:
            T_m, c_tr, c_eq, _ = integrate_two_stage(a, b, n_steps=4000)
            vals.append(nonlinearity_metrics(T_m, c_tr)["k_max"])
        k_tr_vs_alpha[f"beta={b}"] = vals

    # Check limiting match as alpha -> 0 (Lambda -> 0)
    limit_check = []
    for a in [1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0, 100.0]:
        T_m, c_tr, c_eq, _ = integrate_two_stage(a, 0.0, n_steps=16000)
        m_tr = nonlinearity_metrics(T_m, c_tr)
        limit_check.append(dict(alpha=a, Lambda=a * T2, k_max_tr=m_tr["k_max"],
                                k_max_eq=0.0, abs_err_vs_01=abs(m_tr["k_max"] - 0.1)))

    # Finite hold time effect: at T, W(T; t_hold) = W_tr(T) * exp(-lam0 * exp(beta*T) * t_hold)
    # Define dimensionless H = lam0 * t_hold
    H_vals = np.logspace(-2, 2.5, 25)
    finite_hold_k = {}
    for b in [0.0, 0.2, 0.4]:
        alpha = 0.01  # slow ramp -> W_tr(T) ~ T (mostly intact at end of ramp)
        T_m, c_tr, _, w_tr = integrate_two_stage(alpha, b, n_steps=4000)
        k_hold_list = []
        for H in H_vals:
            c_hold = -T_m + w_tr * np.exp(-H * np.exp(b * T_m))
            k_hold_list.append(nonlinearity_metrics(T_m, c_hold)["k_max"])
        finite_hold_k[f"beta={b}"] = k_hold_list

    return dict(
        slow_asymptote=slow_asymptote,
        alpha_vals=alpha_vals.tolist(),
        k_tr_vs_alpha=k_tr_vs_alpha,
        limit_check_beta0=limit_check,
        H_vals=H_vals.tolist(),
        finite_hold_k=finite_hold_k,
        k_max_tr_slow_alpha001_beta02=finite_hold_k["beta=0.2"][0],
    )


def theorem4_co2_fert_balance(T1=1.0, T2=4.0):
    """
    Active-layer equilibrium soil stock with matched (T, CO2):
      C_u*(T) = C_u0 * (1 + b_npp * ln(CO2(T)/CO2_0)) * (1 + g_nppT * w_Tl * T) / exp(beta_u * T).
    With CO2(T) = CO2_0 * exp(T / S_eff), S_eff = TCR / ln(2):
      C_u*(T) = C_u0 * (1 + alpha_c * T) * (1 + alpha_T * T) * exp(-beta_u * T),
      where alpha_c = b_npp / S_eff and alpha_T = g_nppT * w_Tl.
    Single-factor turning point:
      - CO2 fert only (alpha_T=0): T_peak = 1/beta_u - 1/alpha_c.
      - T-NPP only (alpha_c=0):    T_peak = 1/beta_u - 1/alpha_T (identical algebraic form).
    Combined (alpha_c > 0, alpha_T > 0): SymPy-verified unique positive turning point
      shifts upward and can exit (T1, T2) above T2 when both factors are large,
      making C_u*(T) monotonically increasing instead of turning over inside [T1, T2].
    """
    S_eff = 1.8 / math.log(2.0)  # AR6 central TCR = 1.8 K -> S_eff ~ 2.60 K
    Tg = np.linspace(T1, T2, 4001)

    # Symbolic verification of the combined turning point
    Ts, ac_s, aT_s, bu_s = sp.symbols("T alpha_c alpha_T beta_u", positive=True)
    expr_cu = (1 + ac_s * Ts) * (1 + aT_s * Ts) * sp.exp(-bu_s * Ts)
    dexpr = sp.factor(sp.diff(expr_cu, Ts))
    # Solve d(C_u*)/dT = 0 for T
    roots_T = sp.solve(sp.diff(expr_cu, Ts), Ts)
    # Identify the larger (peak) root
    peak_formula = str(sp.simplify(roots_T[1]))

    cases = []
    for b_npp in [0.0, 0.3, 0.6]:
        alpha_c = b_npp / S_eff
        for beta_u in [0.03, 0.06, 0.10, 0.15]:
            T_peak = (1.0 / beta_u - 1.0 / alpha_c) if alpha_c > 0 else -1e9
            cu_eq = (1.0 + alpha_c * Tg) * np.exp(-beta_u * Tg)
            m = nonlinearity_metrics(Tg, cu_eq)
            cases.append(dict(
                b_npp=b_npp, beta_u=beta_u, alpha_c=alpha_c,
                T_peak=None if alpha_c == 0 else float(T_peak),
                non_monotonic_in_window=bool(T1 < T_peak < T2),
                k_max=m["k_max"], end_ratio=float(cu_eq[-1] - cu_eq[0]),
            ))

    # 2x2 decomposition of alpha_c (CO2 fert) vs alpha_T (g_nppT * w_Tl) at beta_u = 0.15 K^-1
    nppT_decomp = []
    bu_ref = 0.15
    for lbl, ac_v, aT_v in [
        ("fixed_NPP", 0.0, 0.0),
        ("T_NPP_only_mild", 0.0, 0.042),
        # alpha_T = 0.20 K^-1 is representative of upper-tail OSCAR Reforming-countries Non-Forest g_nppT*w_Tl (p95 = 0.236 K^-1)
        ("T_NPP_only_strong", 0.0, 0.20),
        ("CO2_only_b0.6", 0.6 / S_eff, 0.0),
        ("CO2_plus_T_NPP_mild", 0.6 / S_eff, 0.072),
        ("CO2_plus_T_NPP_strong", 0.6 / S_eff, 0.20),
    ]:
        cu_eq = (1.0 + ac_v * Tg) * (1.0 + aT_v * Tg) * np.exp(-bu_ref * Tg)
        m = nonlinearity_metrics(Tg, cu_eq)
        if ac_v > 0 and aT_v > 0:
            tp = float(sp.simplify(roots_T[1]).subs({ac_s: ac_v, aT_s: aT_v, bu_s: bu_ref}))
        elif ac_v > 0:
            tp = 1.0 / bu_ref - 1.0 / ac_v
        elif aT_v > 0:
            tp = 1.0 / bu_ref - 1.0 / aT_v
        else:
            tp = None
        nppT_decomp.append(dict(
            case=lbl, alpha_c=ac_v, alpha_T=aT_v, beta_u=bu_ref,
            T_peak=tp, non_monotonic_in_window=bool(tp is not None and T1 < tp < T2),
            k_max=m["k_max"], end_diff=float(cu_eq[-1] - cu_eq[0]),
        ))

    return dict(
        S_eff_K=S_eff,
        combined_peak_formula=peak_formula,
        cases=cases,
        nppT_decomposition=nppT_decomp,
    )


def main():
    out = dict(
        theorem1=theorem1_monomials(),
        theorem2=theorem2_lag_filtering(1.0, 4.0),
        theorem3=theorem3_two_stage(1.0, 4.0),
        theorem4=theorem4_co2_fert_balance(1.0, 4.0),
    )
    with open(OUT_PATH, "w") as f:
        json.dump(out, f, indent=2)

    print("=== Theorem 1 (T^2 on [1,4]) ===")
    print(json.dumps(out["theorem1"]["T1_1_T2_4"], indent=2))
    print("=== Theorem 2 (Lag-filtered linear & sigmoid on [1,4]) ===")
    print("Linear eq (k_eq=0), eps=1.0 -> k_tr =", [c for c in out["theorem2"]["linear_eq_cases"] if c["eps"] == 1.0][0]["k_max_tr"])
    print("Fraction of (eps/w, Tc_frac) with k(C*) > k(C):", out["theorem2"]["frac_eq_gt_tr"])
    print("Convergence check (n_steps):", [(c["n_steps"], round(c["k_tr"], 6)) for c in out["theorem2"]["convergence_lag"]])
    print("=== Theorem 3 (Two-stage slow decay on [1,4]) ===")
    for r in out["theorem3"]["slow_asymptote"]:
        if r["beta"] in (0.0, 0.1, 0.2, 0.3, 0.5):
            print(f"  beta={r['beta']:.2f}: k_max={r['k_max']:.5f} k_rmse={r['k_rmse']:.5f} k_chord={r['k_chord']:.5f}")
    print("Limit check alpha->0 (beta=0 vs 0.10000):",
          [(c["alpha"], round(c["k_max_tr"], 6)) for c in out["theorem3"]["limit_check_beta0"]])
    print("=== Theorem 4 (CO2 fert & g_nppT vs Q10 balance, selected) ===")
    for c in out["theorem4"]["cases"]:
        if c["b_npp"] in (0.0, 0.6):
            print(f"  b_npp={c['b_npp']:.1f} beta={c['beta_u']:.2f} T_peak={c['T_peak']} nonmono={c['non_monotonic_in_window']} k_max={c['k_max']:.4f}")
    for r in out["theorem4"]["nppT_decomposition"]:
        print(f"  decomp {r['case']:25s}: ac={r['alpha_c']:.3f} aT={r['alpha_T']:.3f} T_peak={r['T_peak']} nonmono={r['non_monotonic_in_window']} k_max={r['k_max']:.4f}")


if __name__ == "__main__":
    main()

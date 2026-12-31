"""Module 1: Symbolic proofs, convergence tables, and limiting cases for Theorem 1
(exact Riccati-Schrodinger / Birman-Schwinger safe-overshoot criterion).

Validates:
1. Symbolic identities (sympy): Poschl-Teller exact eigenstate & Riccati
   heteroclinic orbit, reduction to the known tanh-ramp saddle-node case
   with lambda_max = 3 and exact critical rate 4/3 (Perryman & Wieczorek,
   reported in Ritchie & Sieber, arXiv:1509.01696, Sec. II), harmonic-oscillator
   limit matching arXiv:2602.19696 Result 3.1, delta-impulse limit matching the
   safe-volume bound from Hundertmark, Lieb & Thomas (1998, arXiv:math-ph/9806012),
   and parity invariance Delta_t <-> -Delta_t for symmetric competing pulses.
2. Grid & domain convergence table for Schrodinger FD (order 2 & 4) and
   Birman-Schwinger DST-I matrix, including one refinement beyond the setting
   used in Modules 2-3.
3. Limiting cases across k*tau in [0.05, 20]:
   - Poschl-Teller sech^2(t/tau) (exact closed form for all tau)
   - Asymmetric skewed meltwater pulse (where local parabola fails badly)
   - Canonical cubic heteroclinic pulse X' = (3X - X^3 + 2) / eps_tilde
     (matching arXiv:2602.19696 Corollary 3.1 as eps_tilde -> 0)
   - Competing symmetric double pulse (proving exact parity invariance in
     the 1D fold normal form for ALL finite durations/amplitudes).
"""

from __future__ import annotations

import json
import os
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp, trapezoid
from scipy.optimize import brentq

from spectral_overshoot import (
    analytic_bounds,
    birman_schwinger_top_eig,
    poschl_teller_M_crit,
    riccati_ode_tips,
    schrodinger_critical_scale,
    schrodinger_ground_shift,
)

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def verify_symbolic() -> dict:
    t, tau, k, sigma0, M, delta, c, a, Dt, MW, tauW = sp.symbols(
        "t tau k sigma0 M delta c a Dt MW tauW", positive=True
    )
    # 1. Poschl-Teller exact ground state & Riccati heteroclinic
    lam = k * tau
    u_pt = sp.cosh(t / tau) ** (-lam)
    M_pt = delta + sp.sqrt(delta / sigma0) / tau
    sch_res = sp.simplify(
        ((-sp.diff(u_pt, t, 2) + (k**2 - sigma0 * M * sp.cosh(t / tau) ** (-2)) * u_pt) / u_pt)
        .subs(M, M_pt)
        .subs(k, sp.sqrt(sigma0 * delta))
    )
    w_pt = sp.simplify(-sp.diff(u_pt, t) / (sigma0 * u_pt))
    ric_res = sp.simplify(
        (sp.diff(w_pt, t) - (M * sp.cosh(t / tau) ** (-2) - delta + sigma0 * w_pt**2))
        .subs(M, M_pt)
        .subs(k, sp.sqrt(sigma0 * delta))
    )

    # 2. Harmonic oscillator limit -> arXiv:2602.19696 Result 3.1
    u_ho = sp.exp(-a * t**2)
    ho_eq = sp.collect(
        sp.expand(
            ((-sp.diff(u_ho, t, 2) + (k**2 - sigma0 * (M + delta - c * t**2)) * u_ho) / u_ho)
            .subs(k, sp.sqrt(sigma0 * delta))
        ),
        t,
    )
    # For a = sqrt(sigma0*c)/2, constant term vanishes iff M = sqrt(c/sigma0)
    ho_sub = sp.simplify(ho_eq.subs(a, sp.sqrt(sigma0 * c) / 2).subs(M, sp.sqrt(c / sigma0)))

    # 3. Poschl-Teller impulsive limit (I = 2*M*tau fixed as tau -> 0)
    I_pt_crit = sp.simplify(sp.limit(2 * M_pt * tau, tau, 0))
    # 4. Poschl-Teller slow limit (M_crit - delta)*tau / sqrt(delta/sigma0) -> 1
    slow_pt = sp.simplify((M_pt - delta) * tau / sp.sqrt(delta / sigma0))

    # 5. Parity symmetry of competing symmetric pulses under Dt -> -Dt
    s = sp.symbols("s", real=True)
    p_sym = M * sp.cosh(t / tau) ** (-2) - MW * sp.cosh((t - Dt) / tauW) ** (-2)
    p_ref = M * sp.cosh(t / tau) ** (-2) - MW * sp.cosh((t + Dt) / tauW) ** (-2)
    parity_diff = sp.simplify(p_sym.subs(t, -t) - p_ref)

    # 6. Reduction to Perryman & Wieczorek tanh-ramp saddle-node case
    #    (reported in Ritchie & Sieber, arXiv:1509.01696, Sec. II):
    #      x' = (x + lam(t))^2 - 1,  lam(t) = (lam_max/2)*(tanh(eps_r*lam_max*t/2) + 1)
    #    Under y = x + lam(t), y' = (lam'(t) - 1) + y^2 with sigma0 = delta = 1,
    #    M = eps_r * lam_max^2 / 4, tau = 2 / (eps_r * lam_max).
    lam_max, eps_r = sp.symbols("lam_max eps_r", positive=True)
    lam_ramp = sp.Rational(1, 2) * lam_max * (sp.tanh(eps_r * lam_max * t / 2) + 1)
    dlam_dt = sp.diff(lam_ramp, t)
    M_ramp = eps_r * lam_max**2 / 4
    tau_ramp = 2 / (eps_r * lam_max)
    ramp_sech2_res = sp.simplify(dlam_dt - M_ramp * sp.cosh(t / tau_ramp) ** (-2))
    eps_crit_general = sp.simplify(
        sp.solve(sp.Eq(M_ramp, M_pt.subs({delta: 1, sigma0: 1, tau: tau_ramp})), eps_r)[0]
    )
    eps_crit_lmax3 = sp.simplify(eps_crit_general.subs(lam_max, 3))
    # Critical heteroclinic orbit x_edge(t) = y_edge(t) - lam(t) at lam_max = 3, eps_r = 4/3
    y_edge_lmax3 = sp.tanh((eps_crit_lmax3 * 3 * t) / 2)
    lam_lmax3 = lam_ramp.subs({lam_max: 3, eps_r: eps_crit_lmax3})
    x_edge_res = sp.simplify((y_edge_lmax3 - lam_lmax3) - (-lam_lmax3 / 3 - 1))

    # 7. Hundertmark-Lieb-Thomas (1998, arXiv:math-ph/9806012) safe-volume check:
    #    int_{-inf}^{inf} dlam/dt dt = lam_max <= I_imp(delta=1, sigma0=1) = 2
    #    matches the no-R-tipping boundary lam_max <= 2 in eps_crit = 4/(lam_max*(lam_max-2)).
    I_imp_unit = sp.simplify(I_pt_crit.subs({delta: 1, sigma0: 1}))

    return {
        "poschl_teller_schrodinger_residual": str(sch_res),
        "poschl_teller_riccati_w": str(w_pt),
        "poschl_teller_riccati_residual": str(ric_res),
        "harmonic_oscillator_residual_at_M_sqrt_c_over_sigma0": str(ho_sub),
        "poschl_teller_impulsive_volume_limit": str(I_pt_crit),
        "poschl_teller_slow_ratio": str(slow_pt),
        "competing_pulse_parity_diff": str(parity_diff),
        "perryman_wieczorek_dlam_sech2_residual": str(ramp_sech2_res),
        "perryman_wieczorek_eps_crit_general": str(eps_crit_general),
        "perryman_wieczorek_eps_crit_lam_max_3": str(eps_crit_lmax3),
        "perryman_wieczorek_x_edge_line_residual": str(x_edge_res),
        "hlt1998_unit_safe_volume_threshold": str(I_imp_unit),
    }


def bisection_riccati_scale(
    t_span: tuple[float, float],
    p_unit,
    delta: float,
    sigma0: float,
    bracket: tuple[float, float],
    rtol: float = 1e-8,
    max_step: float | None = None,
) -> float:
    lo, hi = bracket
    t_eval = np.array([t_span[0], t_span[1]])
    assert not riccati_ode_tips(t_eval, lambda t: lo * p_unit(t), delta, sigma0, max_step=max_step)
    assert riccati_ode_tips(t_eval, lambda t: hi * p_unit(t), delta, sigma0, max_step=max_step)
    while (hi - lo) / (0.5 * (hi + lo)) > rtol:
        mid = 0.5 * (lo + hi)
        if riccati_ode_tips(t_eval, lambda t: mid * p_unit(t), delta, sigma0, max_step=max_step):
            hi = mid
        else:
            lo = mid
    return float(0.5 * (lo + hi))


def run_convergence_study() -> dict:
    """Grid and domain convergence for Poschl-Teller (tau=1, delta=0.2, sigma0=2.0)
    and skewed asymmetric pulse."""
    delta, sigma0, tau = 0.2, 2.0, 1.0
    k = np.sqrt(sigma0 * delta)
    M_exact = poschl_teller_M_crit(tau, delta, sigma0)

    # Grid convergence at fixed L = 20 / k
    L = 20.0 / k
    pt_grid_rows = []
    for N in [201, 401, 801, 1601, 3201, 6401]:
        t = np.linspace(-L, L, N)
        p = np.cosh(t / tau) ** (-2)
        Mc2 = schrodinger_critical_scale(t, p, delta, sigma0, bracket=(0.1, 2.0), rtol=1e-12, order=2)
        Mc4 = schrodinger_critical_scale(t, p, delta, sigma0, bracket=(0.1, 2.0), rtol=1e-12, order=4)
        e_shift2 = schrodinger_ground_shift(t, M_exact * p, delta, sigma0, order=2)
        e_shift4 = schrodinger_ground_shift(t, M_exact * p, delta, sigma0, order=4)
        row = {
            "N": N,
            "dt": float(t[1] - t[0]),
            "rel_err_order2": float(abs(Mc2 - M_exact) / M_exact),
            "rel_err_order4": float(abs(Mc4 - M_exact) / M_exact),
            "E0_plus_k2_order2": float(e_shift2),
            "E0_plus_k2_order4": float(e_shift4),
        }
        if N <= 401:
            bs_top = birman_schwinger_top_eig(t, M_exact * p, delta, sigma0)
            row["BS_top_eig_minus_1"] = float(bs_top - 1.0)
        pt_grid_rows.append(row)

    # Domain convergence at fixed dt = L_ref / 1600 -> keep dx ≈ 0.01976
    dx_target = 2.0 * (20.0 / k) / 3200.0
    pt_domain_rows = []
    for L_mult in [4.0, 6.0, 8.0, 12.0, 16.0, 24.0]:
        Lm = L_mult / k
        N = int(round(2.0 * Lm / dx_target)) | 1
        t = np.linspace(-Lm, Lm, N)
        p = np.cosh(t / tau) ** (-2)
        Mc4 = schrodinger_critical_scale(t, p, delta, sigma0, bracket=(0.1, 2.0), rtol=1e-12, order=4)
        pt_domain_rows.append({
            "kL": float(L_mult),
            "N": N,
            "rel_err_order4": float(abs(Mc4 - M_exact) / M_exact),
        })

    # Asymmetric skewed pulse: p(t) = (e / alpha^alpha) * (t/tau)^alpha * exp(-t/tau) for t > 0
    # Normalized so peak = 1 at t = alpha * tau. Choose alpha = 1 (sharp rise, slow exp tail).
    alpha = 1.0
    p_skew = lambda t: (np.e * (t / tau) * np.exp(-t / tau)) if t > 0 else 0.0
    p_skew_vec = lambda t: np.where(t > 0, np.e * (t / tau) * np.exp(-t / tau), 0.0)
    t_span_skew = (-15.0 / k, 25.0 / k)
    M_ode_skew = bisection_riccati_scale(t_span_skew, p_skew, delta, sigma0, bracket=(0.1, 2.0), rtol=1e-10)
    skew_rows = []
    for N in [401, 801, 1601, 3201, 6401]:
        t = np.linspace(t_span_skew[0], t_span_skew[1], N)
        p = p_skew_vec(t)
        Mc2 = schrodinger_critical_scale(t, p, delta, sigma0, bracket=(0.1, 2.0), rtol=1e-12, order=2)
        Mc4 = schrodinger_critical_scale(t, p, delta, sigma0, bracket=(0.1, 2.0), rtol=1e-12, order=4)
        skew_rows.append({
            "N": N,
            "Mc_order2": float(Mc2),
            "Mc_order4": float(Mc4),
            "M_ode": float(M_ode_skew),
            "rel_err_order2": float(abs(Mc2 - M_ode_skew) / M_ode_skew),
            "rel_err_order4": float(abs(Mc4 - M_ode_skew) / M_ode_skew),
        })

    return {
        "poschl_teller_exact_M_crit": float(M_exact),
        "poschl_teller_grid_convergence": pt_grid_rows,
        "poschl_teller_domain_convergence": pt_domain_rows,
        "skew_pulse_convergence": skew_rows,
    }


def run_limiting_cases() -> dict:
    delta, sigma0 = 0.2, 2.0
    k = np.sqrt(sigma0 * delta)
    I_imp = 2.0 * np.sqrt(delta / sigma0)

    # 1. Poschl-Teller sweep across k*tau in [0.05, 20]
    pt_rows = []
    for ktau in [0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0]:
        tau = ktau / k
        M_exact = poschl_teller_M_crit(tau, delta, sigma0)
        L = max(14.0 / k, 18.0 * tau)
        N = 4001
        t = np.linspace(-L, L, N)
        p = M_exact * np.cosh(t / tau) ** (-2)
        b = analytic_bounds(t, p, delta, sigma0)
        M_ode = bisection_riccati_scale(
            (-L, L), lambda s, tau=tau: float(np.cosh(s / tau) ** (-2)),
            delta, sigma0, bracket=(0.5 * delta, 2.0 * M_exact), rtol=1e-7, max_step=0.5 * tau,
        )
        # BS check on coarser grid (N=401)
        t_bs = np.linspace(-L, L, 401)
        p_bs = M_exact * np.cosh(t_bs / tau) ** (-2)
        bs_top = birman_schwinger_top_eig(t_bs, p_bs, delta, sigma0)
        pt_rows.append({
            "k_tau": float(ktau),
            "tau": float(tau),
            "M_exact": float(M_exact),
            "M_ode": float(M_ode),
            "ode_rel_err": float(abs(M_ode - M_exact) / M_exact),
            "volume_over_impulsive": float(2.0 * M_exact * tau / I_imp),
            "BS_top_eig_N401": float(bs_top),
            **b,
        })

    # 2. Asymmetric skewed pulse sweep: p(t) = (t/tau) * exp(1 - t/tau) for t > 0
    skew_sweep = []
    for ktau in [0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0]:
        tau = ktau / k
        t0, t1 = -12.0 / k, max(12.0 / k, 22.0 * tau)
        t = np.linspace(t0, t1, 6001)
        p_unit = np.where(t > 0, np.e * (t / tau) * np.exp(-t / tau), 0.0)
        Mc = schrodinger_critical_scale(t, p_unit, delta, sigma0, bracket=(0.5 * delta, 50.0), rtol=1e-11, order=4)
        p_func = lambda s, tau=tau: float(np.e * (s / tau) * np.exp(-s / tau)) if s > 0 else 0.0
        M_ode = bisection_riccati_scale((t0, t1), p_func, delta, sigma0, bracket=(0.5 * delta, 2.0 * Mc), rtol=1e-7, max_step=0.5 * tau)
        b = analytic_bounds(t, Mc * p_unit, delta, sigma0)
        skew_sweep.append({
            "k_tau": float(ktau),
            "tau": float(tau),
            "M_schrodinger": float(Mc),
            "M_ode": float(M_ode),
            "rel_err": float(abs(Mc - M_ode) / M_ode),
            "volume_over_impulsive": float(trapezoid(Mc * p_unit, t) / I_imp),
            **b,
        })

    # 3. Canonical cubic heteroclinic pulse (arXiv:2602.19696 Corollary 3.1):
    #    (1/eps_tilde) * X' = 3X - X^3 + 2  =>  X' = eps_tilde * (3X - X^3 + 2)
    #    p(t) = gamma_tilde * X'(t). Note width ~ 1/eps_tilde, peak = 4*eps_tilde,
    #    total integral int X'(t) dt = 2 - (-1) = 3 (independent of eps_tilde!).
    #    eps_tilde -> 0 is slow/adiabatic (Corollary 3.1 limit);
    #    eps_tilde -> inf is fast/impulsive (Sobolev safe-volume limit: gamma_tilde -> I_imp / 3).
    cubic_rows = []
    S_back, S_fwd = 40.0, 20.0
    sol_uf = solve_ivp(lambda s, X: [3 * X[0] - X[0] ** 3 + 2],
                       (0.0, S_fwd), [1.0], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
    sol_ub = solve_ivp(lambda s, X: [3 * X[0] - X[0] ** 3 + 2],
                       (0.0, -S_back), [1.0], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)

    def c_unit_scalar(t_val: float, eps_t: float) -> float:
        s = eps_t * t_val
        if s >= S_fwd or s <= -S_back:
            return 0.0
        Xv = float(sol_uf.sol(s)[0] if s >= 0 else sol_ub.sol(s)[0])
        Xv = min(max(Xv, -1.0), 2.0)
        return eps_t * (3.0 * Xv - Xv**3 + 2.0)

    for eps_t in [0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0]:
        T_back = max(S_back / eps_t, 12.0 / k)
        T_fwd = max(S_fwd / eps_t, 12.0 / k)
        # Ensure grid resolves pulse width 1/eps_t: dt <= 1/(8*eps_t)
        N_need = int(np.ceil((T_back + T_fwd) * (8.0 * eps_t))) | 1
        N_grid = max(4001, min(N_need, 10001))
        t_grid = np.linspace(-T_back, T_fwd, N_grid)
        s_grid = eps_t * t_grid
        X_grid = np.where(
            s_grid <= -S_back, -1.0,
            np.where(s_grid >= S_fwd, 2.0,
                     np.where(s_grid >= 0, sol_uf.sol(np.clip(s_grid, 0.0, S_fwd))[0],
                              sol_ub.sol(np.clip(s_grid, -S_back, 0.0))[0]))
        )
        X_grid = np.clip(X_grid, -1.0, 2.0)
        c_unit = eps_t * (3.0 * X_grid - X_grid**3 + 2.0)
        ord_use = 4 if N_grid <= 6001 else 2
        gc_sch = schrodinger_critical_scale(t_grid, c_unit, delta, sigma0, bracket=(1e-4, 1e3), rtol=1e-11, order=ord_use)
        gc_ode = bisection_riccati_scale(
            (-T_back, T_fwd), lambda s, eps_t=eps_t: c_unit_scalar(s, eps_t),
            delta, sigma0, bracket=(0.5 * gc_sch, 1.5 * gc_sch), rtol=1e-7, max_step=0.5 / eps_t,
        )
        # Corollary 3.1 (arXiv:2602.19696 eq. (41)): F/4 * sqrt(1/(6*eps_t^3*g)) * (4*g*eps_t - b) = 1
        F = np.sqrt(2.0 * sigma0)
        def cor_eq(g):
            return (F / 4.0) * (4.0 * g * eps_t - delta) / np.sqrt(6.0 * eps_t**3 * g) - 1.0
        g_no = delta / (4.0 * eps_t)
        gc_cor = float(brentq(cor_eq, g_no + 1e-12, g_no * 100.0 + 10.0, rtol=1e-12))
        gc_sobolev = float(I_imp / 3.0)  # since integral of X'(t) dt = 2 - (-1) = 3!
        cubic_rows.append({
            "eps_tilde": float(eps_t),
            "N_grid": int(N_grid),
            "gamma_ode": float(gc_ode),
            "gamma_schrodinger": float(gc_sch),
            "gamma_cor31_sinet": float(gc_cor),
            "gamma_no_overshoot": float(g_no),
            "gamma_sobolev_safe_volume": float(gc_sobolev),
            "sch_rel_err": float(abs(gc_sch - gc_ode) / gc_ode),
            "cor31_rel_err": float(abs(gc_cor - gc_ode) / gc_ode),
            "total_volume_ratio": float(3.0 * gc_ode / I_imp),
        })

    # 4. Parity invariance check for competing symmetric pulses in 1D fold normal form
    tauG, tauW, MW = 1.0, 0.8, 0.35
    L = 20.0 / k
    t = np.linspace(-L, L, 4001)
    parity_rows = []
    for Dt in [0.25, 0.5, 1.0, 2.0, 4.0]:
        p_pos = np.cosh(t / tauG) ** (-2)
        p_neg = MW * np.cosh((t - Dt) / tauW) ** (-2)
        p_neg_mir = MW * np.cosh((t + Dt) / tauW) ** (-2)
        Mc_pos = schrodinger_critical_scale(t, p_pos - p_neg, delta, sigma0, bracket=(0.05, 5.0), rtol=1e-11, order=4)
        # Note: p_pos - p_neg can be negative; compute ground-state shift at fixed MG = 0.65
        MG_test = 0.65
        e_pos = schrodinger_ground_shift(t, MG_test * np.cosh(t / tauG) ** (-2) - p_neg, delta, sigma0, order=4)
        e_mir = schrodinger_ground_shift(t, MG_test * np.cosh(t / tauG) ** (-2) - p_neg_mir, delta, sigma0, order=4)
        # Also verify direct ODE bisection agrees
        ode_pos = bisection_riccati_scale(
            (-L, L), lambda s, Dt=Dt: float(np.cosh(s / tauG) ** (-2) - MW * np.cosh((s - Dt) / tauW) ** (-2)),
            delta, sigma0, bracket=(0.1, 3.0), rtol=1e-9,
        )
        ode_mir = bisection_riccati_scale(
            (-L, L), lambda s, Dt=Dt: float(np.cosh(s / tauG) ** (-2) - MW * np.cosh((s + Dt) / tauW) ** (-2)),
            delta, sigma0, bracket=(0.1, 3.0), rtol=1e-9,
        )
        parity_rows.append({
            "Dt": float(Dt),
            "E0_shift_plus": float(e_pos),
            "E0_shift_minus": float(e_mir),
            "abs_E0_diff": float(abs(e_pos - e_mir)),
            "ode_MG_crit_plus": float(ode_pos),
            "ode_MG_crit_minus": float(ode_mir),
            "rel_ode_diff": float(abs(ode_pos - ode_mir) / ode_pos),
        })

    # 5. Direct ODE (both shifted y=x+lam and original unshifted x'=(x+lam)^2-1)
    #    + Schrodinger check of Perryman & Wieczorek tanh-ramp saddle-node case
    #    (Ritchie & Sieber, arXiv:1509.01696, Sec. II):
    #      x' = (x + lam(t))^2 - 1,  lam(t) = (lam_max/2)*(tanh(eps_r*lam_max*t/2) + 1)
    #    Exact critical rate eps_c = 4 / (lam_max * (lam_max - 2)) (4/3 at lam_max = 3).
    def unshifted_ramp_tips(eps_r: float, lmax: float) -> bool:
        tau_r = 2.0 / (eps_r * lmax)
        t0, t1 = -max(18.0, 14.0 * tau_r), max(18.0, 14.0 * tau_r)
        lam0 = 0.5 * lmax * (np.tanh(0.5 * eps_r * lmax * t0) + 1.0)
        x0 = -lam0 - 1.0
        def rhs_u(t_v, x_v):
            lam_v = 0.5 * lmax * (np.tanh(0.5 * eps_r * lmax * t_v) + 1.0)
            return [(x_v[0] + lam_v) ** 2 - 1.0]
        def ev_u(t_v, x_v):
            return 20.0 - x_v[0]
        ev_u.terminal = True
        ev_u.direction = -1
        sol_u = solve_ivp(
            rhs_u, (t0, t1), [x0], method="DOP853",
            rtol=1e-11, atol=1e-13, max_step=0.25 * tau_r, events=ev_u,
        )
        if len(sol_u.t_events[0]) > 0 or sol_u.y[0, -1] >= 20.0:
            return True
        return bool(sol_u.y[0, -1] > -lmax + 1.0)

    lam_max_2_no_tip = [unshifted_ramp_tips(e_test, 2.0) for e_test in [1.0, 10.0, 100.0]]

    pw_rows = []
    for lmax in [2.5, 3.0, 4.0, 5.0]:
        eps_exact = 4.0 / (lmax * (lmax - 2.0))
        def ramp_tips(eps_r: float, lmax: float = lmax) -> bool:
            tau_r = 2.0 / (eps_r * lmax)
            t_span = (-max(16.0, 14.0 * tau_r), max(16.0, 14.0 * tau_r))
            M_r = 0.25 * eps_r * lmax * lmax
            return riccati_ode_tips(
                np.array(t_span),
                lambda s, M_r=M_r, tau_r=tau_r: float(M_r * np.cosh(s / tau_r) ** (-2)),
                delta=1.0,
                sigma0=1.0,
                rtol=1e-10,
                atol=1e-12,
                max_step=0.4 * tau_r,
            )
        lo_e, hi_e = 0.5 * eps_exact, 1.5 * eps_exact
        assert not ramp_tips(lo_e)
        assert ramp_tips(hi_e)
        while (hi_e - lo_e) / eps_exact > 1e-8:
            mid_e = 0.5 * (lo_e + hi_e)
            if ramp_tips(mid_e):
                hi_e = mid_e
            else:
                lo_e = mid_e
        eps_ode = float(0.5 * (lo_e + hi_e))
        # Direct unshifted x' = (x + lam(t))^2 - 1 bisection
        lo_u, hi_u = 0.5 * eps_exact, 1.5 * eps_exact
        assert not unshifted_ramp_tips(lo_u, lmax)
        assert unshifted_ramp_tips(hi_u, lmax)
        while (hi_u - lo_u) / eps_exact > 1e-9:
            mid_u = 0.5 * (lo_u + hi_u)
            if unshifted_ramp_tips(mid_u, lmax):
                hi_u = mid_u
            else:
                lo_u = mid_u
        eps_unshifted = float(0.5 * (lo_u + hi_u))
        # Schrodinger ground-state shift at exact eps_exact (should be 0)
        tau_ex = 2.0 / (eps_exact * lmax)
        L_ex = max(16.0, 16.0 * tau_ex)
        t_ex = np.linspace(-L_ex, L_ex, 4001)
        p_ex = 0.25 * eps_exact * lmax * lmax * np.cosh(t_ex / tau_ex) ** (-2)
        e0_ex = schrodinger_ground_shift(t_ex, p_ex, delta=1.0, sigma0=1.0, order=4)
        pw_rows.append({
            "lam_max": float(lmax),
            "eps_crit_exact": float(eps_exact),
            "eps_crit_ode": eps_ode,
            "rel_err_ode": float(abs(eps_ode - eps_exact) / eps_exact),
            "eps_crit_ode_unshifted": eps_unshifted,
            "rel_err_unshifted": float(abs(eps_unshifted - eps_exact) / eps_exact),
            "schrodinger_E0_at_exact": float(e0_ex),
        })

    return {
        "delta": delta,
        "sigma0": sigma0,
        "k": float(k),
        "impulsive_volume_exact": float(I_imp),
        "poschl_teller_sweep": pt_rows,
        "skew_pulse_sweep": skew_sweep,
        "cubic_heteroclinic_sweep": cubic_rows,
        "parity_symmetry_check": parity_rows,
        "perryman_wieczorek_tanh_check": pw_rows,
        "perryman_wieczorek_lam_max_2_no_tip_at_eps_1_10_100": lam_max_2_no_tip,
    }


def main() -> None:
    sym = verify_symbolic()
    conv = run_convergence_study()
    lim = run_limiting_cases()
    out = {"symbolic": sym, "convergence": conv, "limiting_cases": lim}
    path = os.path.join(OUT_DIR, "01_theory_and_limiting_cases.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)

    print("=== MODULE 1: SYMBOLIC VERIFICATION ===")
    for k, v in sym.items():
        print(f"  {k}: {v}")

    print("\n=== POSCHL-TELLER GRID CONVERGENCE (exact M_crit=%.8f) ===" % conv["poschl_teller_exact_M_crit"])
    for r in conv["poschl_teller_grid_convergence"]:
        bs = f"  BS-1={r['BS_top_eig_minus_1']:+.2e}" if "BS_top_eig_minus_1" in r else ""
        print(f"  N={r['N']:4d} dt={r['dt']:.5f}  err2={r['rel_err_order2']:.2e}  err4={r['rel_err_order4']:.2e}{bs}")

    print("\n=== POSCHL-TELLER DOMAIN CONVERGENCE ===")
    for r in conv["poschl_teller_domain_convergence"]:
        print(f"  kL={r['kL']:4.1f}  N={r['N']:4d}  err4={r['rel_err_order4']:.2e}")

    print("\n=== SKEW PULSE LIMITING CASES (exact vs parabola vs Sobolev vs variational) ===")
    for r in lim["skew_pulse_sweep"]:
        print(f"  k*tau={r['k_tau']:5.2f}  M_ode={r['M_ode']:.5f}  sch_err={r['rel_err']:.2e}  "
              f"parab={r['parabola_sinet_ratio']:.3f}  L1={r['sobolev_l1_ratio']:.3f}  "
              f"HS+={r['hs_pos_ratio']:.3f}  vExp={r['var_exp_trigger']:.3f}  vG={r['var_gauss_trigger']:.3f}")

    print("\n=== CUBIC HETEROCLINIC (Corollary 3.1 of arXiv:2602.19696 vs Theorem 1) ===")
    for r in lim["cubic_heteroclinic_sweep"]:
        print(f"  eps={r['eps_tilde']:5.3f}  g_ode={r['gamma_ode']:.5f}  g_sch={r['gamma_schrodinger']:.5f} "
              f"(err={r['sch_rel_err']:.2e})  g_cor31={r['gamma_cor31_sinet']:.5f} "
              f"(err={r['cor31_rel_err']:.2e})  g_sob={r['gamma_sobolev_safe_volume']:.5f}  "
              f"V/V_imp={r['total_volume_ratio']:.3f}")

    print("\n=== PARITY INVARIANCE CHECK (Dt <-> -Dt) ===")
    for r in lim["parity_symmetry_check"]:
        print(f"  Dt={r['Dt']:4.2f}  |dE0|={r['abs_E0_diff']:.2e}  "
              f"ode+={r['ode_MG_crit_plus']:.7f}  ode-={r['ode_MG_crit_minus']:.7f}  "
              f"rel_diff={r['rel_ode_diff']:.2e}")
    print("\n=== PERRYMAN & WIECZOREK TANH-RAMP CHECK (arXiv:1509.01696 Sec. II) ===")
    print("  lam_max=2.0 no-tip at eps=1,10,100:", lim["perryman_wieczorek_lam_max_2_no_tip_at_eps_1_10_100"])
    for r in lim["perryman_wieczorek_tanh_check"]:
        print(f"  lam_max={r['lam_max']:3.1f}  eps_exact={r['eps_crit_exact']:.8f}  "
              f"eps_ode={r['eps_crit_ode']:.8f} (err={r['rel_err_ode']:.2e})  "
              f"unshifted={r['eps_crit_ode_unshifted']:.8f} (err={r['rel_err_unshifted']:.2e})  "
              f"E0_sch={r['schrodinger_E0_at_exact']:+.2e}")
    print(f"\nSaved {path}")


if __name__ == "__main__":
    main()

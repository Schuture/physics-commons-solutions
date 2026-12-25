#!/usr/bin/env python3
"""
Retarded, momentum, and conserved-trap-stress O((omega A / c)^2) corrections
to fringe visibility in gravitational harmonium for massless spin-2, spin-1,
and spin-0 mediators normalized to the same static Newtonian force magnitude.

Reproduces all analytical identities, numerical integrals, convergence checks,
gauge-invariance checks, and independent exact validations reported in
submission/PC-005393/solution.md.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 submission/PC-005393/harmonium_retarded.py
"""
import json
import os
import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import ellipk, ellipe

OUT_JSON = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json")

# Harmonium phase conventions:
#   Conv A (arXiv:2503.20855): alpha_1 = (1, e^{i pi/4}) A/x0, alpha_2 = (e^{i pi/2}, e^{i 3pi/4}) A/x0
#     x_j(s) = cos(s - phi_j), v_j(s) = -sin(s - phi_j), crossings at s_n = pi/8 + n*pi (n >= 0).
#   Conv B (arXiv:2302.05463): alpha_1 = (1, e^{-i pi/4}) A/x0, alpha_2 = (e^{i pi/2}, e^{i pi/4}) A/x0
#     first forward crossings at s_n = 7*pi/8 + n*pi (n >= 0).
PHI1_A = [0.0, np.pi / 4.0]
PHI2_A = [np.pi / 2.0, 3.0 * np.pi / 4.0]
PHI1_B = [0.0, -np.pi / 4.0]
PHI2_B = [np.pi / 2.0, np.pi / 4.0]


def traj_integrals(p1, p2, s_start, s_end, epsabs=1e-13, epsrel=1e-13, limit=400):
    """Evaluate I_0, I_K, I_U, I_ret, I_T2 over [s_start, s_end] for aa+bb-ab-ba."""
    def branch_sum(fn, split_zeros=False):
        total = 0.0
        for j, a in enumerate(p1):
            for k, b in enumerate(p2):
                sgn = 1.0 if j == k else -1.0
                if split_zeros:
                    pts = [s_start, s_end]
                    for ph in (a, b):
                        m_lo = int(np.floor((s_start - ph - np.pi / 2) / np.pi)) - 1
                        m_hi = int(np.ceil((s_end - ph - np.pi / 2) / np.pi)) + 1
                        for m_i in range(m_lo, m_hi + 1):
                            z = ph + np.pi / 2 + m_i * np.pi
                            if s_start < z < s_end:
                                pts.append(z)
                    pts = sorted(set(pts))
                else:
                    pts = [s_start, s_end]
                acc = 0.0
                for u, v in zip(pts[:-1], pts[1:]):
                    val, _ = quad(lambda s: fn(s, a, b), u, v,
                                  epsabs=epsabs, epsrel=epsrel, limit=limit)
                    acc += val
                total += sgn * acc
        return total

    def x1(s, a): return np.cos(s - a)
    def x2(s, b): return np.cos(s - b)
    def v1(s, a): return -np.sin(s - a)
    def v2(s, b): return -np.sin(s - b)
    def r12(s, a, b): return np.hypot(x1(s, a), x2(s, b))

    I_0 = branch_sum(lambda s, a, b: 1.0 / r12(s, a, b))
    I_K = branch_sum(lambda s, a, b: 0.5 * (v1(s, a)**2 + v2(s, b)**2) / r12(s, a, b))
    I_U = branch_sum(lambda s, a, b: 0.5 * (x1(s, a)**2 + x2(s, b)**2) / r12(s, a, b))
    # n = (x1, -x2)/r, v1 = (v1, 0), v2 = (0, v2) => v1.v2 = 0, -(v1.n)(v2.n)/(2r) = +(x1 v1 x2 v2)/(2 r^3)
    I_ret = branch_sum(
        lambda s, a, b: 0.5 * (x1(s, a) * v1(s, a) * x2(s, b) * v2(s, b)) / r12(s, a, b)**3
    )

    def t2_integrand(s, a, b):
        X, Y = abs(x1(s, a)), abs(x2(s, b))
        if X < 1e-15 or Y < 1e-15:
            return 0.0
        return -(X * np.arcsinh(X / Y) + Y * np.arcsinh(Y / X))

    I_T2 = branch_sum(t2_integrand, split_zeros=True)
    return {"I_0": I_0, "I_K": I_K, "I_U": I_U, "I_ret": I_ret, "I_T2": I_T2}


def elliptic_secular():
    """Exact closed-form secular integrals per half-period pi via K(m), E(m)."""
    a = np.sqrt(1.0 + 1.0 / np.sqrt(2.0))
    m = 2.0 * (np.sqrt(2.0) - 1.0)
    K_m = float(ellipk(m))
    E_m = float(ellipe(m))
    I_0 = 2.0 * np.pi - (4.0 / a) * K_m
    I_U = np.pi - 2.0 * a * E_m
    I_K = I_0 - I_U
    I_ret = np.pi / 8.0 + 0.5 * I_0 - 1.25 * I_U
    I_ret_KE = -np.pi / 8.0 - 2.0 * K_m / a + 2.5 * a * E_m
    return {"a": float(a), "m": float(m), "K": K_m, "E": E_m,
            "I_0": I_0, "I_U": I_U, "I_K": I_K,
            "I_ret": I_ret, "I_ret_KE": I_ret_KE}


def spin1_es_trap_check(I_0, I_ret):
    """Exact Lindstedt-Poincare + ODE check for H_ES = sqrt(m^2 c^4 + p^2 c^2) + 1/2 m w^2 x^2."""
    # d^2x/dt^2 + x = +(3/2) eps x (x')^2 => wt = 1 - (3/16) eps,
    # x(s) = cos(s) + (3/64) eps [cos(3s) - cos(s)] for fixed turning point x(0) = A,
    # or x(s) = cos(s) + (3/64) eps cos(3s) for fixed fundamental harmonic amplitude.
    def dI0_anh(fix_turning):
        def x1p(s):
            return (3.0 / 64.0) * (np.cos(3.0 * s) - np.cos(s)) if fix_turning else (3.0 / 64.0) * np.cos(3.0 * s)
        val = 0.0
        for j, a in enumerate(PHI1_A):
            for k, b in enumerate(PHI2_A):
                sgn = 1.0 if j == k else -1.0
                def g(s):
                    x1, x2 = np.cos(s - a), np.cos(s - b)
                    return -(x1 * x1p(s - a) + x2 * x1p(s - b)) / np.hypot(x1, x2)**3
                val += sgn * quad(g, 0.0, np.pi, epsabs=1e-13, epsrel=1e-13, limit=400)[0]
        return val

    dI_tp = dI0_anh(True)
    dI_fn = dI0_anh(False)
    ode_rows = []
    for beta in [0.02, 0.01, 0.005]:
        eps = beta**2
        def rhs(t, y):
            return [y[1] / np.sqrt(1.0 + eps * y[1]**2), -y[0]]
        sol_q = solve_ivp(rhs, [0.0, 2.0], [1.0, 0.0], rtol=1e-13, atol=1e-15,
                          events=lambda t, y: y[0])
        Tq = float(sol_q.t_events[0][0])
        wt = np.pi / (2.0 * Tq)
        sol_full = solve_ivp(rhs, [0.0, 4.0 * Tq], [1.0, 0.0], rtol=1e-13, atol=1e-15, dense_output=True)
        def orbit(t, ph):
            x, p = sol_full.sol((t - ph / wt) % (4.0 * Tq))
            return x, p / np.sqrt(1.0 + eps * p**2)
        I_es = 0.0
        for j, a in enumerate(PHI1_A):
            for k, b in enumerate(PHI2_A):
                sgn = 1.0 if j == k else -1.0
                def g(t):
                    x1, v1 = orbit(t, a)
                    x2, v2 = orbit(t, b)
                    r = np.hypot(x1, x2)
                    return (1.0 + 0.5 * eps * (x1 * v1 * x2 * v2) / r**2) / r
                I_es += sgn * quad(g, 0.0, 2.0 * Tq, epsabs=1e-13, epsrel=1e-13, limit=400)[0]
        ode_rows.append({
            "beta": beta,
            "dw_over_eps": float((wt - 1.0) / eps),
            "C_1_ES_fixed_turning_pt": float(2.0 * (I_es / I_0 - 1.0) / eps),
        })
    return {
        "jacobian": 3.0 / 16.0,
        "dI0_anharm_fixed_A_over_I0": float(dI_tp / I_0),
        "dI0_anharm_fixed_fund_over_I0": float(dI_fn / I_0),
        "C_1_ES_fixed_A": float(2.0 * (3.0 / 16.0 + dI_tp / I_0 + I_ret / I_0)),
        "C_1_ES_fixed_fund": float(2.0 * (3.0 / 16.0 + dI_fn / I_0 + I_ret / I_0)),
        "ode_check": ode_rows,
    }


def model_table(I_0, I_K, I_U, I_ret, I_T2, dI0_es_tp=None, dI0_es_fn=None):
    """Compute I_1/I_0, DeltaPhi_1/DeltaPhi_0, and C_s for 1 - V = (1 - V_0)(1 + C_s eps)."""
    specs = [
        ("static_T00_only", 0.5, I_0),
        ("spin2_matter_only_EIH", 0.5, I_0 + 2.0 * I_K + I_ret),
        ("spin2_T1_local_virial", 0.5, I_0 + 2.0 * I_K - 2.0 * I_U + I_ret),
        ("spin2_T2a_string_U_on_particle", 0.5, I_0 + 2.0 * I_K + I_T2 + I_ret),
        ("spin2_T2b_Hooke_string_U_on_spring", 0.5, 3.0 * I_K + 0.5 * I_T2 + I_ret),
        ("spin2_T3_elastic_nu_0", 0.5, I_0 + 2.0 * I_K - 1.0 * I_U + I_ret),
        ("spin2_T3_elastic_nu_1_4", 0.5, I_0 + 2.0 * I_K - (5.0 / 3.0) * I_U + I_ret),
        ("spin2_T3_elastic_nu_1_2", 0.5, I_0 + 2.0 * I_K - 3.0 * I_U + I_ret),
        ("spin2_T4_scalar_trap_exact", 0.5, I_0 + 2.0 * I_K + I_ret),
        ("spin1_vector_same_H0", 0.5, I_ret),
        ("spin1_vector_NR_fixed_freq", 0.0, I_ret),
        ("spin0a_tot_trace_T1_local_virial", 0.5, I_0 - 2.0 * I_K + 2.0 * I_U + I_ret),
        ("spin0a_tot_trace_T2a_string_U_on_particle", 0.5, I_0 - 2.0 * I_K - I_T2 + I_ret),
        ("spin0a_tot_trace_T2b_Hooke_U_on_spring", 0.5, -I_K - 1.5 * I_T2 + I_ret),
        ("spin0a_tot_trace_T3_elastic_nu_0", 0.5, I_0 - 2.0 * I_K + 1.0 * I_U + I_ret),
        ("spin0a_tot_trace_T3_elastic_nu_1_4", 0.5, I_0 - 2.0 * I_K + (5.0 / 3.0) * I_U + I_ret),
        ("spin0a_tot_trace_T3_elastic_nu_1_2", 0.5, I_0 - 2.0 * I_K + 3.0 * I_U + I_ret),
        ("spin0a_tot_trace_T4_scalar_trap_exact", 0.5, -I_0 + I_ret),
        ("spin0b_matter_trace_only", 0.5, I_0 - 2.0 * I_K + I_ret),
        ("spin0c_pure_m2_phi2", 0.5, -I_0 + I_ret),
    ]
    if dI0_es_tp is not None:
        specs.insert(10, ("spin1_vector_ES_trap_fixed_A", 3.0 / 16.0, I_ret + dI0_es_tp))
    if dI0_es_fn is not None:
        specs.insert(11, ("spin1_vector_ES_trap_fixed_fund", 3.0 / 16.0, I_ret + dI0_es_fn))
    out = {}
    for name, jac, I1 in specs:
        r1 = I1 / I_0
        dp = jac + r1
        out[name] = {
            "jacobian": jac,
            "I1": float(I1),
            "I1_over_I0": float(r1),
            "dPhi1_over_dPhi0": float(dp),
            "C_s": float(2.0 * dp),
        }
    return out


def independent_gl_check_T2(N_pts):
    """Independent composite Gauss-Legendre check of secular I_T2 (split at zeros)."""
    nodes, weights = np.polynomial.legendre.leggauss(N_pts)
    def gl_int(fn, u, v):
        mid = 0.5 * (u + v)
        half = 0.5 * (v - u)
        xs = mid + half * nodes
        return half * np.sum(weights * fn(xs))

    # aa: 2 * int_0^{pi/2} (|cos s| arsinh(|cot s|) + |sin s| arsinh(|tan s|)) ds = -2*pi
    # ab: split at s = pi/4, pi/2
    def g_ab(s):
        X = np.abs(np.cos(s))
        Y = np.abs(np.cos(s - 3.0 * np.pi / 4.0))
        return -(X * np.arcsinh(X / Y) + Y * np.arcsinh(Y / X))

    def g_aa(s):
        X = np.abs(np.cos(s))
        Y = np.abs(np.sin(s))
        return -(X * np.arcsinh(X / Y) + Y * np.arcsinh(Y / X))

    # Use tanh-sinh transformation u = tanh(pi/2 sinh t) -> here power sub x = t^2 removes log singularity at 0!
    def gl_pow(fn, a, b, side="left"):
        if side == "left":
            return gl_int(lambda t: 2.0 * t * fn(a + t**2), 0.0, np.sqrt(b - a))
        return gl_int(lambda t: 2.0 * t * fn(b - t**2), 0.0, np.sqrt(b - a))

    I_aa = 2.0 * (gl_pow(g_aa, 0.0, np.pi / 4.0, "left") + gl_pow(g_aa, np.pi / 4.0, np.pi / 2.0, "right"))
    I_ab = (gl_pow(g_ab, 0.0, np.pi / 4.0, "right")
            + gl_pow(g_ab, np.pi / 4.0, 3.0 * np.pi / 8.0, "left")
            + gl_pow(g_ab, 3.0 * np.pi / 8.0, np.pi / 2.0, "right")
            + gl_pow(g_ab, np.pi / 2.0, np.pi, "left"))
    return {"I_aa": float(I_aa), "I_ab": float(I_ab), "I_T2": float(2.0 * I_aa - 2.0 * I_ab)}


def lw_symmetric_check():
    """Exact time-symmetric Lienard-Wiechert double integral vs I_0 + eps*(I_ret + B_ret)."""
    def phi_sym(a, b, s_end, beta):
        def x1(s): return np.cos(s - a)
        def x2(s): return np.cos(s - b)
        def v1(s): return -np.sin(s - a)
        def v2(s): return -np.sin(s - b)

        def f12(s1):
            s2 = brentq(lambda s2: s1 - s2 - beta * np.hypot(x1(s1), x2(s2)),
                        0.0, s1, xtol=1e-15, rtol=1e-15)
            R = np.hypot(x1(s1), x2(s2))
            return 1.0 / (R * (1.0 + beta * x2(s2) * v2(s2) / R))

        def f21(s2):
            s1 = brentq(lambda s1: s2 - s1 - beta * np.hypot(x1(s1), x2(s2)),
                        0.0, s2, xtol=1e-15, rtol=1e-15)
            R = np.hypot(x1(s1), x2(s2))
            return 1.0 / (R * (1.0 + beta * x1(s1) * v1(s1) / R))

        if beta == 0.0:
            return quad(lambda s: 1.0 / np.hypot(x1(s), x2(s)), 0.0, s_end,
                        epsabs=1e-14, epsrel=1e-14, limit=400)[0]
        son1 = brentq(lambda s1: s1 - beta * np.hypot(x1(s1), x2(0.0)), 0.0, 0.5)
        son2 = brentq(lambda s2: s2 - beta * np.hypot(x1(0.0), x2(s2)), 0.0, 0.5)
        v12 = quad(f12, son1, s_end, epsabs=1e-14, epsrel=1e-14, limit=400)[0]
        v21 = quad(f21, son2, s_end, epsabs=1e-14, epsrel=1e-14, limit=400)[0]
        return 0.5 * (v12 + v21)

    def delta(s_end, beta):
        return sum((1.0 if j == k else -1.0) * phi_sym(a, b, s_end, beta)
                   for j, a in enumerate(PHI1_A) for k, b in enumerate(PHI2_A))

    s0, s1 = np.pi / 8.0, np.pi / 8.0 + np.pi
    d0_0, d1_0 = delta(s0, 0.0), delta(s1, 0.0)
    per_0 = d1_0 - d0_0
    I_ret_per = elliptic_secular()["I_ret"]
    I_ret_s0 = traj_integrals(PHI1_A, PHI2_A, 0.0, s0)["I_ret"]
    B_ret_s0 = sum(
        (1.0 if j == k else -1.0) * 0.25 * (
            (np.cos(s - a) * (-np.sin(s - a)) + np.cos(s - b) * (-np.sin(s - b)))
            / np.hypot(np.cos(s - a), np.cos(s - b))
        ) * ws
        for j, a in enumerate(PHI1_A) for k, b in enumerate(PHI2_A)
        for s, ws in ((s0, 1.0), (0.0, -1.0))
    )

    conv = []
    for beta in [0.04, 0.02, 0.01, 0.005, 0.002]:
        d0, d1 = delta(s0, beta), delta(s1, beta)
        per_c2 = ((d1 - d0) - per_0) / beta**2
        s0_c2 = (d0 - d0_0) / beta**2
        conv.append({
            "beta": beta,
            "per_coeff": float(per_c2),
            "per_err": float(per_c2 - I_ret_per),
            "s0_coeff": float(s0_c2),
            "s0_err_vs_Iret_plus_B": float(s0_c2 - (I_ret_s0 + B_ret_s0)),
        })
    return {"I_ret_per_exact": float(I_ret_per), "I_ret_s0": float(I_ret_s0),
            "B_ret_s0": float(B_ret_s0), "convergence": conv}


def gauge_invariance_check():
    """Verify exact q_mu T^{mu nu} = 0 and de Donder == TT/ADM at beta=0.2, n=2."""
    q = np.array([1.7, -0.9, 0.4])
    n = 2
    eta = np.diag([-1.0, 1.0, 1.0, 1.0])
    xi = np.array([1.3, -0.7, 2.1, -0.5])
    results = []
    for beta in [0.01, 0.05, 0.2]:
        E_f = np.sqrt(1.0 + beta**2)
        wt_f = 1.0 / E_f

        def Tf(qv, nn, ph, axis, with_trap):
            ts = np.linspace(0.0, 2.0 * np.pi, 512, endpoint=False)
            wt = np.exp(1j * nn * ts) / 512.0
            x = np.cos(ts - ph)
            v = -wt_f * np.sin(ts - ph)
            qa = qv[axis]
            ep = np.exp(-1j * qa * x)
            T = np.zeros((4, 4), dtype=complex)
            if with_trap:
                T[0, 0] = np.sum(wt * E_f * (ep + 1j * qa * x))
                d0a = np.sum(wt * E_f * beta * v * (ep - 1.0))
                T[0, axis + 1] = T[axis + 1, 0] = d0a
                f_str = -(beta**2 / E_f) * x * (ep - 1.0) / (-1j * qa)
                T[axis + 1, axis + 1] = np.sum(wt * (E_f * beta**2 * v**2 * ep + f_str))
            else:
                T[0, 0] = np.sum(wt * E_f * ep)
                d0a = np.sum(wt * E_f * beta * v * ep)
                T[0, axis + 1] = T[axis + 1, 0] = d0a
                T[axis + 1, axis + 1] = np.sum(wt * E_f * beta**2 * v**2 * ep)
            return T

        q4 = np.array([-n * beta * wt_f, q[0], q[1], q[2]])
        q2 = float(np.dot(q, q) - (n * beta * wt_f)**2)
        qm = float(np.linalg.norm(q))
        qh = q / qm
        P = np.eye(3) - np.outer(qh, qh)
        w = (n * beta * wt_f) / qm
        dh = np.outer(q4, xi) + np.outer(xi, q4)

        row = {"beta": beta}
        for tag, wt_flag in [("with_trap", True), ("no_trap", False)]:
            T1 = Tf(q, n, 0.0, 0, wt_flag)
            T1m = Tf(-q, -n, 0.0, 0, wt_flag)
            T2 = Tf(q, n, np.pi / 2.0, 1, wt_flag)
            M_dD = (np.sum((eta @ T1m @ eta) * T2) - 0.5 * np.trace(eta @ T1m) * np.trace(eta @ T2)) / q2
            T1_0iT = P @ T1m[0, 1:]
            T2_0iT = P @ T2[0, 1:]
            T1_ijT = P @ T1m[1:, 1:] @ P
            T2_ijT = P @ T2[1:, 1:] @ P
            T1_TT = T1_ijT - 0.5 * P * np.trace(T1_ijT)
            T2_TT = T2_ijT - 0.5 * P * np.trace(T2_ijT)
            M_TT = (0.5 * T1m[0, 0] * T2[0, 0] / qm**2
                    + 0.5 * (T1m[0, 0] * np.trace(T2[1:, 1:]) + np.trace(T1m[1:, 1:]) * T2[0, 0]) / qm**2
                    - 1.5 * w**2 * T1m[0, 0] * T2[0, 0] / qm**2
                    - 2.0 * np.dot(T1_0iT, T2_0iT) / qm**2
                    + np.sum(T1_TT * T2_TT) / q2)
            TT_only = np.sum(T1_TT * T2_TT) / q2
            row[tag] = {
                "q_dot_T1": float(np.linalg.norm(q4 @ T1)),
                "q_dot_T2": float(np.linalg.norm(q4 @ T2)),
                "abs_dD_minus_TT": float(abs(M_dD - M_TT)),
                "abs_gauge_shift": float(abs(np.sum(T2 * dh))),
                "M_dD_real": float(M_dD.real),
                "TT_only_real": float(TT_only.real),
            }
        results.append(row)
    return results


def sympy_trap_and_tt_checks():
    """Symbolic verification of T4-scalar conservation, trace identity, and TT kernel."""
    X, Y, Z, x1, A0, C = sp.symbols("X Y Z x1 A0 C", real=True)
    R = sp.sqrt((X - x1)**2 + Y**2 + Z**2)
    chi0 = A0 * X
    dchi = -C / (4 * sp.pi * R)
    g0 = [sp.diff(chi0, v) for v in (X, Y, Z)]
    gd = [sp.diff(dchi, v) for v in (X, Y, Z)]
    dot = sum(a * b for a, b in zip(g0, gd))
    dT = sp.Matrix(3, 3, lambda i, j: g0[i] * gd[j] + g0[j] * gd[i] - (1 if i == j else 0) * dot)
    dT00 = sp.simplify(dot)
    dTii = sp.simplify(dT.trace())
    div_dT = [sp.simplify(sum(sp.diff(dT[j, i], v) for j, v in enumerate((X, Y, Z)))) for i in range(3)]

    # Exact FT of Lambda_{xx,yy}(q_hat) / |q|^2
    rx, ry, rz = sp.symbols("rx ry rz", real=True)
    rv = [rx, ry, rz]
    rr = sp.sqrt(rx**2 + ry**2 + rz**2)
    r3 = rr**3 / (96 * sp.pi)

    def ft_q(exps):
        if len(exps) == 4:
            e = r3
            for idx in exps:
                e = sp.diff(e, rv[idx])
            return sp.simplify(e)
        if len(exps) == 2:
            e = -rr / (8 * sp.pi)
            for idx in exps:
                e = sp.diff(e, rv[idx])
            return sp.simplify(-e)
        return 1 / (4 * sp.pi * rr)

    Lam_xxyy = sp.simplify(-sp.Rational(1, 2) * ft_q([])
                           + sp.Rational(1, 2) * (ft_q([0, 0]) + ft_q([1, 1]))
                           + sp.Rational(1, 2) * ft_q([0, 0, 1, 1]))
    Lam_xxxx = sp.simplify(sp.Rational(1, 2) * ft_q([]) - ft_q([0, 0])
                           + sp.Rational(1, 2) * ft_q([0, 0, 0, 0]))
    Lam_xxzz = sp.simplify(-sp.Rational(1, 2) * ft_q([])
                           + sp.Rational(1, 2) * (ft_q([0, 0]) + ft_q([2, 2]))
                           + sp.Rational(1, 2) * ft_q([0, 0, 2, 2]))
    K_expr = sp.simplify((4 * sp.pi * rr * Lam_xxyy).subs(rz, 0))
    trace_check = sp.simplify(Lam_xxxx + Lam_xxyy + Lam_xxzz)

    # Radon-plane numerical check at (1.2, -0.7, 0)
    rxv, ryv = 1.2, -0.7
    rv_n = np.hypot(rxv, ryv)
    nx, ny = rxv / rv_n, ryv / rv_n
    psis = np.linspace(0.0, 2.0 * np.pi, 4096, endpoint=False)
    qx, qy = -ny * np.cos(psis), nx * np.cos(psis)
    radon = float(np.mean((qx * qy)**2 - 0.5 * (1.0 - qx**2) * (1.0 - qy**2)))
    analytic = float(3.0 * nx**2 * ny**2 / 16.0 - 0.25)

    # Evaluate secular O(eps^2) TT helicity-2 integrals
    I_0 = elliptic_secular()["I_0"]
    def ker(Xp, Yp):
        r2 = Xp**2 + Yp**2
        return (-0.5 + 0.375 * (Xp**2 * Yp**2) / r2**2) / np.sqrt(r2)

    I_TT_mat = 0.0
    I_TT_T1 = 0.0
    I_TT_ms = 0.0
    I_TT_ss = 0.0
    for j, a in enumerate(PHI1_A):
        for k, b in enumerate(PHI2_A):
            sgn = 1.0 if j == k else -1.0
            I_TT_mat += sgn * quad(
                lambda s: ker(np.cos(s - a), -np.cos(s - b)) * np.sin(s - a)**2 * np.sin(s - b)**2,
                0.0, np.pi, epsabs=1e-13, epsrel=1e-13, limit=400)[0]
            I_TT_T1 += sgn * quad(
                lambda s: ker(np.cos(s - a), -np.cos(s - b))
                * (np.sin(s - a)**2 - np.cos(s - a)**2)
                * (np.sin(s - b)**2 - np.cos(s - b)**2),
                0.0, np.pi, epsabs=1e-13, epsrel=1e-13, limit=400)[0]

            def g_ms(s):
                x1v, v1v = np.cos(s - a), -np.sin(s - a)
                x2v, v2v = np.cos(s - b), -np.sin(s - b)
                if abs(x1v) < 1e-13 or abs(x2v) < 1e-13:
                    return 0.0
                t1 = -v1v**2 * x2v**2 * quad(lambda v: ker(x1v, -v * x2v), 0.0, 1.0,
                                             epsabs=1e-11, epsrel=1e-10, limit=120)[0]
                t2 = -x1v**2 * v2v**2 * quad(lambda u: ker(u * x1v, -x2v), 0.0, 1.0,
                                             epsabs=1e-11, epsrel=1e-10, limit=120)[0]
                return t1 + t2

            I_TT_ms += sgn * quad(g_ms, 0.0, np.pi, epsabs=1e-9, epsrel=1e-8, limit=250)[0]

            def ss_int(s):
                Xp, Yp = abs(np.cos(s - a)), abs(np.cos(s - b))
                if Xp < 1e-14 or Yp < 1e-14:
                    return 0.0
                phi0 = np.arctan2(Yp, Xp)
                ang = lambda ph: -0.5 + 0.375 * (np.cos(ph)**2) * (np.sin(ph)**2)
                p1v = quad(lambda ph: ang(ph) * Xp / np.cos(ph), 0.0, phi0,
                           epsabs=1e-13, epsrel=1e-13)[0]
                p2v = quad(lambda ph: ang(ph) * Yp / np.sin(ph), phi0, np.pi / 2.0,
                           epsabs=1e-13, epsrel=1e-13)[0]
                return Xp * Yp * (p1v + p2v)

            I_TT_ss += sgn * quad(ss_int, 0.0, np.pi, epsabs=1e-11, epsrel=1e-10, limit=200)[0]

    I_TT_T2a = I_TT_mat + I_TT_ms + I_TT_ss
    return {
        "T4_scalar_dT00_plus_dTii": str(sp.simplify(dT00 + dTii)),
        "T4_scalar_div_dT_outside": [str(z) for z in div_dT],
        "TT_K_xxyy_z0": str(K_expr),
        "TT_trace_check": str(trace_check),
        "TT_radon_diff": float(abs(radon - analytic)),
        "I_TT_matter_over_I0": float(I_TT_mat / I_0),
        "I_TT_T1_over_I0": float(I_TT_T1 / I_0),
        "I_TT_T2a_over_I0": float(I_TT_T2a / I_0),
        "I_TT_matter": float(I_TT_mat),
        "I_TT_T1": float(I_TT_T1),
        "I_TT_T2a": float(I_TT_T2a),
    }


def hell_gaussian_validation():
    """Validate 1 - V = (Delta Phi)^2 / 8 (NOT Heller gamma!) via exact 2D Gaussian ODE."""
    def overlap_x2(A1, B1, C1, A2, B2, C2):
        al = -1j * (A1 - np.conj(A2))
        be = 1j * (B1 - np.conj(B2))
        ga = 1j * (C1 - np.conj(C2))
        return (1.0 / np.sqrt(np.pi * al)) * np.exp(be**2 / (4.0 * al) + ga)

    g0 = 1e-2
    rows = []
    for alpha in [10.0, 15.0, 25.0]:
        n = 4
        T = np.pi / 8.0 + n * np.pi
        x1c = np.sqrt(2.0) * alpha * np.cos(T)

        def solve_br(phi1, phi2):
            x10, p10 = np.sqrt(2.0) * alpha * np.cos(phi1), np.sqrt(2.0) * alpha * np.sin(phi1)
            x20, p20 = np.sqrt(2.0) * alpha * np.cos(phi2), np.sqrt(2.0) * alpha * np.sin(phi2)

            def rhs(t, y):
                x1v, p1v, x2v, p2v = y[:4].real
                Om = np.array([[y[5], y[6]], [y[6], y[7]]])
                r = np.hypot(x1v, x2v)
                Vx, Vy = g0 * x1v / r**3, g0 * x2v / r**3
                Vxx = g0 * (1.0 / r**3 - 3.0 * x1v**2 / r**5)
                Vyy = g0 * (1.0 / r**3 - 3.0 * x2v**2 / r**5)
                Vxy = -3.0 * g0 * x1v * x2v / r**5
                V2 = np.array([[1.0 + Vxx, Vxy], [Vxy, 1.0 + Vyy]])
                dOm = -2.0 * Om @ Om - 0.5 * V2
                L = 0.5 * (p1v**2 + p2v**2 - x1v**2 - x2v**2) + g0 / r
                dga = L + 1j * np.trace(Om)
                return np.array([p1v, -x1v - Vx, p2v, -x2v - Vy, dga,
                                 dOm[0, 0], dOm[0, 1], dOm[1, 1]], dtype=complex)

            y0 = np.array([x10, p10, x20, p20, 0.0, 0.5j, 0.0, 0.5j], dtype=complex)
            sol = solve_ivp(rhs, [0.0, T], y0, rtol=1e-12, atol=1e-14)
            y = sol.y[:, -1]
            x1v, p1v, x2v, p2v = y[:4].real
            ga = y[4]
            Om = np.array([[y[5], y[6]], [y[6], y[7]]])
            dx1 = x1c - x1v
            A = Om[1, 1]
            B = 2.0 * Om[0, 1] * dx1 + p2v - 2.0 * Om[1, 1] * x2v
            C = Om[0, 0] * dx1**2 - 2.0 * Om[0, 1] * dx1 * x2v + Om[1, 1] * x2v**2 + p1v * dx1 - p2v * x2v + ga
            return A, B, C

        br = {f"{j}{k}": solve_br(PHI1_A[j], PHI2_A[k]) for j in (0, 1) for k in (0, 1)}
        chi = sum(np.real(overlap_x2(*br[f"{j}{k1}"], *br[f"{j}{k2}"]))
                  for j in (0, 1) for k1 in (0, 1) for k2 in (0, 1))
        mu = sum(overlap_x2(*br[f"0{k1}"], *br[f"1{k2}"]) for k1 in (0, 1) for k2 in (0, 1))
        V_ex = float(2.0 * abs(mu) / chi)
        DL = (g0 / (np.sqrt(2.0) * alpha)) * traj_integrals(PHI1_A, PHI2_A, 0.0, T)["I_0"]
        dV_pred = float(DL**2 / 8.0)
        rows.append({"alpha": alpha, "n": n, "one_minus_V_exact": float(1.0 - V_ex),
                     "dV_pred": dV_pred, "ratio": float((1.0 - V_ex) / dV_pred)})

    # Also compare arXiv:2503.20855 Eq. (ds1NR) (clean AND literal with duplicated term) to I_0 over one period
    b1 = [np.pi / 2.0, 3.0 * np.pi / 4.0]
    b2 = [np.pi, 5.0 * np.pi / 4.0]
    def I_NR_2503(bx, by, dup=False):
        def inner(s1):
            def f(s2):
                val = (np.sin(2*bx+2*s1)*np.sin(bx+s2)**2 + 0.5*np.cos(2*bx+2*s1)*np.sin(2*bx+2*s2)
                       + np.sin(2*by+2*s1)*np.sin(by+s2)**2 + 0.5*np.cos(2*by+2*s1)*np.sin(2*by+2*s2))
                if dup:
                    val += 0.5*np.cos(2*by+2*s1)*np.sin(2*by+2*s2)
                return val * (np.sin(bx+s2)**2 + np.sin(by+s2)**2)**(-1.5)
            return quad(f, 0.0, s1, epsabs=1e-11, epsrel=1e-11, limit=200)[0] + (np.sin(bx+s1)**2 + np.sin(by+s1)**2)**(-0.5)
        return quad(inner, 0.0, np.pi, epsabs=1e-10, epsrel=1e-10, limit=200)[0]
    I_NR_val = sum((1.0 if j == k else -1.0) * I_NR_2503(a, b, False)
                   for j, a in enumerate(b1) for k, b in enumerate(b2))
    I_NR_dup = sum((1.0 if j == k else -1.0) * I_NR_2503(a, b, True)
                   for j, a in enumerate(b1) for k, b in enumerate(b2))
    I_0_per = elliptic_secular()["I_0"]
    return {"gaussian_ode": rows, "I_NR_2503_per_pi": float(I_NR_val),
            "I_NR_2503_over_I0": float(I_NR_val / I_0_per),
            "I_NR_2503_dup_per_pi": float(I_NR_dup),
            "I_NR_2503_dup_over_I0": float(I_NR_dup / I_0_per)}


def finite_crossings():
    """Evaluate C_s at exact crossings s_n for both Conv A and Conv B."""
    out = {"conv_A": [], "conv_B": []}
    for key, p1, p2, s0 in [("conv_A", PHI1_A, PHI2_A, np.pi / 8.0),
                            ("conv_B", PHI1_B, PHI2_B, 7.0 * np.pi / 8.0)]:
        for n in [0, 1, 2, 5, 10, 20]:
            t = traj_integrals(p1, p2, 0.0, s0 + n * np.pi, epsabs=1e-12, epsrel=1e-12, limit=400)
            mt = model_table(t["I_0"], t["I_K"], t["I_U"], t["I_ret"], t["I_T2"])
            out[key].append({
                "n": n, "s_n": float(s0 + n * np.pi), "I_0": float(t["I_0"]),
                "I_T2": float(t["I_T2"]),
                "C_static": mt["static_T00_only"]["C_s"],
                "C_s2_EIH": mt["spin2_matter_only_EIH"]["C_s"],
                "C_s2_T1": mt["spin2_T1_local_virial"]["C_s"],
                "C_s2_T2a": mt["spin2_T2a_string_U_on_particle"]["C_s"],
                "C_s2_T2b": mt["spin2_T2b_Hooke_string_U_on_spring"]["C_s"],
                "C_s1": mt["spin1_vector_same_H0"]["C_s"],
                "C_s0a_T1": mt["spin0a_tot_trace_T1_local_virial"]["C_s"],
                "C_s0a_T2a": mt["spin0a_tot_trace_T2a_string_U_on_particle"]["C_s"],
                "C_s0a_T4_scalar": mt["spin0a_tot_trace_T4_scalar_trap_exact"]["C_s"],
                "C_s0b_matter_trace": mt["spin0b_matter_trace_only"]["C_s"],
            })
    return out


def T3_elastic_check():
    """Verify exact Poisson-ratio dependence for 3D isotropic Navier-Cauchy elastic solid."""
    # Check sigma^i_i = ((1+nu)/(1-nu)) nabla^{-2}(div f) => int sigma^i_i / |x-x2| = -0.5*((1+nu)/(1-nu)) m w^2 x1^2 / r12.
    # For x1 = (a,0,0), x2 = (0,b,0), confirm via 1D radial-Legendre check that int (x-x1)/(4pi |x-x1|^3) * 1/|x-x2| = -a/(2 r12).
    a, b, r12 = 1.3, 0.9, np.hypot(1.3, 0.9)
    def inner(u):
        return quad(lambda mu: mu / np.sqrt(u**2 - 2*u*r12*mu + r12**2), -1.0, 1.0,
                    epsabs=1e-13, epsrel=1e-13)[0]
    i1 = quad(inner, 0.0, r12, epsabs=1e-12, epsrel=1e-12)[0]
    rows = []
    for umax in [50.0, 500.0, 5000.0]:
        i2 = quad(inner, r12, umax, epsabs=1e-12, epsrel=1e-12)[0]
        num = 0.5 * (-a / r12) * (i1 + i2)
        ex = -0.5 * a / r12
        rows.append({"umax": umax, "num": float(num), "exact": float(ex), "err": float(num - ex)})
    return rows


def main():
    ell = elliptic_secular()
    quad_per = traj_integrals(PHI1_A, PHI2_A, 0.0, np.pi)
    quad_per_B = traj_integrals(PHI1_B, PHI2_B, 0.0, np.pi)
    t2_gl_conv = {str(N): independent_gl_check_T2(N) for N in [16, 32, 64, 128, 256, 512]}
    I_T2_ref = quad_per["I_T2"]
    es_chk = spin1_es_trap_check(ell["I_0"], ell["I_ret"])

    secular_models = model_table(
        ell["I_0"], ell["I_K"], ell["I_U"], ell["I_ret"], I_T2_ref,
        dI0_es_tp=es_chk["dI0_anharm_fixed_A_over_I0"] * ell["I_0"],
        dI0_es_fn=es_chk["dI0_anharm_fixed_fund_over_I0"] * ell["I_0"],
    )
    lw = lw_symmetric_check()
    gauge = gauge_invariance_check()
    sym = sympy_trap_and_tt_checks()
    hell = hell_gaussian_validation()
    cross = finite_crossings()
    t3_chk = T3_elastic_check()

    # Physical benchmark (arXiv:2302.05463)
    G, hbar, c = 6.67430e-11, 1.054571817e-34, 2.99792458e8
    M, A, w = 1e-14, 1e-4, 1e5
    Phi_0 = G * M**2 / (hbar * w * A)
    eps = (w * A / c)**2
    alpha = np.sqrt(M * w * A**2 / (2.0 * hbar))
    bench = {
        "M_kg": M, "A_m": A, "omega_s_inv": w,
        "Phi_0": float(Phi_0), "eps": float(eps),
        "sqrt_eps": float(np.sqrt(eps)), "eps_3_2": float(eps**1.5),
        "alpha": float(alpha), "inv_alpha2": float(1.0 / alpha**2),
        "sqrt_eps_over_Phi0": float(np.sqrt(eps) / Phi_0),
        "eps_3_2_over_Phi0": float(eps**1.5 / Phi_0),
        "inv_alpha2_over_eps": float((1.0 / alpha**2) / eps),
        "dV0_after_1s": float(0.125 * (Phi_0 * (w / np.pi) * abs(ell["I_0"]))**2),
    }

    # Exact spin-splitting differences
    dC = {
        "spin2_minus_spin1_EIH_or_T4scalar": secular_models["spin2_matter_only_EIH"]["C_s"] - secular_models["spin1_vector_same_H0"]["C_s"],
        "spin2_minus_spin1_T1": secular_models["spin2_T1_local_virial"]["C_s"] - secular_models["spin1_vector_same_H0"]["C_s"],
        "spin2_minus_spin1_T2a": secular_models["spin2_T2a_string_U_on_particle"]["C_s"] - secular_models["spin1_vector_same_H0"]["C_s"],
        "spin2_minus_spin1_T2b": secular_models["spin2_T2b_Hooke_string_U_on_spring"]["C_s"] - secular_models["spin1_vector_same_H0"]["C_s"],
        "spin2_minus_spin0a_T1": secular_models["spin2_T1_local_virial"]["C_s"] - secular_models["spin0a_tot_trace_T1_local_virial"]["C_s"],
        "spin2_minus_spin0a_T2a_and_T2b": secular_models["spin2_T2a_string_U_on_particle"]["C_s"] - secular_models["spin0a_tot_trace_T2a_string_U_on_particle"]["C_s"],
        "spin2_minus_spin0a_T4scalar": secular_models["spin2_T4_scalar_trap_exact"]["C_s"] - secular_models["spin0a_tot_trace_T4_scalar_trap_exact"]["C_s"],
        "spin2_minus_spin0b": secular_models["spin2_matter_only_EIH"]["C_s"] - secular_models["spin0b_matter_trace_only"]["C_s"],
        "spin1_minus_spin0a_T1": secular_models["spin1_vector_same_H0"]["C_s"] - secular_models["spin0a_tot_trace_T1_local_virial"]["C_s"],
        "spin1_minus_spin0a_T4scalar": secular_models["spin1_vector_same_H0"]["C_s"] - secular_models["spin0a_tot_trace_T4_scalar_trap_exact"]["C_s"],
    }

    data = {
        "elliptic_secular": ell,
        "quad_per_A": quad_per,
        "quad_per_B": quad_per_B,
        "T2_GL_convergence": t2_gl_conv,
        "I_T2_ref_source": "split_quad_per_A",
        "spin1_es_trap_check": es_chk,
        "secular_models": secular_models,
        "spin_splittings_dC": dC,
        "lienard_wiechert_check": lw,
        "gauge_invariance_check": gauge,
        "sympy_and_TT_checks": sym,
        "heller_gaussian_validation": hell,
        "finite_crossings": cross,
        "T4_scalar_3d_dipole_convergence": t3_chk,
        "benchmark": bench,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(data, f, indent=2)

    print("=== SUMMARY ===")
    print(f"Elliptic vs quad max diff (I0,IU,IK,Iret): "
          f"{max(abs(ell[k]-quad_per[k]) for k in ('I_0','I_U','I_K','I_ret')):.2e}")
    print(f"Conv A vs Conv B max diff (I0,IU,IK,Iret,IT2): "
          f"{max(abs(quad_per[k]-quad_per_B[k]) for k in ('I_0','I_U','I_K','I_ret','I_T2')):.2e}")
    print(f"T2 GL(512) vs split quad: {abs(t2_gl_conv['512']['I_T2'] - I_T2_ref):.2e} "
          f"| GL(512) I_aa + 2pi = {t2_gl_conv['512']['I_aa'] + 2*np.pi:.2e}")
    print(f"Spin-1 ES trap: C_1(fixed A)={es_chk['C_1_ES_fixed_A']:+.8f} "
          f"(ODE beta=0.005: {es_chk['ode_check'][-1]['C_1_ES_fixed_turning_pt']:+.8f}), "
          f"C_1(fixed fund)={es_chk['C_1_ES_fixed_fund']:+.8f}")
    print(f"LW beta=0.002 per_err = {lw['convergence'][-1]['per_err']:+.2e}, "
          f"s0_err = {lw['convergence'][-1]['s0_err_vs_Iret_plus_B']:+.2e}")
    print(f"Gauge beta=0.2 with_trap: |dD-TT|={gauge[-1]['with_trap']['abs_dD_minus_TT']:.2e}, "
          f"|d_gauge|={gauge[-1]['with_trap']['abs_gauge_shift']:.2e}")
    print(f"Gauge beta=0.2 no_trap  : |dD-TT|={gauge[-1]['no_trap']['abs_dD_minus_TT']:.2e}, "
          f"|d_gauge|={gauge[-1]['no_trap']['abs_gauge_shift']:.2e}")
    print(f"Heller ODE alpha=25 ratio = {hell['gaussian_ode'][-1]['ratio']:.6f} | "
          f"2503.20855 I_NR/I_0 = {hell['I_NR_2503_over_I0']:.6f} (with dup: {hell['I_NR_2503_dup_over_I0']:.6f})")
    print(f"TT O(eps^2) / I0: matter={sym['I_TT_matter_over_I0']:+.8f}, "
          f"T1={sym['I_TT_T1_over_I0']:+.8f}, T2a={sym['I_TT_T2a_over_I0']:+.8f}")
    print("\nSecular C_s table:")
    for k, v in secular_models.items():
        print(f"  {k:44s}: I1/I0={v['I1_over_I0']:+10.7f}  C_s={v['C_s']:+11.7f}")
    print(f"\nSaved {OUT_JSON}")


if __name__ == "__main__":
    main()

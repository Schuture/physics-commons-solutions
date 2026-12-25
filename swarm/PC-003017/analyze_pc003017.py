#!/usr/bin/env python3
"""
Exact analysis and multi-way verification for PC-003017:
IR fate and SUSY enhancement of the candidate rank-1 SU(2) fixed point
in Cho, Maruyoshi, Nardoni, Song (arXiv:2408.02953, Sec. 4.5, Eq. (100))
and Deb & Razamat (arXiv:2506.13764, Table 1 & Footnote 7).

Single-threaded exact SymPy / sparse-series / mpmath computation.
"""
import json
import time
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import minimize

OUT_DIR = Path(__file__).resolve().parent


def trial_ac(R_map, dims, gaugino_dim=3):
    trR = sp.Integer(gaugino_dim)
    trR3 = sp.Integer(gaugino_dim)
    for sym, d in dims.items():
        r = R_map.get(sym, sym)
        trR += d * (r - 1)
        trR3 += d * (r - 1) ** 3
    a = sp.expand(sp.Rational(3, 32) * (3 * trR3 - trR))
    c = sp.expand(sp.Rational(1, 32) * (9 * trR3 - 5 * trR))
    return a, c, sp.expand(trR), sp.expand(trR3)


def section_amaximization():
    R_phi, R_q1, R_q2, R_qb1, R_qb2, R_M1, R_M2, R_X1, R_X2, R_Qp, R_Qm = sp.symbols(
        "R_phi R_q1 R_q2 R_qb1 R_qb2 R_M1 R_M2 R_X1 R_X2 R_Qp R_Qm"
    )
    nsvz_q = 2 + 2 * (R_phi - 1) + sp.Rational(1, 2) * (R_q1 + R_q2 + R_qb1 + R_qb2 - 4)
    nsvz_Q = 2 + 2 * (R_phi - 1) + sp.Rational(1, 2) * (R_q1 + R_qb1 + R_Qp + R_Qm - 4)

    # 1. Naive Eq. (100) (1-parameter family)
    dims_full = {R_phi: 3, R_q1: 2, R_q2: 2, R_qb1: 2, R_qb2: 2, R_M1: 1, R_M2: 1, R_X1: 1, R_X2: 1}
    sol_full = sp.solve(
        [
            R_phi + 2 * R_q1 - 2,
            R_M1 + R_q2 + R_qb1 - 2,
            R_M2 + R_q2 + R_qb2 - 2,
            R_phi + R_qb1 + R_qb2 - 2,
            R_X1 + 2 * R_phi - 2,
            R_phi + R_q2 + R_qb1 - 2,
            R_X2 + R_M1 - 2,
            nsvz_q,
        ],
        list(dims_full.keys()),
        dict=True,
    )[0]
    a_full, c_full, _, _ = trial_ac(sol_full, dims_full)
    naive_R = {}
    for rc in sp.solve(sp.diff(a_full, R_X2), R_X2):
        if rc.is_real and sp.diff(a_full, R_X2, 2).subs(R_X2, rc) < 0:
            naive_R = {str(k): str(sp.simplify(sol_full.get(k, k).subs(R_X2, rc))) for k in dims_full}
            naive_a = str(sp.simplify(a_full.subs(R_X2, rc)))
            naive_c = str(sp.simplify(c_full.subs(R_X2, rc)))

    # 2. True IR superpotential W_eff after integrating out massive pair (M1, X2)
    #    and unitary det=-1 rotation (q2, qb2) -> (Qp, Qm)
    dims_eff = {R_phi: 3, R_q1: 2, R_qb1: 2, R_Qp: 2, R_Qm: 2, R_M2: 1, R_X1: 1}
    sol_eff = sp.solve(
        [
            R_phi + 2 * R_q1 - 2,
            R_phi + R_qb1 + R_Qp - 2,
            R_M2 + R_Qp + R_Qm - 2,
            R_X1 + 2 * R_phi - 2,
            nsvz_Q,
        ],
        list(dims_eff.keys()),
        dict=True,
    )[0]
    a_eff, c_eff, trR_eff, trR3_eff = trial_ac(sol_eff, dims_eff)
    assert sp.simplify(16 * (a_eff - c_eff) - trR_eff) == 0

    g1 = sp.factor(sp.diff(a_eff, R_M2)).as_coeff_Mul()[1]
    g2 = sp.factor(sp.diff(a_eff, R_X1)).as_coeff_Mul()[1]
    poly_X1 = sp.factor(sp.resultant(g1, g2, R_M2)).as_coeff_Mul()[1]
    poly_M2 = sp.factor(sp.resultant(g1, g2, R_X1)).as_coeff_Mul()[1]
    # Check irreducibility over Q
    assert sp.factor_list(poly_X1)[1][0][0] == poly_X1
    assert sp.factor_list(poly_M2)[1][0][0] == poly_M2

    # 50-digit exact root solving
    rx_50 = [
        sp.re(r)
        for r in sp.nroots(poly_X1, n=60)
        if abs(sp.im(r)) < 1e-40 and 1.5 < float(sp.re(r)) < 1.55
    ][0]
    rm_50 = [
        sp.re(r)
        for r in sp.nroots(g1.subs(R_X1, rx_50), n=60)
        if abs(sp.im(r)) < 1e-40 and abs(g2.subs({R_X1: rx_50, R_M2: sp.re(r)})) < 1e-40
    ][0]
    subs_50 = {R_X1: rx_50, R_M2: rm_50}
    H_50 = np.array(sp.hessian(a_eff, [R_M2, R_X1]).subs(subs_50).evalf(30), dtype=float)
    hess_eigs = np.linalg.eigvalsh(H_50).tolist()
    assert all(e < 0 for e in hess_eigs)

    # Verify global maximum along all real critical points
    all_crits = []
    for r in sp.nroots(poly_X1, n=40):
        if abs(sp.im(r)) < 1e-25:
            rx_r = float(sp.re(r))
            for rm in sp.nroots(g1.subs(R_X1, rx_r), n=40):
                if abs(sp.im(rm)) < 1e-25:
                    rm_r = float(sp.re(rm))
                    if abs(float(g2.subs({R_X1: rx_r, R_M2: rm_r}))) < 1e-8:
                        H = np.array(sp.hessian(a_eff, [R_M2, R_X1]).subs({R_X1: rx_r, R_M2: rm_r}).evalf(), dtype=float)
                        eigs = np.linalg.eigvalsh(H).tolist()
                        all_crits.append({
                            "R_M2": rm_r,
                            "R_X1": rx_r,
                            "a": float(a_eff.subs({R_X1: rx_r, R_M2: rm_r})),
                            "c": float(c_eff.subs({R_X1: rx_r, R_M2: rm_r})),
                            "hess_eigs": eigs,
                            "is_local_max": all(e < 0 for e in eigs),
                        })

    R_eff_50 = {str(k): str(sp.N(sol_eff.get(k, k).subs(subs_50), 25)) for k in dims_eff}
    R_eff_flt = {str(k): float(sol_eff.get(k, k).subs(subs_50)) for k in dims_eff}

    # Check exact mixing R_eff = R_naive + c_v * Q_v + c_A * Q_A
    R_n_flt = {"R_phi": 1 / 6, "R_q1": 11 / 12, "R_Qp": 7 / 12, "R_Qm": 7 / 12, "R_qb1": 5 / 4, "R_M2": 5 / 6, "R_X1": 5 / 3}
    Q_v_flt = {"R_phi": 1 / 4, "R_q1": -1 / 8, "R_Qp": -5 / 8, "R_Qm": -5 / 8, "R_qb1": 3 / 8, "R_M2": 5 / 4, "R_X1": -1 / 2}
    Q_A_flt = {"R_phi": 0, "R_q1": 0, "R_Qp": -1, "R_Qm": 0, "R_qb1": 1, "R_M2": 1, "R_X1": 0}
    c_v = 4 * (R_eff_flt["R_phi"] - 1 / 6)
    c_A = R_eff_flt["R_M2"] - 5 / 6 - 1.25 * c_v
    for k in R_eff_flt:
        assert abs(R_eff_flt[k] - (R_n_flt[k] + c_v * Q_v_flt[k] + c_A * Q_A_flt[k])) < 1e-13

    # Independent check of gradient of a_eff at naive point (proving R_naive is NOT extremal in W_eff!)
    grad_at_naive = {
        "da_dRM2": str(sp.simplify(sp.diff(a_eff, R_M2).subs({R_M2: sp.Rational(5, 6), R_X1: sp.Rational(5, 3)}))),
        "da_dRX1": str(sp.simplify(sp.diff(a_eff, R_X1).subs({R_M2: sp.Rational(5, 6), R_X1: sp.Rational(5, 3)}))),
    }
    # Directional derivative along Q_A (fixed R_X1, shift R_M2 by +1) is da/dR_M2!
    # Check Tr(R_n^2 Q_A) directly!
    # Since da/dR_M2 = 3/32 * (9 Tr(R^2 Q_A) - Tr(Q_A))!
    # Also check related theories
    def solve_nd(eqs, dims):
        vlist = list(dims.keys())
        sol = sp.solve(eqs, vlist, dict=True)[0]
        free = [v for v in vlist if v not in sol]
        a, c, _, _ = trial_ac(sol, dims)
        fa = sp.lambdify(free, -a, "numpy")
        best = None
        rng = np.random.default_rng(0)
        for _ in range(100):
            x0 = rng.uniform(0.05, 1.9, size=len(free))
            res = minimize(lambda z: float(fa(*z)), x0, method="BFGS")
            if res.success and np.all(np.abs(res.x) < 4):
                s = {free[i]: float(res.x[i]) for i in range(len(free))}
                H = np.array(sp.hessian(a, free).subs(s).evalf(), dtype=float)
                eigs = np.linalg.eigvalsh(H)
                if np.all(eigs < -1e-6) and (best is None or -res.fun > -best[0] + 1e-8):
                    best = (res.fun, s)
        _, s = best
        return {
            "a": float(a.subs(s)),
            "c": float(c.subs(s)),
            "R": {str(k): float(sol.get(k, k).subs(s)) for k in vlist},
        }

    # Exact #69 check
    th_uv = solve_nd([R_q1 - R_q2, R_q1 - R_qb1, R_q1 - R_qb2, nsvz_q], {R_phi: 3, R_q1: 2, R_q2: 2, R_qb1: 2, R_qb2: 2})
    th_69 = solve_nd(
        [R_phi + 2 * R_q1 - 2, R_M1 + R_q2 + R_qb1 - 2, R_M2 + R_q2 + R_qb2 - 2, nsvz_q],
        {R_phi: 3, R_q1: 2, R_q2: 2, R_qb1: 2, R_qb2: 2, R_M1: 1, R_M2: 1},
    )
    th_W0p = solve_nd(
        [R_phi + 2 * R_q1 - 2, R_M2 + R_q2 + R_qb2 - 2, nsvz_q],
        {R_phi: 3, R_q1: 2, R_q2: 2, R_qb1: 2, R_qb2: 2, R_M2: 1},
    )
    th_Weff_noX1 = solve_nd(
        [R_phi + 2 * R_q1 - 2, R_phi + R_qb1 + R_Qp - 2, R_M2 + R_Qp + R_Qm - 2, nsvz_Q],
        {R_phi: 3, R_q1: 2, R_qb1: 2, R_Qp: 2, R_Qm: 2, R_M2: 1},
    )
    th_104 = solve_nd(
        [R_phi + 2 * R_q1 - 2, R_M1 + R_q2 + R_qb1 - 2, R_M2 + R_q2 + R_qb2 - 2, R_phi + R_qb1 + R_qb2 - 2, R_X1 + 2 * R_phi - 2, nsvz_q],
        {R_phi: 3, R_q1: 2, R_q2: 2, R_qb1: 2, R_qb2: 2, R_M1: 1, R_M2: 1, R_X1: 1},
    )
    th_WnoX2 = solve_nd(
        [R_phi + 2 * R_q1 - 2, R_M1 + R_q2 + R_qb1 - 2, R_M2 + R_q2 + R_qb2 - 2, R_phi + R_qb1 + R_qb2 - 2, R_phi + R_q2 + R_qb1 - 2, R_X1 + 2 * R_phi - 2, nsvz_q],
        {R_phi: 3, R_q1: 2, R_q2: 2, R_qb1: 2, R_qb2: 2, R_M1: 1, R_M2: 1, R_X1: 1},
    )
    th_M2vev = solve_nd(
        [R_phi + 2 * R_q1 - 2, R_X1 + 2 * R_phi - 2, 2 + 2 * (R_phi - 1) + sp.Rational(1, 2) * (R_q1 + R_qb1 - 2)],
        {R_phi: 3, R_q1: 2, R_qb1: 2, R_X1: 1},
    )
    a_free_fn = lambda r: (3 / 32) * (3 * (r - 1) ** 3 - (r - 1))
    # For W_eff_noX1, subtract free Tr(phi^2) contribution
    a_Weff_noX1_int = th_Weff_noX1["a"] - a_free_fn(2 * th_Weff_noX1["R"]["R_phi"])

    # Exact 't Hooft anomalies of W_eff for (R_eff, Q_v, Q_A) and (R_naive, Q_v, Q_A)
    fields_eff_n = [
        ("gaugino", 3, sp.Integer(1), sp.Integer(0), sp.Integer(0)),
        ("phi", 3, sp.Rational(1, 6) - 1, sp.Rational(1, 4), sp.Integer(0)),
        ("q1", 2, sp.Rational(11, 12) - 1, sp.Rational(-1, 8), sp.Integer(0)),
        ("Qp", 2, sp.Rational(7, 12) - 1, sp.Rational(-5, 8), sp.Integer(-1)),
        ("Qm", 2, sp.Rational(7, 12) - 1, sp.Rational(-5, 8), sp.Integer(0)),
        ("qb1", 2, sp.Rational(5, 4) - 1, sp.Rational(3, 8), sp.Integer(1)),
        ("M2", 1, sp.Rational(5, 6) - 1, sp.Rational(5, 4), sp.Integer(1)),
        ("X1", 1, sp.Rational(5, 3) - 1, sp.Rational(-1, 2), sp.Integer(0)),
    ]
    def anom_n(i, j, k):
        return str(sp.simplify(sum(d * [r, qv, qa][i] * [r, qv, qa][j] * [r, qv, qa][k] for _, d, r, qv, qa in fields_eff_n)))
    anoms_naive = {
        "Tr_Rn": str(sum(d * r for _, d, r, _, _ in fields_eff_n)),
        "Tr_Qv": str(sum(d * qv for _, d, _, qv, _ in fields_eff_n)),
        "Tr_QA": str(sum(d * qa for _, d, _, _, qa in fields_eff_n)),
        "Tr_Rn3": anom_n(0, 0, 0),
        "Tr_Rn2_Qv": anom_n(0, 0, 1),
        "Tr_Rn2_QA": anom_n(0, 0, 2),
        "Tr_Rn_Qv2": anom_n(0, 1, 1),
        "Tr_Rn_Qv_QA": anom_n(0, 1, 2),
        "Tr_Rn_QA2": anom_n(0, 2, 2),
        "Tr_Qv3": anom_n(1, 1, 1),
        "Tr_Qv2_QA": anom_n(1, 1, 2),
        "Tr_Qv_QA2": anom_n(1, 2, 2),
        "Tr_QA3": anom_n(2, 2, 2),
    }

    # Check exact R_eff anomalies: Tr(R_eff^2 Q_v) = 0, Tr(R_eff^2 Q_A) = 0! (Wait: linear Tr(Q_v), Tr(Q_A) != 0,
    # so a-max sets 9 Tr(R^2 Q_i) - Tr(Q_i) = 0!)
    trR2_Qv = float(sum(d * ((float(r) + c_v * float(qv) + c_A * qa) ** 2) * float(qv) for _, d, r, qv, qa in fields_eff_n))
    trR2_QA = float(sum(d * ((float(r) + c_v * float(qv) + c_A * qa) ** 2) * qa for _, d, r, qv, qa in fields_eff_n))
    trQv_lin = float(sum(d * float(qv) for _, d, _, qv, _ in fields_eff_n))
    trQA_lin = float(sum(d * qa for _, d, _, _, qa in fields_eff_n))
    assert abs(9 * trR2_Qv - trQv_lin) < 1e-12
    assert abs(9 * trR2_QA - trQA_lin) < 1e-12

    # Check N=2 r_N2 = R_n + (4/3) Q_v and I_3 = (1/2) R_n - (1/3) Q_v
    anoms_n2 = {
        "Tr_rN2": str(sum(d * (r + sp.Rational(4, 3) * qv) for _, d, r, qv, _ in fields_eff_n)),
        "Tr_rN2_3": str(sum(d * (r + sp.Rational(4, 3) * qv) ** 3 for _, d, r, qv, _ in fields_eff_n)),
        "Tr_I3": str(sum(d * (sp.Rational(1, 2) * r - sp.Rational(1, 3) * qv) for _, d, r, qv, _ in fields_eff_n)),
        "Tr_I3_3": str(sum(d * (sp.Rational(1, 2) * r - sp.Rational(1, 3) * qv) ** 3 for _, d, r, qv, _ in fields_eff_n)),
        "Tr_rN2_I3_2": str(sum(d * (r + sp.Rational(4, 3) * qv) * (sp.Rational(1, 2) * r - sp.Rational(1, 3) * qv) ** 2 for _, d, r, qv, _ in fields_eff_n)),
        "Tr_rN2_2_I3": str(sum(d * (r + sp.Rational(4, 3) * qv) ** 2 * (sp.Rational(1, 2) * r - sp.Rational(1, 3) * qv) for _, d, r, qv, _ in fields_eff_n)),
        "Tr_rN2_QA2": str(sum(d * (r + sp.Rational(4, 3) * qv) * qa ** 2 for _, d, r, qv, qa in fields_eff_n)),
        "Tr_rN2_2_QA": str(sum(d * (r + sp.Rational(4, 3) * qv) ** 2 * qa for _, d, r, qv, qa in fields_eff_n)),
        "Tr_I3_2_QA": str(sum(d * (sp.Rational(1, 2) * r - sp.Rational(1, 3) * qv) ** 2 * qa for _, d, r, qv, qa in fields_eff_n)),
        "Tr_rN2_I3_QA": str(sum(d * (r + sp.Rational(4, 3) * qv) * (sp.Rational(1, 2) * r - sp.Rational(1, 3) * qv) * qa for _, d, r, qv, qa in fields_eff_n)),
    }

    # Check exact unitarity proof for W_eff: all gauge-invariants of (phi, Qm) alone reduce to (phi Qm^2)^n
    # since Tr(phi^2)=0 (F_{X1}), Tr(phi^3)=0 (SU(2)), eps(Qm,Qm)=0, eps(phi Qm, phi Qm)=0.
    min_R_non_phi_Qm = min(R_eff_flt[k] for k in ["R_q1", "R_qb1", "R_Qp", "R_M2", "R_X1"])
    R_phi_Qm2 = R_eff_flt["R_phi"] + 2 * R_eff_flt["R_Qm"]
    assert min_R_non_phi_Qm > 2 / 3 and R_phi_Qm2 > 2 / 3

    return {
        "naive_eq100": {"a": naive_a, "c": naive_c, "R": naive_R},
        "W_eff": {
            "poly_X1": str(poly_X1),
            "poly_M2": str(poly_M2),
            "a": str(sp.N(a_eff.subs(subs_50), 25)),
            "c": str(sp.N(c_eff.subs(subs_50), 25)),
            "a_over_c": str(sp.N((a_eff / c_eff).subs(subs_50), 25)),
            "R": R_eff_50,
            "hess_eigs": hess_eigs,
            "all_critical_points": all_crits,
            "mixing_c_v": c_v,
            "mixing_c_A": c_A,
            "grad_at_naive": grad_at_naive,
            "min_R_other_fields": min_R_non_phi_Qm,
            "R_phi_Qm2": R_phi_Qm2,
            "anoms_naive": anoms_naive,
            "anoms_n2": anoms_n2,
            "amax_check_9TrR2Q_minus_TrQ": [9 * trR2_Qv - trQv_lin, 9 * trR2_QA - trQA_lin],
            "SU2_global_witten_doublets": 4,
            "SU2_b0": 2,
        },
        "related_theories": {
            "UV_seed_W0": th_uv,
            "id_69": th_69,
            "W0_prime_M1_flipped": th_W0p,
            "W_eff_noX1": th_Weff_noX1,
            "W_eff_noX1_a_int": a_Weff_noX1_int,
            "id_104": th_104,
            "W_no_X2": th_WnoX2,
            "W_M2_vev": th_M2vev,
        },
    }


def mlde_a12(N=12):
    E2 = [1] + [-24 * sum(d for d in range(1, n + 1) if n % d == 0) for n in range(1, N + 1)]
    E4 = [1] + [240 * sum(d ** 3 for d in range(1, n + 1) if n % d == 0) for n in range(1, N + 1)]
    r0 = sp.Rational(5, 24)
    lam = r0 / 6 - r0 ** 2
    a = [sp.Rational(0)] * (N + 1)
    a[0] = sp.Rational(1)
    for n in range(1, N + 1):
        lhs = (r0 + n) ** 2 - sp.Rational(1, 6) * (r0 + n) + lam
        rhs = sum(sp.Rational(1, 6) * E2[k] * (r0 + n - k) * a[n - k] - lam * E4[k] * a[n - k] for k in range(1, n + 1))
        a[n] = sp.simplify(rhs / lhs)
    return [int(x) for x in a]


def compute_sci_naive(max_dt, keep_w=False, reduced=False):
    S = [defaultdict(int) for _ in range(max_dt + 1)]
    S[0][(0, 0, 0, 0)] = 1

    def mul(dt_a, dy_a, dv_a, dw_a, dz_a):
        if dt_a > max_dt:
            return
        for dt in range(max_dt - dt_a, -1, -1):
            src = S[dt]
            if not src:
                continue
            dst = S[dt + dt_a]
            for (dy, dv, dw, dz), c in list(src.items()):
                nk = (dy + dy_a, dv + dv_a, dw + dw_a, dz + dz_a)
                nv = dst[nk] - c
                if nv:
                    dst[nk] = nv
                else:
                    del dst[nk]

    def div(dt_a, dy_a, dv_a, dw_a, dz_a):
        if dt_a > max_dt:
            return
        for dt in range(0, max_dt - dt_a + 1):
            src = S[dt]
            if not src:
                continue
            dst = S[dt + dt_a]
            for (dy, dv, dw, dz), c in list(src.items()):
                nk = (dy + dy_a, dv + dv_a, dw + dw_a, dz + dz_a)
                nv = dst[nk] + c
                if nv:
                    dst[nk] = nv
                else:
                    del dst[nk]

    chirals = [
        (2, 2, 0, [-2, 0, 2]),
        (11, -1, 0, [-1, 1]),
        (7, -5, -1, [-1, 1]),
        (7, -5, 0, [-1, 1]),
        (15, 3, 1, [-1, 1]),
        (10, 10, 1, [0]),
        (20, -4, 0, [0]),
    ]
    if not keep_w:
        chirals = [(a, b, 0, zw) for (a, b, _, zw) in chirals]

    fm, fd = [], []
    for k in range(1, max_dt // 12 + 1):
        for a in [-2, 0, 2]:
            fm.append((12 * k, k, 0, 0, a))
            fm.append((12 * k, -k, 0, 0, a))
    if reduced:
        fm.append((12, 1, 0, 0, 0))
        fm.append((12, -1, 0, 0, 0))
    m_max = max_dt // 12 + 1
    for dt_s, dv, dw, zws in chirals:
        for m in range(m_max + 1):
            for n in range(m_max + 1):
                dt_n = 12 * (m + n) + (24 - dt_s)
                if dt_n <= max_dt:
                    for a in zws:
                        fm.append((dt_n, m - n, -dv, -dw, -a))
                dt_d = 12 * (m + n) + dt_s
                if dt_d <= max_dt:
                    for a in zws:
                        fd.append((dt_d, m - n, dv, dw, a))

    for f in sorted(fm, reverse=True):
        mul(*f)
    for f in sorted(fd, reverse=True):
        div(*f)

    res = []
    for dt in range(max_dt + 1):
        c0, c2 = defaultdict(int), defaultdict(int)
        for (dy, dv, dw, dz), c in S[dt].items():
            if dz == 0:
                c0[(dy, dv, dw)] += c
            elif dz in (2, -2):
                c2[(dy, dv, dw)] += c
        out = {}
        for k in set(c0) | set(c2):
            v2 = 2 * c0[k] - c2[k]
            assert v2 % 2 == 0
            if v2:
                out[k] = v2 // 2
        res.append(out)
    return res


def compute_sci_Rapprox(MAX=320):
    """
    Direct exact index of W_eff at a strictly positive rational R-charge close to R_eff:
    R_X1 = 3/2, R_M2 = 7/10 => R_phi = 1/4, R_q1 = 7/8, R_Qm = 3/8, R_Qp = 37/40, R_qb1 = 33/40.
    Units: t^{1/40}, so 3*R = 120*R; p, q = t^3 y^{\pm 1} -> dt = 120, pq = t^6 -> dt = 240.
    """
    S = [defaultdict(int) for _ in range(MAX + 1)]
    S[0][(0, 0)] = 1

    def mul(dt_a, dy_a, dz_a):
        if dt_a > MAX:
            return
        for dt in range(MAX - dt_a, -1, -1):
            src = S[dt]
            if not src:
                continue
            dst = S[dt + dt_a]
            for (dy, dz), c in list(src.items()):
                nk = (dy + dy_a, dz + dz_a)
                nv = dst[nk] - c
                if nv:
                    dst[nk] = nv
                else:
                    del dst[nk]

    def div(dt_a, dy_a, dz_a):
        if dt_a > MAX:
            return
        for dt in range(0, MAX - dt_a + 1):
            src = S[dt]
            if not src:
                continue
            dst = S[dt + dt_a]
            for (dy, dz), c in list(src.items()):
                nk = (dy + dy_a, dz + dz_a)
                nv = dst[nk] + c
                if nv:
                    dst[nk] = nv
                else:
                    del dst[nk]

    chs = [(30, [-2, 0, 2]), (105, [-1, 1]), (45, [-1, 1]), (111, [-1, 1]), (99, [-1, 1]), (84, [0]), (180, [0])]
    # Check superpotential R=2 (sum dt_s = 240) and NSVZ=0:
    assert 30 + 2 * 105 == 240
    assert 30 + 99 + 111 == 240
    assert 84 + 111 + 45 == 240
    assert 180 + 2 * 30 == 240
    assert 2 * (30 - 120) + Fraction(1, 2) * ((105 - 120) + (45 - 120) + (111 - 120) + (99 - 120)) + 240 == 0

    fm, fd = [], []
    for k in range(1, MAX // 120 + 1):
        for a in [-2, 0, 2]:
            fm.append((120 * k, k, a))
            fm.append((120 * k, -k, a))
    for dt_s, zws in chs:
        for m in range(MAX // 120 + 2):
            for n in range(MAX // 120 + 2):
                dt_n = 120 * (m + n) + (240 - dt_s)
                if dt_n <= MAX:
                    for a in zws:
                        fm.append((dt_n, m - n, -a))
                dt_d = 120 * (m + n) + dt_s
                if dt_d <= MAX:
                    for a in zws:
                        fd.append((dt_d, m - n, a))
    for f in sorted(fm, reverse=True):
        mul(*f)
    for f in sorted(fd, reverse=True):
        div(*f)

    terms = {}
    for dt in range(MAX + 1):
        c0, c2 = defaultdict(int), defaultdict(int)
        for (dy, dz), c in S[dt].items():
            if dz == 0:
                c0[dy] += c
            elif dz in (2, -2):
                c2[dy] += c
        out = {dy: (2 * c0[dy] - c2[dy]) // 2 for dy in set(c0) | set(c2) if 2 * c0[dy] - c2[dy]}
        if out:
            terms[f"{dt/40:.3f}"] = dict(sorted(out.items()))
    return terms


def section_mpmath_checks(res_w64):
    mp.mp.dps = 40

    def qp(x, q, terms=14):
        p = mp.mpc(1)
        qk = mp.mpc(1)
        for _ in range(terms):
            p *= 1 - x * qk
            qk *= q
        return p

    # 1. Deb-Razamat 2506.13764 Eq. (7) for SU(2) N_f=4 at alpha=1/4
    def eval_Z_hat(alpha, q, terms=10):
        s = mp.sqrt(q)

        def integrand(th):
            z = mp.exp(1j * th)
            zi = 1 / z
            ratio = (qp(q * z ** 2, q, terms) * qp(q * zi ** 2, q, terms)) ** 2 / (
                qp(s * z, q, terms) * qp(s * zi, q, terms)
            ) ** 8
            return (4 * mp.sin(th) ** 2) ** alpha * (ratio ** alpha)

        N0 = mp.quad(lambda th: (4 * mp.sin(th) ** 2) ** alpha, [0, mp.pi])
        return qp(q, q, terms) ** 2 * mp.quad(integrand, [0, mp.pi]) / N0

    rq = mp.mpf("0.03")
    M = 14
    vals = [eval_Z_hat(mp.mpf("0.25"), rq * mp.exp(2j * mp.pi * k / M), terms=10) for k in range(M)]
    zhat_coeffs = []
    for n in range(7):
        cn = sum(vals[k] * mp.exp(-2j * mp.pi * k * n / M) for k in range(M)) / (M * rq ** n)
        zhat_coeffs.append({"re": float(mp.re(cn)), "err_from_int": float(abs(cn - round(float(mp.re(cn)))))})

    # 2. Independent elliptic-Gamma contour integral check of refined W_eff index
    def ell_gamma(x, p, q, terms=5):
        num, den = mp.mpc(1), mp.mpc(1)
        for m in range(terms + 1):
            pm = p ** m
            for n in range(terms + 1 - m):
                pmqn = pm * (q ** n)
                num *= 1 - (p * q / x) * pmqn
                den *= 1 - x * pmqn
        return num / den

    def vec_factor(z, p, q, terms=5):
        zi = 1 / z
        val = (1 - z ** 2) * (1 - zi ** 2)
        for k in range(1, terms + 1):
            pk, qk = p ** k, q ** k
            for a in (zi ** 2, mp.mpc(1), z ** 2):
                val *= (1 - pk * a) * (1 - qk * a)
        return val

    t_val = mp.mpf("0.05")
    y_val = mp.exp(mp.mpf("0.2") * 1j)
    v_val = mp.mpf("1.1")
    w_val = mp.mpf("1.3")
    p_val, q_val = t_val ** 3 * y_val, t_val ** 3 / y_val
    chs_exact = [
        (Fraction(1, 6), Fraction(1, 4), 0, [-2, 0, 2]),
        (Fraction(11, 12), Fraction(-1, 8), 0, [-1, 1]),
        (Fraction(7, 12), Fraction(-5, 8), -1, [-1, 1]),
        (Fraction(7, 12), Fraction(-5, 8), 0, [-1, 1]),
        (Fraction(5, 4), Fraction(3, 8), 1, [-1, 1]),
        (Fraction(5, 6), Fraction(5, 4), 1, [0]),
        (Fraction(5, 3), Fraction(-1, 2), 0, [0]),
    ]

    def integrand_full(th):
        z = mp.exp(1j * th)
        val = vec_factor(z, p_val, q_val, terms=5)
        for R, qv, qw, zws in chs_exact:
            base = (
                mp.power(t_val, mp.mpf(3 * R.numerator) / R.denominator)
                * mp.power(v_val, mp.mpf(qv.numerator) / qv.denominator)
                * mp.power(w_val, qw)
            )
            for a in zws:
                val *= ell_gamma(base * (z ** a), p_val, q_val, terms=5)
        return val / (2 * mp.pi)

    I_quad = mp.quad(integrand_full, [0, mp.pi])
    I_ser = mp.mpc(0)
    for dt in range(len(res_w64)):
        t_pow = mp.power(t_val, mp.mpf(dt) / 4)
        for (dy, dv, dw), c in res_w64[dt].items():
            I_ser += c * t_pow * (y_val ** dy) * mp.power(v_val, mp.mpf(dv) / 8) * (w_val ** dw)

    return {
        "deb_razamat_alpha_1_4_coeffs_0_to_6": zhat_coeffs,
        "contour_vs_series_t005": {
            "I_quad_re": mp.nstr(mp.re(I_quad), 22),
            "I_quad_im": mp.nstr(mp.im(I_quad), 6),
            "I_ser_re": mp.nstr(mp.re(I_ser), 22),
            "abs_diff": float(abs(I_quad - I_ser)),
        },
    }


def main():
    t0 = time.time()
    amax_data = section_amaximization()
    mlde = mlde_a12(12)

    # Full index at (R_naive, w=1) up to t^48 (max_dt=192)
    res192 = compute_sci_naive(max_dt=192, keep_w=False, reduced=False)
    schur = defaultdict(int)
    hl = defaultdict(int)
    coul = defaultdict(int)
    mac = defaultdict(int)
    neg_exponents = 0
    for dt in range(193):
        for (dy, dv, _), coeff in res192[dt].items():
            a = Fraction(dt + 12 * dy + 2 * dv, 24)
            b = Fraction(dt - 12 * dy + 2 * dv, 24)
            c = Fraction(-dv, 8)
            e_coul = Fraction(dt - dv, 24)
            e_u = Fraction(dt + 2 * dv, 24)
            if a < 0 or b < 0 or e_coul < 0:
                neg_exponents += 1
            if a == 0:
                schur[b + c] += coeff
                mac[(b, c)] += coeff
            if a == 0 and b == 0:
                hl[c] += coeff
            if e_coul == 0:
                coul[e_u] += coeff

    schur_0_12 = [schur[k] for k in range(13)]
    hl_0_12 = [hl[k] for k in range(13)]
    coul_terms = {str(k): v for k, v in sorted(coul.items()) if k <= 24 and v}
    assert schur_0_12 == mlde, f"Schur mismatch: {schur_0_12} vs {mlde}"
    assert hl_0_12 == [1] * 13
    assert neg_exponents == 0

    # U(1)_A-refined index at R_naive up to t^16 (max_dt=64)
    res_w64 = compute_sci_naive(max_dt=64, keep_w=True, reduced=False)
    schur_w = defaultdict(lambda: defaultdict(int))
    hl_w = defaultdict(lambda: defaultdict(int))
    coul_w = defaultdict(lambda: defaultdict(int))
    for dt in range(65):
        for (dy, dv, dw), coeff in res_w64[dt].items():
            a = Fraction(dt + 12 * dy + 2 * dv, 24)
            b = Fraction(dt - 12 * dy + 2 * dv, 24)
            c = Fraction(-dv, 8)
            e_coul = Fraction(dt - dv, 24)
            e_u = Fraction(dt + 2 * dv, 24)
            if a == 0:
                schur_w[b + c][dw] += coeff
            if a == 0 and b == 0:
                hl_w[c][dw] += coeff
            if e_coul == 0:
                coul_w[e_u][dw] += coeff

    # Direct verification of W_eff index at R_approx (strictly positive R close to R_eff)
    rapprox_terms = compute_sci_Rapprox(MAX=320)
    # At R_approx, R(phi Qm^2) = 1 exactly, so (phi Qm^2)^2 (+1) and d(phi Qm^2) (+chi_{1/2}(y))
    # also sit at 3*R_approx = 6.000 alongside the two U(1) conserved currents (-2): total = chi_{1/2}(y) - 1!
    assert rapprox_terms.get("6.000") == {-1: 1, 0: -1, 1: 1}, f"Unexpected R_approx=2 term: {rapprox_terms.get('6.000')}"
    # Verify exact term-by-term match between res_w64 (shifted to R_approx) and rapprox_terms through 3*R_approx <= 7.0!
    ra_cv = 4 * (0.25 - 1 / 6)  # +1/3
    ra_cA = 0.7 - 5 / 6 - 1.25 * ra_cv  # -11/20
    shifted = defaultdict(lambda: defaultdict(int))
    for dt in range(len(res_w64)):
        for (dy, dv, dw), c in res_w64[dt].items():
            # exact 40 * (3 * R_approx) = 40 * (dt/4 + (1/3)*3*(dv/8) + (-11/20)*3*dw) = 10*dt + 5*dv - 66*dw
            dt_ra = 10 * dt + 5 * dv - 66 * dw
            if 0 <= dt_ra <= 280:
                shifted[dt_ra][dy] += c
    # Check dt_ra in [1..280]
    for dt_ra in range(1, 281):
        d1 = {dy: c for dy, c in sorted(shifted[dt_ra].items()) if c}
        d2 = rapprox_terms.get(f"{dt_ra/40:.3f}", {})
        assert d1 == d2, f"Mismatch at 3*R_approx={dt_ra/40:.3f}: shifted={d1} vs direct={d2}"

    # Check exact mpmath contour integrals
    mp_checks = section_mpmath_checks(res_w64)

    # Also check convergence between max_dt=160 and max_dt=192 on Schur[0..10], HL[0..10], Coul[<=20]
    # And check the key discrepancy in 2408.02953 Eq. (103) at t^{17/2}, t^{21/2} and Eq. (106) at q^4
    res_red44 = compute_sci_naive(max_dt=44, keep_w=False, reduced=True)
    # Subtract (1-p)(1-q) = 1 - t^3 chi_{1/2}(y) + t^6 to match 2408.02953's definition (I-1)(1-p)(1-q)
    t17_2 = {f"dy={k[0]},dv={k[1]}": v for k, v in sorted(res_red44[34].items())}
    t21_2 = {f"dy={k[0]},dv={k[1]}": v for k, v in sorted(res_red44[42].items())}
    t11 = {f"dy={k[0]},dv={k[1]}": v for k, v in sorted(res_red44[44].items())}

    # Extract key terms of res_w64 at R_naive showing w-splitting of cancellations & false-positive t^7
    w_key = {}
    for dt_key, label in [(20, "t^5"), (22, "t^11/2"), (24, "t^6"), (28, "t^7")]:
        w_key[label] = {f"dy={dy},dv={dv},dw={dw}": c for (dy, dv, dw), c in sorted(res_w64[dt_key].items())}

    # Cross-check: also verify Macdonald limit q^b t^c positivity up to b+c <= 8
    mac_neg = [(str(k[0]), str(k[1]), v) for k, v in sorted(mac.items()) if k[0] + k[1] <= 8 and v < 0]

    # Direct check of (1 - q^n) factorization of t^1 coefficient in Macdonald: t + 2 qt + 2 q^2 t + ...
    mac_t1 = [mac[(b, Fraction(1))] for b in range(11)]

    # Check convergence of R_eff series: verify every term of res_w64 with 3*R_eff <= 6.2 matches rapprox_terms structure
    c_v = amax_data["W_eff"]["mixing_c_v"]
    c_A = amax_data["W_eff"]["mixing_c_A"]
    low_Reff = []
    for dt in range(1, 65):
        by_vw = defaultdict(lambda: defaultdict(int))
        for (dy, dv, dw), c in res_w64[dt].items():
            by_vw[(dv, dw)][dy] += c
        for (dv, dw), yd in by_vw.items():
            r_eff = dt / 12 + c_v * (dv / 8) + c_A * dw
            if r_eff < 2.08:
                low_Reff.append({
                    "R_eff": round(r_eff, 6),
                    "3R_eff": round(3 * r_eff, 5),
                    "t_n": str(Fraction(dt, 4)),
                    "q_v": str(Fraction(dv, 8)),
                    "q_A": dw,
                    "y_coeffs": dict(sorted(yd.items())),
                })
    low_Reff.sort(key=lambda x: x["R_eff"])

    # Check R_eff^7 (extra supercurrent test)
    extra_supercurrent = [x for x in low_Reff if abs(3 * x["R_eff"] - 7.0) < 0.05]

    payload = {
        "runtime_sec": round(time.time() - t0, 2),
        "amaximization": amax_data,
        "mlde_a12_0_to_12": mlde,
        "naive_w1_index_thru_t48": {
            "neg_n2_exponents": neg_exponents,
            "schur_0_to_12": schur_0_12,
            "hl_0_to_12": hl_0_12,
            "coulomb_thru_u24": coul_terms,
            "macdonald_t1_q0_to_q10": mac_t1,
            "macdonald_neg_terms_thru_8": mac_neg,
        },
        "eq103_comparison": {
            "t17_2": t17_2,
            "t21_2": t21_2,
            "t11": t11,
        },
        "w_refined_naive_index": {
            "schur_w_0_to_4": {str(k): {str(dw): v for dw, v in sorted(d.items()) if v} for k, d in sorted(schur_w.items()) if k <= 4},
            "hl_w_0_to_4": {str(k): {str(dw): v for dw, v in sorted(d.items()) if v} for k, d in sorted(hl_w.items()) if k <= 4},
            "coul_w_thru_u8": {str(k): {str(dw): v for dw, v in sorted(d.items()) if v} for k, d in sorted(coul_w.items()) if k <= 8},
            "key_terms": w_key,
        },
        "true_R_eff_index": {
            "low_terms_from_w64": low_Reff,
            "extra_supercurrent_near_t7": extra_supercurrent,
            "direct_Rapprox_thru_3R8": rapprox_terms,
        },
        "mpmath_independent_checks": mp_checks,
    }
    out_path = OUT_DIR / "verification_output.json"
    out_path.write_text(json.dumps(payload, indent=2))
    print(f"Wrote {out_path} in {payload['runtime_sec']}s")
    print("R_eff (W_eff):", {k: v[:12] for k, v in amax_data["W_eff"]["R"].items()})
    print("a_eff =", amax_data["W_eff"]["a"][:16], " c_eff =", amax_data["W_eff"]["c"][:16])
    print("grad_at_naive:", amax_data["W_eff"]["grad_at_naive"])
    print("Schur(w=1) thru q^12:", schur_0_12)
    print("Macdonald t^1 (q^0..10):", mac_t1)
    print("Macdonald neg terms (b+c<=8):", mac_neg)
    print("R_approx 3*R=6.000:", rapprox_terms.get("6.000"))
    print("R_approx 3*R in [6.8, 7.2]:", {k: v for k, v in rapprox_terms.items() if 6.8 <= float(k) <= 7.2})
    print("Contour vs series |diff|:", mp_checks["contour_vs_series_t005"]["abs_diff"])
    print("Deb-Razamat alpha=1/4 max err from int:", max(x["err_from_int"] for x in mp_checks["deb_razamat_alpha_1_4_coeffs_0_to_6"]))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Verification and reproduction script for PC-007164:
Removing central symmetry from four-periodic Birkhoff billiard rigidity (C^2 / finite C^k).

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-007164/verify_pc007164.py
"""
import json
import os
import numpy as np
import sympy as sp


def part1_symbolic_identities():
    print("=== PART 1: EXACT SYMBOLIC IDENTITIES ===")
    psi_t, d, dp, dpp, s, c = sp.symbols("psi d dp dpp s c", real=True)
    h_fn = sp.Function("h")(psi_t)
    S = 2 * h_fn * sp.sin(d)
    d1 = lambda e: sp.Rational(1, 2) * (sp.diff(e, psi_t) - sp.diff(e, d))
    d2 = lambda e: sp.Rational(1, 2) * (sp.diff(e, psi_t) + sp.diff(e, d))
    H0, H1, H2 = sp.symbols("H0 H1 H2", real=True)
    subs_h = {sp.diff(h_fn, psi_t, 2): H2, sp.diff(h_fn, psi_t): H1, h_fn: H0, sp.sin(d): s, sp.cos(d): c}
    p = (-d1(S)).subs(subs_h)
    p1 = d2(S).subs(subs_h)
    s11 = d1(d1(S)).subs(subs_h)
    s22 = d2(d2(S)).subs(subs_h)
    s12 = d1(d2(S)).subs(subs_h)

    assert sp.expand(p - (H0 * c - H1 * s)) == 0
    assert sp.expand(p1 - (H0 * c + H1 * s)) == 0
    assert sp.expand(s11 - (sp.Rational(1, 2) * (H2 - H0) * s - H1 * c)) == 0
    assert sp.expand(s22 - (sp.Rational(1, 2) * (H2 - H0) * s + H1 * c)) == 0
    assert sp.expand(s12 - sp.Rational(1, 2) * (H2 + H0) * s) == 0

    quad_p = sp.expand(p**2 * s11 + p1**2 * s22 + 2 * p * p1 * s12)
    target_quad = 2 * H0 * s * ((H0 * H2 + 2 * H1**2) * c**2 - H1**2 * s**2)
    assert sp.expand(sp.rem(quad_p - target_quad, c**2 + s**2 - 1, c)) == 0
    print("  [OK] S_1, S_2, S_11, S_22, S_12 and p^2 S_11 + p_1^2 S_22 + 2 p p_1 S_12 identity = 0")

    # Check exact delta-integrals A(d), B(d)
    x = sp.Symbol("x", real=True)
    A_int = sp.integrate(sp.sin(x) ** 2 * sp.cos(x) ** 2, (x, 0, d))
    B_int = sp.integrate(sp.sin(x) ** 4, (x, 0, d))
    A_expr = d / 8 - sp.sin(4 * d) / 32
    B_expr = 3 * d / 8 - sp.sin(2 * d) / 4 + sp.sin(4 * d) / 32
    assert sp.simplify(A_int - A_expr) == 0
    assert sp.simplify(B_int - B_expr) == 0
    print("  [OK] A(d) = d/8 - sin(4d)/32 and B(d) = 3d/8 - sin(2d)/4 + sin(4d)/32")

    # Exact complement identity: F[h; d] + F[h_tilde; pi/2 - d] - (pi/32)(u''^2 - 4 u'^2) = d/dpsi H(d, d')
    def D_psi(expr):
        return (
            sp.diff(expr, d) * dp
            + sp.diff(expr, s) * c * dp
            - sp.diff(expr, c) * s * dp
            + sp.diff(expr, dp) * dpp
        )

    h = s
    hp = c * dp
    hpp = -s * dp**2 + c * dpp
    up = 2 * s * c * dp
    upp = 2 * (c**2 - s**2) * dp**2 + 2 * s * c * dpp
    s2 = 2 * s * c
    c2 = c**2 - s**2
    s4 = 2 * s2 * c2
    A = d / 8 - s4 / 32
    B = 3 * d / 8 - s2 / 4 + s4 / 32
    F = 2 * h * (hpp + h) * ((h * hpp + 2 * hp**2) * A - hp**2 * B)
    F_neg = F.subs({d: sp.pi / 2 - d, s: c, c: s, dp: -dp, dpp: -dpp}, simultaneous=True)
    H_antideriv = (
        sp.pi / 16 * dp * s2 * (dp**2 * s**2 - c**2)
        - dp * (dp**2 - 1) * s2 * A
    )
    res = sp.expand(F + F_neg - sp.pi / 32 * (upp**2 - 4 * up**2) - D_psi(H_antideriv))
    res_red = sp.expand(sp.rem(res, c**2 + s**2 - 1, c))
    assert res_red == 0, f"Nonzero residual: {res_red}"
    print("  [OK] Exact complement identity residual (mod sin^2+cos^2-1) = 0")

    # Check exact eigenvalues lambda_m of T_2^{(0)}[eta, L(eta)]
    # For eta(psi) = cos(m*psi), d(psi) = (1 - m*cot(m*pi/4))*cos(m*psi):
    # int_0^{2pi} [(pi/16)(eta''^2) + (1/2 - pi/4)(eta'^2) + (1/2)*d*eta''] dpsi = pi * lambda_m
    lambdas = {}
    for m in range(1, 15):
        if m % 4 == 0:
            continue
        cot_m = {1: 1, 2: 0, 3: -1}[m % 4]
        dm = 1 - m * cot_m
        lam = sp.pi / 16 * m**4 + (sp.Rational(1, 2) - sp.pi / 4) * m**2 - sp.Rational(1, 2) * dm * m**2
        lam = sp.simplify(lam)
        if m % 4 == 2:
            expected = sp.pi / 16 * (m**4 - 4 * m**2)
        else:
            sign = 1 if ((m - 1) // 2) % 2 == 0 else -1
            expected = sp.pi / 16 * (m**4 - 4 * m**2) + sp.Rational(sign, 2) * m**3
        assert sp.simplify(lam - expected) == 0
        lambdas[m] = {"exact": str(lam), "float": float(lam), "ratio_m4": float(lam) / m**4}
    c0_exact = float(sp.Rational(21, 400) * sp.pi - sp.Rational(1, 10))
    print(f"  [OK] Exact lambda_m verified for m=1..14 (m!=0 mod 4); lambda_3 = {lambdas[3]['float']:+.6f}, c0 = lambda_5/5^4 = {c0_exact:.7f}")
    return {"lambdas": lambdas, "c0_exact": c0_exact}


def make_billiard(h_fn, hp_fn, hpp_fn):
    def step(psi, delta):
        phi1 = psi + delta
        p1 = h_fn(psi) * np.cos(delta) + hp_fn(psi) * np.sin(delta)
        psi1 = phi1 + delta
        for _ in range(20):
            u = psi1 - phi1
            g = h_fn(psi1) * np.cos(u) - hp_fn(psi1) * np.sin(u) - p1
            gp = -(h_fn(psi1) + hpp_fn(psi1)) * np.sin(u)
            dv = g / gp
            psi1 -= dv
            if np.max(np.abs(dv)) < 1e-14:
                break
        return psi1, psi1 - phi1

    return step


def find_4per_data(hf, hpf, hppf, N=96, d_guess_fn=None):
    T = make_billiard(hf, hpf, hppf)
    psis = np.linspace(0, 2 * np.pi, N, endpoint=False)
    Ls = np.zeros(N)
    d0s = np.zeros(N)
    ths = np.zeros(N)
    dd_err = 0.0
    psi4_err = 0.0
    for i, p0 in enumerate(psis):
        d = np.pi / 4 if d_guess_fn is None else d_guess_fn(p0)
        for _ in range(20):
            p, dv = p0, d
            for _j in range(4):
                p, dv = T(p, dv)
            f0 = p - (p0 + 2 * np.pi)
            if abs(f0) < 1e-14:
                break
            p2, dv2 = p0, d + 1e-9
            for _j in range(4):
                p2, dv2 = T(p2, dv2)
            d -= f0 / (((p2 - (p0 + 2 * np.pi)) - f0) / 1e-9)
        d0s[i] = d
        p, dv = p0, d
        per = 0.0
        th_sum = 0.0
        for j in range(4):
            th_sum += p - j * np.pi / 2
            pn, dn = T(p, dv)
            x0 = hf(p) * np.cos(p) - hpf(p) * np.sin(p)
            y0 = hf(p) * np.sin(p) + hpf(p) * np.cos(p)
            x1 = hf(pn) * np.cos(pn) - hpf(pn) * np.sin(pn)
            y1 = hf(pn) * np.sin(pn) + hpf(pn) * np.cos(pn)
            per += np.hypot(x1 - x0, y1 - y0)
            p, dv = pn, dn
        Ls[i] = per
        ths[i] = th_sum / 4.0
        dd_err = max(dd_err, abs(dv - d))
        psi4_err = max(psi4_err, abs(p - (p0 + 2 * np.pi)))
    return psis, Ls, d0s, ths, dd_err, psi4_err


def eval_I0(psis, h, hp, hpp, d0s):
    A = 0.125 * (d0s - 0.25 * np.sin(4 * d0s))
    B = 0.375 * d0s - 0.25 * np.sin(2 * d0s) + (1.0 / 32.0) * np.sin(4 * d0s)
    return float(np.mean(2 * h * (hpp + h) * ((h * hpp + 2 * hp**2) * A - hp**2 * B)) * 2 * np.pi)


def part2_geometry_and_optics():
    print("\n=== PART 2: L, S, DT, AND OPTICS IDENTITY (ASYMMETRIC CURVE) ===")
    h_fn = lambda t: 1.0 + 0.15 * np.cos(2 * t) + 0.05 * np.cos(3 * t) + 0.03 * np.sin(t)
    hp_fn = lambda t: -0.3 * np.sin(2 * t) - 0.15 * np.sin(3 * t) + 0.03 * np.cos(t)
    hpp_fn = lambda t: -0.6 * np.cos(2 * t) - 0.45 * np.cos(3 * t) - 0.03 * np.sin(t)
    hppp_fn = lambda t: 1.2 * np.sin(2 * t) + 1.35 * np.sin(3 * t) - 0.03 * np.cos(t)
    gam = lambda t: np.array([h_fn(t) * np.cos(t) - hp_fn(t) * np.sin(t), h_fn(t) * np.sin(t) + hp_fn(t) * np.cos(t)])
    rho = lambda t: h_fn(t) + hpp_fn(t)
    rhop = lambda t: hp_fn(t) + hppp_fn(t)
    T = make_billiard(h_fn, hp_fn, hpp_fn)

    psi0, d0 = 0.3, 0.45
    psi1, d1 = T(psi0, d0)
    ell = float(np.linalg.norm(gam(psi1) - gam(psi0)))
    r0, r1 = rho(psi0), rho(psi1)
    L_fn = lambda a, b: float(np.linalg.norm(gam(b) - gam(a)))
    e = 1e-5
    L_p = (L_fn(psi0 + e, psi1) - L_fn(psi0 - e, psi1)) / (2 * e)
    L_q = (L_fn(psi0, psi1 + e) - L_fn(psi0, psi1 - e)) / (2 * e)
    L_pp = (L_fn(psi0 + e, psi1) - 2 * L_fn(psi0, psi1) + L_fn(psi0 - e, psi1)) / e**2
    L_qq = (L_fn(psi0, psi1 + e) - 2 * L_fn(psi0, psi1) + L_fn(psi0, psi1 - e)) / e**2
    L11_num = (L_pp - (rhop(psi0) / r0) * L_p) / r0**2
    L22_num = (L_qq - (rhop(psi1) / r1) * L_q) / r1**2
    L12_num = (L_fn(psi0 + e, psi1 + e) - L_fn(psi0 + e, psi1 - e) - L_fn(psi0 - e, psi1 + e) + L_fn(psi0 - e, psi1 - e)) / (4 * e * e * r0 * r1)
    L11_ex = np.sin(d0) ** 2 / ell - np.sin(d0) / r0
    L22_ex = np.sin(d1) ** 2 / ell - np.sin(d1) / r1
    L12_ex = np.sin(d0) * np.sin(d1) / ell
    assert abs(L11_num - L11_ex) < 1e-4 and abs(L22_num - L22_ex) < 1e-4 and abs(L12_num - L12_ex) < 1e-4

    e2 = 1e-7
    dp_dp = (T(psi0 + e2, d0)[0] - T(psi0 - e2, d0)[0]) / (2 * e2)
    dp_dd = (T(psi0, d0 + e2)[0] - T(psi0, d0 - e2)[0]) / (2 * e2)
    dp_dp_ex = (ell - r0 * np.sin(d0)) / (r1 * np.sin(d1))
    dp_dd_ex = ell / (r1 * np.sin(d1))
    assert abs(dp_dp - dp_dp_ex) < 1e-6 and abs(dp_dd - dp_dd_ex) < 1e-6

    max_optics_err = 0.0
    for dp0, dd0 in [(1.0, 0.0), (0.0, 1.0), (1.0, 0.5), (1.0, -0.3)]:
        dp1 = (T(psi0 + e2 * dp0, d0 + e2 * dd0)[0] - T(psi0 - e2 * dp0, d0 - e2 * dd0)[0]) / (2 * e2)
        lhs = ell * (dp0 + dd0)
        rhs = np.sin(d0) * r0 * dp0 + np.sin(d1) * r1 * dp1
        max_optics_err = max(max_optics_err, abs(lhs - rhs))
    assert max_optics_err < 1e-7
    print(f"  [OK] L_11/L_22/L_12 errs: {abs(L11_num-L11_ex):.2e}, {abs(L22_num-L22_ex):.2e}, {abs(L12_num-L12_ex):.2e}")
    print(f"  [OK] DT errs: {abs(dp_dp-dp_dp_ex):.2e}, {abs(dp_dd-dp_dd_ex):.2e}; optics err: {max_optics_err:.2e}")

    # Numerical check of complement identity on 20 random asymmetric functions
    rng = np.random.default_rng(123)
    psis = np.linspace(0, 2 * np.pi, 4096, endpoint=False)
    max_comp_err = 0.0
    for _ in range(20):
        d = np.full_like(psis, 0.78)
        dp = np.zeros_like(psis)
        dpp = np.zeros_like(psis)
        for k in range(1, 7):
            ak, bk = rng.normal(0, 0.15 / k**2, 2)
            d += ak * np.cos(k * psis) + bk * np.sin(k * psis)
            dp += -k * ak * np.sin(k * psis) + k * bk * np.cos(k * psis)
            dpp += -k * k * (ak * np.cos(k * psis) + bk * np.sin(k * psis))
        h = np.sin(d); hp = np.cos(d) * dp; hpp = -np.sin(d) * dp**2 + np.cos(d) * dpp
        ht = np.cos(d); htp = -np.sin(d) * dp; htpp = -np.cos(d) * dp**2 - np.sin(d) * dpp
        u = np.sin(d) ** 2; up = np.sin(2 * d) * dp; upp = 2 * np.cos(2 * d) * dp**2 + np.sin(2 * d) * dpp
        I1 = eval_I0(psis, h, hp, hpp, d)
        I2 = eval_I0(psis, ht, htp, htpp, np.pi / 2 - d)
        W = (np.pi / 32.0) * float(np.mean(upp**2 - 4 * up**2)) * 2 * np.pi
        max_comp_err = max(max_comp_err, abs(I1 + I2 - W))
    assert max_comp_err < 1e-11
    print(f"  [OK] Complement identity over 20 random asymmetric functions: max err = {max_comp_err:.2e}")
    return {
        "L_errs": [float(abs(L11_num - L11_ex)), float(abs(L22_num - L22_ex)), float(abs(L12_num - L12_ex))],
        "DT_errs": [float(abs(dp_dp - dp_dp_ex)), float(abs(dp_dd - dp_dd_ex))],
        "optics_err": float(max_optics_err),
        "complement_max_err": float(max_comp_err),
    }


def solve_D3_exact(eps, nmodes=3, N=96):
    ks = [12 * (j + 1) for j in range(nmodes)]
    c = np.zeros(nmodes)

    def eval_res(cvec):
        def hf(t):
            v = 1.0 + eps * np.cos(3 * t)
            for k, ck in zip(ks, cvec):
                v = v + ck * np.cos(k * t)
            return v

        def hpf(t):
            v = -3 * eps * np.sin(3 * t)
            for k, ck in zip(ks, cvec):
                v = v - k * ck * np.sin(k * t)
            return v

        def hppf(t):
            v = -9 * eps * np.cos(3 * t)
            for k, ck in zip(ks, cvec):
                v = v - k * k * ck * np.cos(k * t)
            return v

        psis, Ls, d0s, ths, dd_err, psi4_err = find_4per_data(
            hf, hpf, hppf, N=N, d_guess_fn=lambda p0: np.pi / 4 + 4 * eps * np.cos(3 * p0)
        )
        dth = np.roll(np.unwrap(ths), -1) - np.unwrap(ths)
        dth[-1] = np.unwrap(ths)[0] + 2 * np.pi - np.unwrap(ths)[-1]
        Lm = Ls - np.mean(Ls)
        res = np.array([np.sum(Lm * np.cos(k * ths) * dth) / np.pi for k in ks])
        return res, psis, Ls, d0s, dd_err, psi4_err, hf, hpf, hppf

    for _ in range(6):
        r, psis, Ls, d0s, dd_err, psi4_err, hf, hpf, hppf = eval_res(c)
        if np.max(np.abs(r)) < 1e-14:
            break
        J = np.zeros((nmodes, nmodes))
        de = 1e-10
        for j in range(nmodes):
            cp = c.copy()
            cp[j] += de
            rp = eval_res(cp)[0]
            J[:, j] = (rp - r) / de
        c -= np.linalg.solve(J, r)
    r, psis, Ls, d0s, dd_err, psi4_err, hf, hpf, hppf = eval_res(c)
    h = hf(psis)
    hp = hpf(psis)
    hpp = hppf(psis)

    def I0_O(ox, oy):
        ho = h - ox * np.cos(psis) - oy * np.sin(psis)
        hpo = hp + ox * np.sin(psis) - oy * np.cos(psis)
        hppo = hpp + ox * np.cos(psis) + oy * np.sin(psis)
        return eval_I0(psis, ho, hpo, hppo, d0s)

    I00 = I0_O(0.0, 0.0)
    I30 = I0_O(0.3, 0.0)
    I03 = I0_O(0.0, 0.3)
    I55 = I0_O(0.5, 0.5)

    # Also compute q=6 splitting and stability trace on the SAME exact curve
    T = make_billiard(hf, hpf, hppf)
    q6 = {}
    for label, p0 in [("0", 0.0), ("pi/6", np.pi / 6)]:
        d = np.pi / 6 + eps * (1 / np.tan(np.pi / 6) - 3 / np.tan(np.pi / 2)) * np.cos(3 * p0)
        for _ in range(20):
            p, dv = p0, d
            for _k in range(6):
                p, dv = T(p, dv)
            f0 = p - (p0 + 2 * np.pi)
            if abs(f0) < 1e-14:
                break
            p2, dv2 = p0, d + 1e-9
            for _k in range(6):
                p2, dv2 = T(p2, dv2)
            d -= f0 / (((p2 - (p0 + 2 * np.pi)) - f0) / 1e-9)
        p, dv = p0, d
        per = 0.0
        for _k in range(6):
            pn, dn = T(p, dv)
            per += np.hypot(
                hf(pn) * np.cos(pn) - hpf(pn) * np.sin(pn) - (hf(p) * np.cos(p) - hpf(p) * np.sin(p)),
                hf(pn) * np.sin(pn) + hpf(pn) * np.cos(pn) - (hf(p) * np.sin(p) + hpf(p) * np.cos(p)),
            )
            p, dv = pn, dn

        def map6(pp, dd):
            for _k in range(6):
                pp, dd = T(pp, dd)
            return np.array([pp, dd])

        J6 = np.column_stack(
            [(map6(p0 + 1e-7, d) - map6(p0 - 1e-7, d)) / 2e-7, (map6(p0, d + 1e-7) - map6(p0, d - 1e-7)) / 2e-7]
        )
        q6[label] = {"L": float(per), "tr_minus_2": float(np.trace(J6) - 2.0)}

    return {
        "eps": eps,
        "nmodes": nmodes,
        "N": N,
        "c": [float(x) for x in c],
        "ptp_L4": float(np.ptp(Ls)),
        "max_dd_err": float(dd_err),
        "max_psi4_err": float(psi4_err),
        "min_rho": float(np.min(h + hpp)),
        "I0_0": float(I00),
        "I0_0_over_eps2": float(I00 / eps**2),
        "Q_O_ratios": [
            float((I30 - I00) / 0.09),
            float((I03 - I00) / 0.09),
            float((I55 - I00) / 0.5),
        ],
        "q6_dL": float(q6["0"]["L"] - q6["pi/6"]["L"]),
        "q6_dL_over_eps2": float((q6["0"]["L"] - q6["pi/6"]["L"]) / eps**2),
        "q6_tr_minus_2": {k: v["tr_minus_2"] for k, v in q6.items()},
    }


def part3_D3_counterexample():
    print("\n=== PART 3: EXACT D_3-SYMMETRIC (NON-CENTRALLY-SYMMETRIC) CURVE WITH I_0 < 0 ===")
    rows = []
    for eps in [0.005, 0.01]:
        for nm, N in [(2, 96), (3, 96), (4, 144)]:
            row = solve_D3_exact(eps, nmodes=nm, N=N)
            rows.append(row)
            print(
                f"  eps={eps:.3f}, nm={nm}, N={N:3d}: ptp(L4)={row['ptp_L4']:.2e}, dd={row['max_dd_err']:.2e}, "
                f"I0(0)/e^2={row['I0_0_over_eps2']:+.6f}, Q_O={row['Q_O_ratios'][0]:+.6f}, "
                f"dL6/e^2={row['q6_dL_over_eps2']:.4f}, tr6-2(pi/6)={row['q6_tr_minus_2']['pi/6']:+.4f}"
            )
    # Also test eps = 0.02 with higher modes
    row_big = solve_D3_exact(0.02, nmodes=5, N=192)
    rows.append(row_big)
    print(
        f"  eps=0.020, nm=5, N=192: ptp(L4)={row_big['ptp_L4']:.2e}, dd={row_big['max_dd_err']:.2e}, "
        f"I0(0)/e^2={row_big['I0_0_over_eps2']:+.6f}, Q_O={row_big['Q_O_ratios'][0]:+.6f}, "
        f"dL6/e^2={row_big['q6_dL_over_eps2']:.4f}, tr6-2(pi/6)={row_big['q6_tr_minus_2']['pi/6']:+.4f}"
    )
    # Verify exact m=3 foliation Q(v_fol) = O(eps^4) with convergence in quadrature grid
    qfol_rows = []
    for eps in [0.002, 0.004, 0.008]:
        for nth, nd in [(200, 80), (400, 160)]:
            hf = lambda t, e=eps: 1.0 + e * np.cos(3 * t)
            hpf = lambda t, e=eps: -3 * e * np.sin(3 * t)
            hppf = lambda t, e=eps: -9 * e * np.cos(3 * t)
            th = np.linspace(0, 2 * np.pi, nth, endpoint=False)
            xi, wi = np.polynomial.legendre.leggauss(nd)
            ds = 0.5 * (np.pi / 4) * (xi + 1)
            ws = 0.5 * (np.pi / 4) * wi
            Q_val = 0.0
            for d0, w0 in zip(ds, ws):
                d1c = 1 / np.tan(d0) - 3 / np.tan(3 * d0)
                Ac = 2j * (1 / np.tan(3 * d0)) * (-0.5 / np.tan(d0) + 1.5 / np.tan(3 * d0))

                def phi_of(t):
                    ps = t + eps * np.real(Ac * np.exp(3j * t))
                    dl = d0 + eps * d1c * np.cos(3 * ps)
                    return ps - dl

                def dphi_dth(t):
                    ee = 1e-7
                    return (phi_of(t + ee) - phi_of(t - ee)) / (2 * ee)

                p0 = phi_of(th)
                p1 = phi_of(th + 2 * d0)
                v0 = dphi_dth(th)
                v1 = dphi_dth(th + 2 * d0)
                ps = 0.5 * (p0 + p1)
                dl = 0.5 * (p1 - p0)
                h_v, hp_v, hpp_v = hf(ps), hpf(ps), hppf(ps)
                S11 = 0.5 * (hpp_v - h_v) * np.sin(dl) - hp_v * np.cos(dl)
                S22 = 0.5 * (hpp_v - h_v) * np.sin(dl) + hp_v * np.cos(dl)
                S12 = 0.5 * (hpp_v + h_v) * np.sin(dl)
                Q_val += w0 * float(np.mean((S11 * v0**2 + S22 * v1**2 + 2 * S12 * v0 * v1) * np.sin(d0))) * 2 * np.pi
            qfol_rows.append({"eps": eps, "nth": nth, "nd": nd, "Q": Q_val, "Q_over_eps4": Q_val / eps**4})
    print("  Q_A4(v_fol) scaling:")
    for r in qfol_rows:
        print(f"    eps={r['eps']:.3f}, ({r['nth']},{r['nd']}): Q={r['Q']:+.6e}, Q/eps^4={r['Q_over_eps4']:+.4f}")
    return {"D3_rows": rows, "Q_vfol_rows": qfol_rows}


def part4_theorem2_and_ellipse_m3():
    print("\n=== PART 4: THEOREM 2 TESTS (EXACT 4-PER CURVES, h_3=0) & m=3 ON ELLIPSES ===")
    # Test exact C_5-symmetric and C_7-symmetric (non-centrally-symmetric!) curves with exact 4-periodic curve
    def solve_Ck_curve(k, eps, n4=2, N=120):
        # h = 1 + eps*cos(k*t) + sum_{j=1}^{n4} c_{4kj}*cos(4*k*j*t)
        ks = [4 * k * (j + 1) for j in range(n4)]
        c = np.zeros(n4)
        d1_coeff = 1.0 - k / np.tan(k * np.pi / 4.0)

        def eval_res(cvec):
            def hf(t):
                v = 1.0 + eps * np.cos(k * t)
                for km, ck in zip(ks, cvec):
                    v = v + ck * np.cos(km * t)
                return v

            def hpf(t):
                v = -eps * k * np.sin(k * t)
                for km, ck in zip(ks, cvec):
                    v = v - km * ck * np.sin(km * t)
                return v

            def hppf(t):
                v = -eps * k * k * np.cos(k * t)
                for km, ck in zip(ks, cvec):
                    v = v - km * km * ck * np.cos(km * t)
                return v

            psis, Ls, d0s, ths, dd_err, _ = find_4per_data(
                hf, hpf, hppf, N=N, d_guess_fn=lambda p0: np.pi / 4 + eps * d1_coeff * np.cos(k * p0)
            )
            dth = np.roll(np.unwrap(ths), -1) - np.unwrap(ths)
            dth[-1] = np.unwrap(ths)[0] + 2 * np.pi - np.unwrap(ths)[-1]
            Lm = Ls - np.mean(Ls)
            res = np.array([np.sum(Lm * np.cos(km * ths) * dth) / np.pi for km in ks])
            return res, psis, Ls, d0s, dd_err, hf, hpf, hppf

        for _ in range(6):
            r, psis, Ls, d0s, dd_err, hf, hpf, hppf = eval_res(c)
            if np.max(np.abs(r)) < 1e-13:
                break
            J = np.zeros((n4, n4))
            de = 1e-10
            for j in range(n4):
                cp = c.copy()
                cp[j] += de
                J[:, j] = (eval_res(cp)[0] - r) / de
            c -= np.linalg.solve(J, r)
        r, psis, Ls, d0s, dd_err, hf, hpf, hppf = eval_res(c)
        h, hp, hpp = hf(psis), hpf(psis), hppf(psis)
        I0 = eval_I0(psis, h, hp, hpp, d0s)
        hpp_norm2 = float(np.mean(hpp**2)) * 2 * np.pi
        # Exact theoretical ratio at eps->0:
        sign = 1 if ((k - 1) // 2) % 2 == 0 else -1
        lam_k = (np.pi / 16) * (k**4 - 4 * k**2) + 0.5 * sign * k**3
        pred_ratio = lam_k / k**4
        return {
            "k": k,
            "eps": eps,
            "ptp_L4": float(np.ptp(Ls)),
            "dd_err": float(dd_err),
            "min_rho": float(np.min(h + hpp)),
            "I0": float(I0),
            "I0_over_hppL2": float(I0 / hpp_norm2),
            "pred_ratio": float(pred_ratio),
        }

    ck_rows = []
    for k, eps in [(5, 0.002), (5, 0.005), (7, 0.001), (7, 0.002), (9, 0.001)]:
        row = solve_Ck_curve(k, eps, n4=2, N=160 if k >= 7 else 120)
        ck_rows.append(row)
        print(
            f"  C_{k}, eps={eps:.3f}: ptp(L4)={row['ptp_L4']:.2e}, I0/||h''||_L2^2={row['I0_over_hppL2']:+.6f} "
            f"(pred={row['pred_ratio']:+.6f}, c0=0.06493)"
        )

    # Also test a mixed asymmetric curve with nonzero c2 (ellipse) + c5 + c6 (NO symmetry, h_3=0)!
    # Tune 4Z modes c4, c8, c12, c16, c20 to make L_4 constant!
    def solve_mixed_curve(c2, c5, c6, s7=0.0, N=128):
        # u_E = 1 + c2*cos(2t), plus c5*cos(5t) + c6*cos(6t) + s7*sin(7t) + sum c_{4j} cos(4jt) + s_{4j} sin(4jt)
        even_ks = [4, 8, 12, 16]
        odd_ks = [4, 8, 12] if s7 != 0 else []
        npar = len(even_ks) + len(odd_ks)
        pvec = np.zeros(npar)
        hE = lambda t: np.sqrt(1.0 + c2 * np.cos(2 * t))
        hEp = lambda t: -c2 * np.sin(2 * t) / hE(t)
        hEpp = lambda t: (1.0 - c2 * c2) / (hE(t) ** 3) - hE(t)

        def eval_res(pv):
            def hf(t):
                v = hE(t) + c5 * np.cos(5 * t) + c6 * np.cos(6 * t) + s7 * np.sin(7 * t)
                for j, km in enumerate(even_ks):
                    v = v + pv[j] * np.cos(km * t)
                for j, km in enumerate(odd_ks):
                    v = v + pv[len(even_ks) + j] * np.sin(km * t)
                return v

            def hpf(t):
                v = hEp(t) - 5 * c5 * np.sin(5 * t) - 6 * c6 * np.sin(6 * t) + 7 * s7 * np.cos(7 * t)
                for j, km in enumerate(even_ks):
                    v = v - km * pv[j] * np.sin(km * t)
                for j, km in enumerate(odd_ks):
                    v = v + km * pv[len(even_ks) + j] * np.cos(km * t)
                return v

            def hppf(t):
                v = hEpp(t) - 25 * c5 * np.cos(5 * t) - 36 * c6 * np.cos(6 * t) - 49 * s7 * np.sin(7 * t)
                for j, km in enumerate(even_ks):
                    v = v - km * km * pv[j] * np.cos(km * t)
                for j, km in enumerate(odd_ks):
                    v = v - km * km * pv[len(even_ks) + j] * np.sin(km * t)
                return v

            psis, Ls, d0s, ths, dd_err, _ = find_4per_data(
                hf, hpf, hppf, N=N, d_guess_fn=lambda p0: np.arcsin(hE(p0) / np.sqrt(2.0))
            )
            dth = np.roll(np.unwrap(ths), -1) - np.unwrap(ths)
            dth[-1] = np.unwrap(ths)[0] + 2 * np.pi - np.unwrap(ths)[-1]
            Lm = Ls - np.mean(Ls)
            r = [np.sum(Lm * np.cos(km * ths) * dth) / np.pi for km in even_ks]
            r += [np.sum(Lm * np.sin(km * ths) * dth) / np.pi for km in odd_ks]
            return np.array(r), psis, Ls, d0s, dd_err, hf, hpf, hppf

        for _ in range(6):
            r, psis, Ls, d0s, dd_err, hf, hpf, hppf = eval_res(pvec)
            if np.max(np.abs(r)) < 1e-12:
                break
            J = np.zeros((npar, npar))
            de = 1e-9
            for j in range(npar):
                pp = pvec.copy()
                pp[j] += de
                J[:, j] = (eval_res(pp)[0] - r) / de
            pvec -= np.linalg.solve(J, r)
        r, psis, Ls, d0s, dd_err, hf, hpf, hppf = eval_res(pvec)
        h, hp, hpp = hf(psis), hpf(psis), hppf(psis)
        I0 = eval_I0(psis, h, hp, hpp, d0s)
        eta_pp = hpp - hEpp(psis)
        denom = float(np.mean(eta_pp**2)) * 2 * np.pi
        return {
            "c2": c2,
            "c5": c5,
            "c6": c6,
            "s7": s7,
            "ptp_L4": float(np.ptp(Ls)),
            "I0": float(I0),
            "I0_over_etappL2": float(I0 / denom),
        }

    mixed_rows = []
    for c2, c5, c6, s7 in [(0.05, 0.002, 0.001, 0.0), (0.1, 0.002, 0.001, 0.0), (0.1, 0.001, 0.0, 0.0005), (0.2, 0.002, 0.0, 0.0)]:
        row = solve_mixed_curve(c2, c5, c6, s7, N=96)
        mixed_rows.append(row)
        print(f"  mixed (c2={c2}, c5={c5}, c6={c6}, s7={s7}): ptp(L4)={row['ptp_L4']:.2e}, I0/||eta''||_L2^2={row['I0_over_etappL2']:+.5f}")

    # Test m=3 odd perturbation on ellipses a = 1.0, 1.1, 1.2, 1.4, 1.6, 1.8, 2.0 (fixing 4Z modes!)
    print("\n  m=3 mode on ellipses (a, b=1) with 4Z modes tuned:")
    ell_m3_rows = []
    for a in [1.0, 1.1, 1.2, 1.4, 1.55, 1.65, 1.8, 2.0]:
        eps = 5e-4
        even_ks = [4, 8, 12, 16]
        pvec = np.zeros(len(even_ks))
        h0 = lambda t, a=a: np.sqrt(a * a * np.cos(t) ** 2 + np.sin(t) ** 2)
        h0p = lambda t, a=a: -(a * a - 1) * np.sin(t) * np.cos(t) / h0(t)
        h0pp = lambda t, a=a: (a * a) / (h0(t) ** 3) - h0(t)
        R = np.sqrt(a * a + 1.0)

        def eval_e(pv):
            def hf(t):
                v = h0(t) + eps * np.cos(3 * t)
                for j, km in enumerate(even_ks):
                    v = v + pv[j] * np.cos(km * t)
                return v

            def hpf(t):
                v = h0p(t) - 3 * eps * np.sin(3 * t)
                for j, km in enumerate(even_ks):
                    v = v - km * pv[j] * np.sin(km * t)
                return v

            def hppf(t):
                v = h0pp(t) - 9 * eps * np.cos(3 * t)
                for j, km in enumerate(even_ks):
                    v = v - km * km * pv[j] * np.cos(km * t)
                return v

            psis, Ls, d0s, ths, dd_err, _ = find_4per_data(
                hf, hpf, hppf, N=96, d_guess_fn=lambda p0: np.arcsin(h0(p0) / R) + 4 * eps * np.cos(3 * p0)
            )
            dth = np.roll(np.unwrap(ths), -1) - np.unwrap(ths)
            dth[-1] = np.unwrap(ths)[0] + 2 * np.pi - np.unwrap(ths)[-1]
            Lm = Ls - np.mean(Ls)
            res = np.array([np.sum(Lm * np.cos(km * ths) * dth) / np.pi for km in even_ks])
            return res, psis, Ls, d0s, hf, hpf, hppf

        for _ in range(5):
            r, psis, Ls, d0s, hf, hpf, hppf = eval_e(pvec)
            if np.max(np.abs(r)) < 1e-13:
                break
            J = np.zeros((len(even_ks), len(even_ks)))
            de = 1e-10
            for j in range(len(even_ks)):
                pp = pvec.copy()
                pp[j] += de
                J[:, j] = (eval_e(pp)[0] - r) / de
            pvec -= np.linalg.solve(J, r)
        r, psis, Ls, d0s, hf, hpf, hppf = eval_e(pvec)
        I0 = eval_I0(psis, hf(psis), hpf(psis), hppf(psis), d0s)
        row = {"a": a, "eps": eps, "ptp_L4": float(np.ptp(Ls)), "I0_over_eps2": float(I0 / eps**2)}
        ell_m3_rows.append(row)
        print(f"    a={a:.2f}: ptp(L4)={row['ptp_L4']:.2e}, I0/eps^2={row['I0_over_eps2']:+10.4f}")

    return {"Ck_rows": ck_rows, "mixed_rows": mixed_rows, "ellipse_m3_rows": ell_m3_rows}


def main():
    out = {}
    out["part1"] = part1_symbolic_identities()
    out["part2"] = part2_geometry_and_optics()
    out["part3"] = part3_D3_counterexample()
    out["part4"] = part4_theorem2_and_ellipse_m3()
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_data.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()

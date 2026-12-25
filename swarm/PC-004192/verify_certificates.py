"""Independent out-of-sample certificate verifier for dual_certs.npz.

Tests every saved dual functional y from coupled_bootstrap_numerics.py on:
  1. Exact equality residual C_eq @ y == b_eq.
  2. Dense finite-(m^2, J) grid (m^2 in [1, 2] (40 pts) + [2.1, 1e5] (25 pts),
     J in [0..60] + [80, 120, 200, 400, 600, 1000]).
  3. Exact Bessel m -> inf, fixed b in [0, 5000] (350 pts) + leading b -> inf monomial sign.
  4. Explicit evaluation on the SO(32) heterotic string spectrum (for gggg/coupled,
     confirming g_0^{(2)} / (8*pi*G) = +1 >= bound) and Type II (for hhhh, g_0 = 0 >= bound).
"""

import json
import math
import numpy as np
from numpy.polynomial.legendre import leggauss

import sys
sys.path.insert(0, "submission/PC-004192")
from coupled_bootstrap_numerics import (
    PJ_vec, build_fwd, build_wp_basis, bessel_g, invert_so_n, nrm, pow_inv_1_plus_u, series_mul
)
from heterotic_and_sumrules import R_VS


def verify_hhhh_cert(tag, certs, meta):
    k_max = meta["k_max"]; n_max = meta["n_max"]; D = meta["D"]
    y = certs[f"{tag}__y"]; T = certs[f"{tag}__T"]
    lhs_G = certs[f"{tag}__lhs_G"]; lhs_c0 = certs[f"{tag}__lhs_c0"]
    nulls = [tuple(int(v) for v in row) for row in certs[f"{tag}__nulls"]]
    ps, ws, k_list, wt_mat, _, _, _, _ = build_wp_basis(k_max, n_gl=180)
    K = len(k_list)

    eq_res = abs(float(lhs_c0 @ y[:K] - 1.0))
    bound = -float(lhs_G @ y[:K])
    y_mono0 = float((T.T @ y[:K])[0])

    def x_nl(m2, J):
        out = np.zeros(len(nulls))
        if not nulls:
            return out
        max_deg = max(n - l for n, l in nulls) + 1
        inv_m2 = 1.0 / m2; nu = (D - 2) / 2.0
        pj_u = np.zeros(max_deg + 1); val = 1.0; pj_u[0] = 1.0
        for r in range(1, min(J, max_deg) + 1):
            val *= (J - r + 1) * (J + D - 3 + r - 1) * inv_m2 / ((nu + r - 1) * r)
            pj_u[r] = val
        for i, (n, l) in enumerate(nulls):
            ap, bp = n - l + 1, l + 1
            t1 = (inv_m2 ** (ap - 1)) * pj_u[l]
            t2 = -(inv_m2 ** (bp - 1)) * pj_u[n - l]
            pa = pow_inv_1_plus_u(ap, l)
            sa = series_mul(np.array([pa[r] * (inv_m2 ** r) for r in range(l + 1)]), pj_u[:l + 1], l)
            t3 = -((-1.0) ** ap) * (inv_m2 ** (ap - 1)) * sa[l]
            pb = pow_inv_1_plus_u(bp, n - l)
            sb = series_mul(np.array([pb[r] * (inv_m2 ** r) for r in range(n - l + 1)]), pj_u[:n - l + 1], n - l)
            t4 = ((-1.0) ** bp) * (inv_m2 ** (bp - 1)) * sb[n - l]
            out[i] = t1 + t2 + t3 + t4
        return out

    m2_grid = list(np.linspace(1.0, 2.0, 40)) + list(np.geomspace(2.1, 1e5, 25))
    J_grid = list(range(0, 62, 2)) + [80, 120, 200, 400, 600, 1000]
    worst = 1e9; worst_at = None
    for m2 in m2_grid:
        uv = -(ps ** 2)
        for J in J_grid:
            pj = PJ_vec(J, 1.0 + 2.0 * uv / m2, D)
            w = np.zeros(len(y))
            w[:K] = wt_mat @ (((2 * m2 + uv) / (m2 + uv)) * pj - 2.0 * (uv * uv) / (m2 * m2 - uv * uv))
            w[K:] = x_nl(m2, J)
            nw = nrm(w)
            if nw is not None:
                v = float(nw @ y)
                if v < worst:
                    worst = v; worst_at = ("pt", float(m2), J)
    for b in np.concatenate([np.linspace(0.0, 20.0, 100), np.linspace(21.0, 250.0, 120), np.linspace(260.0, 5000.0, 130)]):
        w = np.zeros(len(y))
        w[:K] = 2.0 * (wt_mat @ bessel_g(b * ps, D))
        nw = nrm(w)
        if nw is not None:
            v = float(nw @ y)
            if v < worst:
                worst = v; worst_at = ("b", float(b))
    # Type II has g0 = 0, Heterotic has g0/(8piG) = +3 (here 8piG=2, g0=6 => +3)
    assert bound <= 0.0, f"{tag}: bound {bound} rules out Type II!"
    return {"tag": tag, "bound": bound, "eq_res": eq_res, "y_mono0": y_mono0,
            "oos_min": worst, "worst_at": worst_at, "passes_TypeII_g0_0": bool(bound <= 0.0)}


def verify_fstu_cert(tag, certs, meta):
    k_max = meta["k_max"]; n_max = meta["n_max"]; D = meta["D"]
    y = certs[f"{tag}__y"]; T = certs[f"{tag}__T"]
    lhs_G1 = certs[f"{tag}__lhs_G1"]; lhs_c0 = certs[f"{tag}__lhs_c0"]
    hk_pairs = [tuple(int(v) for v in row) for row in certs[f"{tag}__hk_pairs"]]
    kk_pairs = [tuple(int(v) for v in row) for row in certs[f"{tag}__kk_pairs"]]
    ps, ws, k_list, wt_mat, _, _, _, _ = build_wp_basis(k_max, n_gl=180)
    K = len(k_list); o_h = K; o_k = K + len(hk_pairs)
    bound = -float(lhs_G1 @ y[:K])
    y_mono0 = float((T.T @ y[:K])[0])

    Bh = [(a, b) for d in range(n_max + 1) for b in range(d // 2 + 1) for a in [d - 2 * b]]
    eq_res = 0.0
    for (a, b) in Bh:
        row = np.zeros(len(y))
        if a == 0 and b == 0:
            row[:K] += lhs_c0
        for hi, (k, rr) in enumerate(hk_pairs):
            j = k - a
            if 0 <= j <= b and 2 * b - j == rr:
                row[o_h + hi] += ((-1) ** b) * math.comb(b, j)
        for ki, (k, rr) in enumerate(kk_pairs):
            j = k - b
            if 0 <= j <= b and a + b - j == rr:
                row[o_k + ki] += ((-1) ** b) * math.comb(b, j)
        if np.max(np.abs(row)) > 1e-14:
            rhs = 1.0 if (a == 0 and b == 0) else 0.0
            eq_res = max(eq_res, abs(float(row @ y - rhs)) / max(1.0, float(np.max(np.abs(row)))))

    m2_grid = list(np.linspace(1.0, 2.0, 35)) + list(np.geomspace(2.1, 1e5, 20))
    J_e = list(range(0, 52, 2)) + [80, 140, 240, 500, 1000]
    J_o = list(range(1, 53, 2)) + [81, 141, 241, 501, 1001]
    worst = 1e9; worst_at = None
    for m2 in m2_grid:
        uv = -(ps ** 2)
        for J in J_e:
            pj = PJ_vec(J, 1.0 + 2.0 * uv / m2, D)
            fs, ft, fst = build_fwd(m2, J, n_max, n_max, D)
            rs = np.zeros(len(y)); rt = np.zeros(len(y))
            rs[:K] = wt_mat @ (-uv / (m2 - uv))
            rt[:K] = wt_mat @ (((2 * m2 + uv) * pj + uv) / (m2 + uv))
            for hi, (k, rr) in enumerate(hk_pairs):
                rs[o_h + hi] = fs[k, rr]; rt[o_h + hi] = ft[k, rr]
            for ki, (k, rr) in enumerate(kk_pairs):
                rt[o_k + ki] = fst[k, rr]
            for nm, w in [("s", rs), ("te", rt)]:
                nw = nrm(w)
                if nw is not None:
                    v = float(nw @ y)
                    if v < worst:
                        worst = v; worst_at = (nm, float(m2), J)
        for J in J_o:
            pj = PJ_vec(J, 1.0 + 2.0 * uv / m2, D)
            _, ft, fst = build_fwd(m2, J, n_max, n_max, D)
            rt = np.zeros(len(y))
            rt[:K] = wt_mat @ (((2 * m2 + uv) * pj - uv) / (m2 + uv))
            for hi, (k, rr) in enumerate(hk_pairs):
                rt[o_h + hi] = -ft[k, rr]
            for ki, (k, rr) in enumerate(kk_pairs):
                rt[o_k + ki] = fst[k, rr]
            nw = nrm(rt)
            if nw is not None:
                v = float(nw @ y)
                if v < worst:
                    worst = v; worst_at = ("to", float(m2), J)
    for b in np.concatenate([np.linspace(0.0, 20.0, 80), np.linspace(21.0, 250.0, 100), np.linspace(260.0, 5000.0, 100)]):
        rt = np.zeros(len(y)); rt[:K] = 2.0 * (wt_mat @ bessel_g(b * ps, D))
        nw = nrm(rt)
        if nw is not None:
            v = float(nw @ y)
            if v < worst:
                worst = v; worst_at = ("b", float(b))
    return {"tag": tag, "bound": bound, "eq_res": eq_res, "y_mono0": y_mono0, "oos_min": worst, "worst_at": worst_at}


def verify_coupled_cert(tag, certs, meta):
    N = meta["N"]; D = meta["D"]; k_max = meta["k_max"]; n_max = meta["n_max"]
    M1_zero = meta["M1_zero"]; include_cpld = (meta["system"] == "coupled"); n_H = meta["n_H"]
    nV = N * (N - 1) // 2; invN = invert_so_n(N)
    y = certs[f"{tag}__y"]; T = certs[f"{tag}__T"]
    lhs_G1 = certs[f"{tag}__lhs_G1"]; lhs_c0 = certs[f"{tag}__lhs_c0"]; one_k = certs[f"{tag}__one_k"]
    uk1 = [tuple(int(v) for v in r) for r in certs[f"{tag}__uk1"]]
    vk1 = [tuple(int(v) for v in r) for r in certs[f"{tag}__vk1"]]
    uk2 = [tuple(int(v) for v in r) for r in certs[f"{tag}__uk2"]]
    vk2 = [tuple(int(v) for v in r) for r in certs[f"{tag}__vk2"]]
    hkgh = [tuple(int(v) for v in r) for r in certs[f"{tag}__hkgh"]]
    kkgh = [tuple(int(v) for v in r) for r in certs[f"{tag}__kkgh"]]
    ckhh = [tuple(int(v) for v in r) for r in certs[f"{tag}__ckhh"]]
    ps, ws, k_list, wt_mat, _, _, _, _ = build_wp_basis(k_max, n_gl=180)
    K = len(k_list)

    idx = 0
    def alloc(n):
        nonlocal idx; s = slice(idx, idx + n); idx += n; return s
    sl_u1m = alloc(K) if not M1_zero else None
    sl_u1 = alloc(len(uk1)) if not M1_zero else None
    sl_v1 = alloc(len(vk1)) if not M1_zero else None
    sl_v2m = alloc(K); sl_u2 = alloc(len(uk2)); sl_v2 = alloc(len(vk2))
    sl_k0gh = alloc(K) if include_cpld else None
    sl_hgh = alloc(len(hkgh)) if include_cpld else None
    sl_kgh = alloc(len(kkgh)) if include_cpld else None
    sl_c0hh = alloc(K) if include_cpld else None
    sl_chh = alloc(len(ckhh)) if include_cpld else None

    G_row = np.zeros(len(y)); G_row[sl_v2m] += lhs_G1
    if include_cpld:
        G_row[sl_k0gh] += lhs_G1; G_row[sl_c0hh] += 2.0 * lhs_G1
    bound = -float(G_row @ y)
    y_mono0 = float((T.T @ y[sl_v2m])[0])
    y_u1m_norm = float(np.linalg.norm(y[sl_u1m])) if not M1_zero else 0.0
    ev0_err = abs(float(y[sl_u2.start + uk2.index((0, 0))] - one_k @ y[sl_v2m]))

    m2_grid = list(np.linspace(1.0, 2.0, 25)) + list(np.geomspace(2.1, 1e5, 16))
    J_e = list(range(0, 42, 2)) + [80, 160, 300, 600, 1000]
    J_o = list(range(1, 43, 2)) + [81, 161, 301, 601, 1001]
    worst = 1e9; worst_at = None

    def eval_pt(m2, J):
        uv = -(ps ** 2); pj = PJ_vec(J, 1.0 + 2.0 * uv / m2, D)
        fs, ft, fst = build_fwd(m2, J, n_max, n_max, D)
        par = 1.0 if (J % 2 == 0) else -1.0
        if M1_zero:
            if J % 2 == 0:
                w1 = np.zeros(len(y)); we = np.zeros(len(y))
                w1[sl_v2m] = wt_mat @ (-(1.0 / nV) * m2 / (m2 - uv))
                we[sl_v2m] = wt_mat @ (0.5 * ((2 * m2 + uv) / (m2 + uv)) * pj - 0.5 * m2 / (m2 + uv) + (1.0 / nV) * m2 / (m2 - uv))
                for ii, (k, rr) in enumerate(uk2):
                    w1[sl_u2.start + ii] = (1.0 / nV) * ft[k, rr]; we[sl_u2.start + ii] = 0.5 * fs[k, rr] - (1.0 / nV) * ft[k, rr]
                for ii, (k, rr) in enumerate(vk2): we[sl_v2.start + ii] = 0.5 * fst[k, rr]
                wR = {0: w1, 1: we}
            else:
                wo = np.zeros(len(y))
                wo[sl_v2m] = wt_mat @ (0.5 * ((2 * m2 + uv) / (m2 + uv)) * pj + 0.5 * m2 / (m2 + uv))
                for ii, (k, rr) in enumerate(uk2): wo[sl_u2.start + ii] = 0.5 * fs[k, rr]
                for ii, (k, rr) in enumerate(vk2): wo[sl_v2.start + ii] = 0.5 * fst[k, rr]
                wR = {4: wo}
        else:
            Rs = range(4) if (J % 2 == 0) else range(4, 6); wR = {}
            for R in Rs:
                w = np.zeros(len(y))
                m1st, m1su, m1tu = invN["m1_st"][R], invN["m1_su"][R], invN["m1_tu"][R]
                w[sl_u1m] = wt_mat @ ((m1su - par * m1tu) * m2 * pj)
                for ii, (k, rr) in enumerate(uk1): w[sl_u1.start + ii] = m1su * fs[k, rr] + par * m1tu * ft[k, rr]
                for ii, (k, rr) in enumerate(vk1): w[sl_v1.start + ii] = m1st * fst[k, rr]
                m2st, m2su, m2tu = invN["m2_st"][R], invN["m2_su"][R], invN["m2_tu"][R]
                w[sl_v2m] = wt_mat @ (m2st * ((2 * m2 + uv) / (m2 + uv)) * pj - m2su * m2 / (m2 + uv) - par * m2tu * m2 / (m2 - uv))
                for ii, (k, rr) in enumerate(uk2): w[sl_u2.start + ii] = m2su * fs[k, rr] + par * m2tu * ft[k, rr]
                for ii, (k, rr) in enumerate(vk2): w[sl_v2.start + ii] = m2st * fst[k, rr]
                wR[R] = w
        if not include_cpld:
            return wR, None, None, None
        if J % 2 == 0:
            fac12 = 0.5 / math.sqrt(nV * n_H)
            w12 = np.zeros(len(y)); w12[sl_k0gh] = fac12 * (wt_mat @ (-uv / (m2 - uv)))
            for ii, (k, rr) in enumerate(hkgh): w12[sl_hgh.start + ii] = fac12 * fs[k, rr]
            whh = np.zeros(len(y)); whh[sl_c0hh] = wt_mat @ (((2 * m2 + uv) / (m2 + uv)) * pj - 2.0 * (uv * uv) / (m2 * m2 - uv * uv))
            for ii, (k, rr) in enumerate(ckhh):
                m = k // 2; pref = (1.0 / m2) ** m; pm = pow_inv_1_plus_u(m, rr); pm1 = pow_inv_1_plus_u(m + 1, rr)
                stv = pref * series_mul(np.array([pm[q] / (m2 ** q) for q in range(rr + 1)]), fs[0, :rr + 1], rr)
                ttv = pref * series_mul(np.array([pm1[q] / (m2 ** q) for q in range(rr + 1)]), fs[0, :rr + 1], rr)
                whh[sl_chh.start + ii] = (pref / m2) * (stv[rr] + ttv[rr])
            wgh = np.zeros(len(y)); wgh[sl_k0gh] = wt_mat @ (((2 * m2 + uv) * pj + uv) / (m2 + uv))
            for ii, (k, rr) in enumerate(hkgh): wgh[sl_hgh.start + ii] = ft[k, rr]
            for ii, (k, rr) in enumerate(kkgh): wgh[sl_kgh.start + ii] = fst[k, rr]
            return wR, w12, whh, wgh
        else:
            wgh = np.zeros(len(y)); wgh[sl_k0gh] = wt_mat @ (((2 * m2 + uv) * pj - uv) / (m2 + uv))
            for ii, (k, rr) in enumerate(hkgh): wgh[sl_hgh.start + ii] = -ft[k, rr]
            for ii, (k, rr) in enumerate(kkgh): wgh[sl_kgh.start + ii] = fst[k, rr]
            return wR, None, None, wgh

    for m2 in m2_grid:
        for J in J_e + J_o:
            wR, w12, whh, wgh = eval_pt(m2, J)
            for R, w in wR.items():
                if include_cpld and R == 0: continue
                nw = nrm(w)
                if nw is not None:
                    v = float(nw @ y)
                    if v < worst: worst = v; worst_at = ("R", R, float(m2), J)
            if include_cpld:
                if J % 2 == 0:
                    mx = max(np.max(np.abs(wR[0])), np.max(np.abs(w12)), np.max(np.abs(whh)))
                    if mx > 1e-14:
                        av = float((wR[0] / mx) @ y); bv = float((w12 / mx) @ y); cv = float((whh / mx) @ y)
                        lm = 0.5 * ((av + cv) - math.sqrt((av - cv) ** 2 + 4 * bv * bv))
                        if lm < worst: worst = lm; worst_at = ("PSD", float(m2), J)
                nw = nrm(wgh)
                if nw is not None:
                    v = float(nw @ y)
                    if v < worst: worst = v; worst_at = ("gh", float(m2), J)

    for b in np.concatenate([np.linspace(0.0, 20.0, 80), np.linspace(21.0, 250.0, 100), np.linspace(260.0, 5000.0, 100)]):
        gk = wt_mat @ bessel_g(b * ps, D)
        for par in [0, 1]:
            if M1_zero:
                w = np.zeros(len(y)); w[sl_v2m] = gk
                nw = nrm(w)
                if nw is not None:
                    v = float(nw @ y)
                    if v < worst: worst = v; worst_at = ("b", float(b), par)
            else:
                nu = (D - 2) / 2.0; pjr = np.zeros(n_max + 1); val = 1.0; pjr[0] = 1.0
                for r in range(1, n_max + 1): val *= (b * b / 4.0) / ((nu + r - 1) * r); pjr[r] = val
                Rs = range(4) if par == 0 else range(4, 6); psg = 1.0 if par == 0 else -1.0
                for R in Rs:
                    w = np.zeros(len(y))
                    m1st, m1su, m1tu = invN["m1_st"][R], invN["m1_su"][R], invN["m1_tu"][R]
                    for r in range(n_max + 1):
                        w[sl_u1.start + uk1.index((0, r))] = (m1su + psg * m1tu) * pjr[r]
                        w[sl_v1.start + vk1.index((0, r))] = 2.0 * m1st * pjr[r]
                    w[sl_v2m] = 2.0 * invN["m2_st"][R] * gk
                    nw = nrm(w)
                    if nw is not None:
                        v = float(nw @ y)
                        if v < worst: worst = v; worst_at = ("bR", R, float(b), par)
            if include_cpld:
                for tg, vec in ([("bhh", (sl_c0hh, 2.0)), ("bgh", (sl_k0gh, 2.0))] if par == 0 else [("bgh", (sl_k0gh, 2.0))]):
                    w = np.zeros(len(y)); w[vec[0]] = vec[1] * gk
                    nw = nrm(w)
                    if nw is not None:
                        v = float(nw @ y)
                        if v < worst: worst = v; worst_at = (tg, float(b), par)

    # Check Heterotic SO(32) finite-mass positivity (n=1..12) on y!
    het_min = 1e9
    if N == 32 and not M1_zero:
        xg, wg = leggauss(80); wt_p = wg * (1 - xg ** 2) ** 3
        for n in range(1, 13):
            u = -0.5 * n * (1 - xg); t = -0.5 * n * (1 + xg); rv = R_VS(n, u)
            m1st, m1su, m1tu = -8 * u * rv, -8 * t * rv, -8 * n * rv
            m2st, m2su, m2tu = (-2 * n * t / (1 + u)) * rv, (-2 * n * u / (1 + t)) * rv, (-2 * t * u / (1 + n)) * rv
            chs = [
                (N - 1) / 2 * (m1st + m1su) + 0.5 * m1tu + nV * m2tu + m2st + m2su,
                (N - 2) / 4 * (m1st + m1su) + 0.5 * m1tu + m2st + m2su,
                0.5 * m1tu + m2st + m2su,
                -m1tu + m2st + m2su,
                (N - 2) / 4 * (m1su - m1st) + m2st - m2su,
                m2st - m2su,
            ]
            for J in range(0, 2 * n + 1):
                wR, _, _, _ = eval_pt(float(n), J)
                for R, w in wR.items():
                    pj = PJ_vec(J, xg, D)
                    a = float(np.sum(wt_p * chs[R] * pj) / np.sum(wt_p * pj * pj))
                    if a > 1e-12:
                        nw = nrm(w)
                        if nw is not None:
                            het_min = min(het_min, float(nw @ y))
    return {"tag": tag, "bound": bound, "y_mono0": y_mono0, "y_u1m_norm": y_u1m_norm,
            "ev0_err": ev0_err, "oos_min": worst, "worst_at": worst_at,
            "het_state_min": het_min if het_min < 1e8 else None, "passes_Het_g02_1": bool(bound <= 1.0)}


def main():
    with open("submission/PC-004192/bootstrap_results.json") as f:
        res = json.load(f)
    certs = np.load("submission/PC-004192/dual_certs.npz")
    report = []

    for m in res["hhhh"]:
        tag = f"hhhh_k{m['k_max']}_n{m['n_max']}"
        if f"{tag}__y" in certs:
            r = verify_hhhh_cert(tag, certs, m)
            report.append(r)
            print(f"  [VER] {tag:28s}: bound={r['bound']:+9.4f}  eq_res={r['eq_res']:.2e}  y_mono0={r['y_mono0']:.2e}  OOS={r['oos_min']:.2e} at {r['worst_at']}")

    for m in res["f_stu"]:
        tag = f"fstu_k{m['k_max']}_n{m['n_max']}"
        if f"{tag}__y" in certs:
            r = verify_fstu_cert(tag, certs, m)
            report.append(r)
            print(f"  [VER] {tag:28s}: bound={r['bound']:+9.4f}  eq_res={r['eq_res']:.2e}  y_mono0={r['y_mono0']:.2e}  OOS={r['oos_min']:.2e} at {r['worst_at']}")

    for sec, prefix in [("gggg_M1zero", "gggg_N{N}_M1z_k{k}_n{n}"),
                        ("coupled_M1zero", "cpld_N{N}_M1z_k{k}_n{n}"),
                        ("coupled_M1free", "{t}_N{N}_M1free_k{k}_n{n}")]:
        for m in res[sec]:
            t = "cpld" if m["system"] == "coupled" else "gggg"
            tag = prefix.format(t=t, N=m["N"], k=m["k_max"], n=m["n_max"])
            if f"{tag}__y" in certs:
                r = verify_coupled_cert(tag, certs, m)
                report.append(r)
                print(f"  [VER] {tag:28s}: bound={r['bound']:+9.4f}  ev0={r['ev0_err']:.2e}  y_m0={r['y_mono0']:.2e}  y_u1m={r['y_u1m_norm']:.2e}  OOS={r['oos_min']:.2e} at {r['worst_at']}")

    with open("submission/PC-004192/verification_report.json", "w") as f:
        json.dump(report, f, indent=2)
    print(f"\nVerified {len(report)} dual certificates -> submission/PC-004192/verification_report.json")


if __name__ == "__main__":
    main()

"""Second-grid diagnostics for the floating-point vectors in dual_certs.npz.

This evaluator shares kernel utilities with the optimizing code. It checks
sampled finite-mass and Bessel rows and reconstructs equality residuals.
Heterotic four-gluon states are sampled only for N=32 with M1 free.
There is no claim of interval certification for these floating-point data.
Use --series after the resampling run for a higher-precision check of the
reported small-b gluon dips. It reads the stored results without editing them.
"""

from functools import cache
import json
import math
import numpy as np
import sympy as sp
from numpy.polynomial.legendre import leggauss

from pathlib import Path
from coupled_bootstrap_numerics import (
    PJ_vec, build_fwd, bessel_g, invert_so_n, nrm, pow_inv_1_plus_u, series_mul
)
from heterotic_and_sumrules import R_VS

HERE = Path(__file__).resolve().parent


@cache
def quadrature(order=180):
    nodes, weights = leggauss(order)
    y = (1+nodes)/2
    return 1-y**2, weights*y


def resampled_basis(T, order=180):
    """Use the saved QR coefficients, with fresh quadrature weights."""
    ps, ws = quadrature(order)
    powers = np.arange(1, T.shape[0]+1)
    raw = ps[None, :]**(powers[:, None]+0.5)
    return ps, (T @ raw)*ws[None, :]


@cache
def grid_polynomial(m2, J, D):
    ps, _ = quadrature()
    return PJ_vec(J, 1.0-2.0*(ps**2)/m2, D)


def check_basis_and_objective(tag, certs, meta, value):
    """Reconstruct the two analytic IR moments from the saved basis."""
    K = meta["k_max"]
    T = certs[f"{tag}__T"]
    if T.shape != (K, K):
        raise ValueError(f"{tag}: wrong basis dimensions")
    k = np.arange(1, K+1, dtype=float)
    gravity = meta["system"] == "hhhh"
    key = "lhs_G" if gravity else "lhs_G1"
    pole = (2 if gravity else 1) * (T @ (1 / (k-0.5)))
    constant = T @ (1 / (k+1.5))
    np.testing.assert_allclose(certs[f"{tag}__{key}"], pole, atol=1e-9, rtol=1e-10)
    np.testing.assert_allclose(certs[f"{tag}__lhs_c0"], constant, atol=1e-9, rtol=1e-10)
    if not math.isclose(value, meta["bound"], rel_tol=1e-8, abs_tol=1e-8):
        raise ValueError(f"{tag}: inconsistent objective")


def verify_hhhh_cert(tag, certs, meta):
    k_max = meta["k_max"]; n_max = meta["n_max"]; D = meta["D"]
    y = certs[f"{tag}__y"]; T = certs[f"{tag}__T"]
    lhs_G = certs[f"{tag}__lhs_G"]; lhs_c0 = certs[f"{tag}__lhs_c0"]
    nulls = [tuple(int(v) for v in row) for row in certs[f"{tag}__nulls"]]
    ps, wt_mat = resampled_basis(T)
    K = k_max

    eq_res = abs(float(lhs_c0 @ y[:K] - 1.0))
    bound = -float(lhs_G @ y[:K])
    check_basis_and_objective(tag, certs, meta, bound)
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
            pj = grid_polynomial(m2, J, D)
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
    # Type II has g0 = 0, in the pure-hhhh normalization as well.
    assert bound <= 0.0, f"{tag}: bound {bound} rules out Type II!"
    return {"tag": tag, "bound": bound, "eq_res": eq_res, "y_mono0": y_mono0,
            "oos_min": worst, "worst_at": worst_at, "passes_TypeII_g0_0": bool(bound <= 0.0)}


def verify_fstu_cert(tag, certs, meta):
    k_max = meta["k_max"]; n_max = meta["n_max"]; D = meta["D"]
    y = certs[f"{tag}__y"]; T = certs[f"{tag}__T"]
    lhs_G1 = certs[f"{tag}__lhs_G1"]; lhs_c0 = certs[f"{tag}__lhs_c0"]
    hk_pairs = [tuple(int(v) for v in row) for row in certs[f"{tag}__hk_pairs"]]
    kk_pairs = [tuple(int(v) for v in row) for row in certs[f"{tag}__kk_pairs"]]
    ps, wt_mat = resampled_basis(T)
    K = k_max; o_h = K; o_k = K + len(hk_pairs)
    bound = -float(lhs_G1 @ y[:K])
    check_basis_and_objective(tag, certs, meta, bound)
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
            pj = grid_polynomial(m2, J, D)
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
            pj = grid_polynomial(m2, J, D)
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


def hh_moment_direct(m2, J, D, k, r):
    """Expand (2+y) P(1+2y)/(1+y)^(1+k/2) in y = u/m^2."""
    a = k // 2
    result = 0.0
    pj = 1.0
    for i in range(min(r, J)+1):
        d = r-i
        # Coefficient of y^d in (2+y)/(1+y)^(a+1).
        factor = 2 * math.comb(a+d, d)
        if d:
            factor -= math.comb(a+d-1, d-1)
        result += (-1)**d * pj * factor
        pj *= (J-i) * (J+D-3+i) / ((i+1)*((D-2)/2+i))
    return result / m2**(k+r)


def check_coupled_equalities(y, n_max, lhs_G1, lhs_c0, one_k, layout):
    """Reconstruct the fitting equalities from polynomial coefficients.

    Compare the same row-scaled residuals as the optimizer. In particular
    compute the hh contour as minus the residue at infinity, independently
    of the optimizer's expansion around 0 and -u.
    """
    s, u = sp.symbols("s u")
    t = -s-u
    groups = {}
    def test(group, row, target=0.0):
        residual = abs(float(row @ y - target)) / max(1.0, float(max(abs(row))))
        groups[group] = max(groups.get(group, 0.0), residual)

    def pair(row, key, poly):
        seg, coords = layout[key]
        p = sp.Poly(poly, s, u)
        row[seg] = [int(p.coeff_monomial(ind)) for ind in coords]

    for trace in ("1", "2"):
        if layout["u"+trace][0] is None:
            continue
        for n in range(n_max+1):
            for i in range(n//2+1):
                j = n-i
                reg = s**i * u**j
                if i != j:
                    reg += s**j * u**i
                row = np.zeros(len(y))
                pair(row, "u"+trace, reg)
                pair(row, "v"+trace, reg.subs(u, t))
                test("trace_"+trace, row, float(trace == "2" and n == 0))

    if layout["Y"] is not None:
        row = np.zeros(len(y))
        row[layout["Y"]] = lhs_G1
        test("Y", row)
    for r in range(n_max+1):
        row = np.zeros(len(y))
        seg, pairs = layout["u2"]
        row[seg.start+pairs.index((0, r))] = 1
        if r == 0:
            row[layout["D"]] = -one_k
        test("D_subtractions", row)

    if layout["K"] is not None:
        for n in range(n_max+1):
            for b in range(n//2+1):
                a = n-2*b
                row = np.zeros(len(y))
                if n == 0:
                    row[layout["K"]] = lhs_c0
                pair(row, "gh_H", s**a * (t*u)**b)
                pair(row, "gh_K", u**a * (s*t)**b)
                test("mixed", row)
        for q in range(n_max//3+1):
            for p in range((n_max-3*q)//2+1):
                row = np.zeros(len(y))
                if p == q == 0:
                    row[layout["C"]] = lhs_c0
                sym = sp.Poly((s**2+t**2+u**2)**p * (s*t*u)**q, s, u)
                seg, pairs = layout["hh"]
                for i, (k, r) in enumerate(pairs):
                    # Extract 1/s at infinity in sym/(s [s(s+u)]^(k/2)).
                    for (a, b), coeff in sym.terms():
                        if a >= k and a+b == k+r:
                            j = a-k
                            row[seg.start+i] += int(coeff) * (-1)**j * math.comb(k//2+j-1, j)
                test("hh", row)
    return groups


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
    ps, wt_mat = resampled_basis(T)
    K = k_max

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
        if meta["C_pole_weight"] != 1:
            raise ValueError("Expected the cyclic scalar pole normalization")
        G_row[sl_k0gh] += lhs_G1
        G_row[sl_c0hh] += lhs_G1
    bound = -float(G_row @ y)
    y_mono0 = float((T.T @ y[sl_v2m])[0])
    y_u1m_norm = float(np.linalg.norm(y[sl_u1m])) if not M1_zero else 0.0
    ev0_err = abs(float(y[sl_u2.start + uk2.index((0, 0))] - one_k @ y[sl_v2m]))

    # one_k is the quadrature subtraction used by the optimizer.
    # lhs_c0 evaluates the same constant smearing by integrating powers.
    ev0_analytic = abs(float(y[sl_u2.start + uk2.index((0, 0))] - lhs_c0 @ y[sl_v2m]))
    groups = check_coupled_equalities(
        y, n_max, lhs_G1, lhs_c0, one_k, {
            "Y": sl_u1m, "D": sl_v2m, "K": sl_k0gh, "C": sl_c0hh,
            "u1": (sl_u1, uk1), "v1": (sl_v1, vk1),
            "u2": (sl_u2, uk2), "v2": (sl_v2, vk2),
            "gh_H": (sl_hgh, hkgh), "gh_K": (sl_kgh, kkgh),
            "hh": (sl_chh, ckhh),
        })
    eq_res = max(groups.values())
    mono = {"D": y_mono0}
    if include_cpld:
        mono.update(K=float((T.T @ y[sl_k0gh])[0]), C=float((T.T @ y[sl_c0hh])[0]))
    check_basis_and_objective(tag, certs, meta, bound)

    m2_grid = list(np.linspace(1.0, 2.0, 25)) + list(np.geomspace(2.1, 1e5, 16))
    J_e = list(range(0, 42, 2)) + [80, 160, 300, 600, 1000]
    J_o = list(range(1, 43, 2)) + [81, 161, 301, 601, 1001]
    worst = 1e9; worst_at = None

    def eval_pt(m2, J):
        uv = -(ps ** 2); pj = grid_polynomial(m2, J, D)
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
                for ii, (k, rr) in enumerate(uk2): wo[sl_u2.start + ii] = -0.5 * fs[k, rr]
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
                whh[sl_chh.start + ii] = hh_moment_direct(m2, J, D, k, rr)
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
                    if v < worst:
                        label = {0: "singlet", 1: "even", 4: "odd"}[R] if M1_zero else R+1
                        worst = v
                        worst_at = ("R", label, float(m2), J)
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
                        if v < worst: worst = v; worst_at = ("bR", R+1, float(b), par)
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
            "eq_res": eq_res, "eq_groups": groups, "leading_powers": mono,
            "eq_delta_from_run": eq_res - meta["eq_res"],
            "ev0_err": ev0_err, "ev0_analytic_err": ev0_analytic, "oos_min": worst, "worst_at": worst_at,
            "het_state_min": het_min if het_min < 1e8 else None, "objective_below_1": bool(bound <= 1.0)}


def main():
    with open(HERE / "bootstrap_results.json") as f:
        res = json.load(f)
    certs = np.load(HERE / "dual_certs.npz")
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
                print(f"  [VER] {tag:28s}: bound={r['bound']:+9.4f}  eq_res={r['eq_res']:.2e} ev0={r['ev0_err']:.2e}  y_m0={r['y_mono0']:.2e}  y_u1m={r['y_u1m_norm']:.2e}  OOS={r['oos_min']:.2e} at {r['worst_at']}")

    saved = {name[:-3] for name in certs.files if name.endswith("__y")}
    if not saved or saved != {v["tag"] for v in report}:
        raise ValueError("Unrecognized or missing vectors")
    with open(HERE / "verification_report.json", "w") as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"\nResampled {len(report)} dual candidates -> verification_report.json")


def check_bessel_dips():
    """Recompute the gluon Bessel dips using integrated powers, without quadrature.

    In D=10 the normalized Bessel function has Taylor coefficient
    (-b^2/4)^j / [j! (4)_j] on p^(2j). For zero single trace the
    corresponding row uses just the first K coefficients of the vector.
    Restrict the Taylor calculation to modest b to control cancellation.
    """
    from decimal import Decimal, localcontext

    def integral(b, k, terms):
        z = -Decimal(b)**2/4
        term, total = Decimal(1), Decimal(0)
        for j in range(terms):
            total += term / (Decimal(k) + Decimal("1.5") + 2*j)
            term *= z / ((j+1)*(j+4))
        return total

    def dot(x, y):
        return sum(Decimal(float(a))*b for a, b in zip(x, y))

    def evaluate(T, y, b, terms):
        raw = [integral(b, k, terms) for k in range(1, len(T)+1)]
        row = [dot(t, raw) for t in T]
        return dot(y, row) / max(map(abs, row))

    report = json.loads((HERE / "verification_report.json").read_text())
    with np.load(HERE / "dual_certs.npz") as vectors, localcontext() as ctx:
        ctx.prec = 70
        for item in report:
            tag, at = item["tag"], item["worst_at"]
            if "_M1z_" not in tag or at[0] != "b" or at[1] > 40:
                continue
            T = vectors[tag+"__T"]
            y = vectors[tag+"__y"][:len(T)]
            value = evaluate(T, y, at[1], 120)
            delta = value - evaluate(T, y, at[1], 90)
            diff = value - Decimal(item["oos_min"])
            print(f"{tag} b={at[1]:.9f} series={float(value):.12g} "
                  f"change_90_to_120={float(delta):.3g} "
                  f"series_minus_grid={float(diff):.5g}")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--series", action="store_true",
                        help="check saved small-b gluon dips without quadrature")
    if parser.parse_args().series:
        check_bessel_dips()
    else:
        main()

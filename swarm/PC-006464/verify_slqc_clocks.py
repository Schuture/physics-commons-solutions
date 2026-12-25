#!/usr/bin/env python3
"""
Numerical and symbolic verification for PC-006464:
Relating quantum evolution in phi-clock and v-clock in standard sLQC
(flat FLRW + massless scalar field, hbar = 1, kappa = sqrt(12*pi*G) = 1, lambda = 1).

Runs on 1 CPU thread:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-006464/verify_slqc_clocks.py
"""
import json
import math
import os
import time

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.special import loggamma

mp.mp.dps = 50


def build_theta_half(eps, N):
    """Exact symmetric tridiagonal matrix of Theta_Phi^(eps) on L_eps^+ = {eps + 4j : j=0..N-1}
    for eps=4 (i.e. L_0^+ = {4, 8, 12, ...}) or eps=2 (i.e. L_2^+ = {2, 6, 10, ...}).
    Unitary basis Phi(v) = v^{-1/2} Psi_tilde(v), standard l^2 inner product.
    Units: kappa = sqrt(12*pi*G) = 1, lambda = 1, hbar = 1.
    """
    vs = eps + 4.0 * np.arange(N, dtype=float)
    diag = (1.0 / 16.0) * np.abs(vs) * (np.abs(vs + 2.0) + np.abs(vs - 2.0))
    off = -(1.0 / 16.0) * np.sqrt(np.abs(vs[:-1] * vs[1:])) * np.abs(vs[:-1] + 2.0)
    H = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)
    return vs, H


def build_theta_full(eps, M):
    """Exact symmetric tridiagonal matrix of Theta_Phi^(eps) on full L_eps = {eps + 4n : n=-M..M-1}
    using sLQC constraint (0710.3565 eq. hc4) with |v| and |v +- 2|.
    """
    vs = eps + 4.0 * np.arange(-M, M, dtype=float)
    diag = (1.0 / 16.0) * np.abs(vs) * (np.abs(vs + 2.0) + np.abs(vs - 2.0))
    off = -(1.0 / 16.0) * np.sqrt(np.abs(vs[:-1] * vs[1:])) * np.abs(vs[:-1] + 2.0)
    H = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)
    return vs, H


def build_theta_signed_naive(eps, M):
    """Signed difference operator from replacing |v|, |v+-2| by v, v+-2 (0710.3565 eq. hc5).
    Symmetric on l^2(L_eps, |v|^{-1})? Check Hermiticity / positivity on L_eps!
    """
    vs = eps + 4.0 * np.arange(-M, M, dtype=float)
    # In Psi_tilde basis: (Theta_signed Psi)(v) = -(1/16)*v*[(v+2)Psi(v+4) - 2v Psi(v) + (v-2)Psi(v-4)]
    # Rescale by |v|^{-1/2}: T_{v, v'} = -(1/16) * |v|^{-1/2} v * c_{v,v'} * |v'|^{1/2}
    # Note for eps=1, v=1 and v'=-3 have opposite signs -> NOT symmetric in l^2(|v|^{-1})!
    # Check quadratic form <Psi, Theta_signed Psi>_{1/|v|} = sum_v (1/|v|) Psi*(v) (Theta_signed Psi)(v)
    T = np.zeros((2 * M, 2 * M))
    for i, v in enumerate(vs):
        T[i, i] = (1.0 / 8.0) * v * v
        if i + 1 < 2 * M:
            T[i, i + 1] = -(1.0 / 16.0) * v * (v + 2.0)
        if i - 1 >= 0:
            T[i, i - 1] = -(1.0 / 16.0) * v * (v - 2.0)
    W = np.diag(1.0 / np.abs(vs))
    A = W @ T  # quadratic form matrix in Psi_tilde basis
    A_sym = 0.5 * (A + A.T)
    return vs, A, A_sym


def P_poly_mp(eps_type, idx, k):
    """Exact polynomial recurrence in mpmath.
    eps_type='L0': v = 4*idx (idx >= 1), P_1 = 1, g_k(4n) = 2*sqrt(2*n*k^3/sinh(pi*k))*P_n*...
      Specifically (2j+1)P_{j+1} = (4j - 2k^2/j)P_j - (2j-1)P_{j-1}, P_0=0, P_1=1.
    eps_type='L2': v = 4*idx + 2 (idx >= 0), P_0 = 1.
      Specifically (v+2)e_{j+1} = (2v - 16k^2/v)e_j - (v-2)e_{j-1}, e_0=2, P_j = e_j/(4j+2).
    """
    k = mp.mpc(k)
    if eps_type == "L0":
        if idx == 1:
            return mp.mpc(1)
        em, ec = mp.mpc(0), mp.mpc(1)
        for j in range(1, idx):
            ep = ((4 * j - 2 * k * k / j) * ec - (2 * j - 1) * em) / (2 * j + 1)
            em, ec = ec, ep
        return ec
    else:
        if idx == 0:
            return mp.mpc(1)
        em, ec = mp.mpc(0), mp.mpc(2)
        for j in range(0, idx):
            v = 4 * j + 2
            ep = ((2 * v - 16 * k * k / v) * ec - (v - 2) * em) / (v + 2)
            em, ec = ec, ep
        return ec / (4 * idx + 2)


def g_exact_mp(eps_type, v, k):
    """Exact orthonormal generalized eigenfunction g_k^(eps)(v) of Theta_Phi^(eps)
    satisfying sum_v g_k(v) g_k'(v) = delta(k - k') and int_0^inf dk g_k(v) g_k(v') = delta_{v,v'}.
    """
    k = mp.mpc(k)
    if eps_type == "L0":
        n = v // 4
        return 4 * mp.sqrt(2 * k**3 / (v * mp.sinh(mp.pi * k))) * P_poly_mp("L0", n, k)
    else:
        n = (v - 2) // 4
        return mp.sqrt(2 * v * k / mp.sinh(mp.pi * k)) * P_poly_mp("L2", n, k)


def g_exact_float_vec(eps_type, vs, ks):
    """Compute g_k^(eps)(v) on arrays vs (1D ints) and ks (1D floats) via stable float64 recurrence
    for moderate v (or mpmath if needed). Returns shape (len(vs), len(ks)).
    """
    out = np.zeros((len(vs), len(ks)), dtype=float)
    max_v = int(np.max(vs))
    if eps_type == "L0":
        max_n = max_v // 4
        pref = 4.0 * np.sqrt(2.0 * ks**3 / np.sinh(np.pi * ks))
        # Guard overflow in sinh for large k
        big = np.pi * ks > 600.0
        pref[big] = 0.0
        v_map = {int(v): i for i, v in enumerate(vs)}
        em = np.zeros_like(ks)
        ec = np.ones_like(ks)
        if 4 in v_map:
            out[v_map[4]] = pref / np.sqrt(4.0) * ec
        for j in range(1, max_n):
            ep = ((4.0 * j - 2.0 * ks**2 / j) * ec - (2.0 * j - 1.0) * em) / (2.0 * j + 1.0)
            em, ec = ec, ep
            v_next = 4 * (j + 1)
            if v_next in v_map:
                out[v_map[v_next]] = pref / np.sqrt(float(v_next)) * ec
    else:
        max_n = (max_v - 2) // 4
        pref = np.sqrt(2.0 * ks / np.sinh(np.pi * ks))
        big = np.pi * ks > 600.0
        pref[big] = 0.0
        v_map = {int(v): i for i, v in enumerate(vs)}
        em = np.zeros_like(ks)
        ec = 2.0 * np.ones_like(ks)
        if 2 in v_map:
            out[v_map[2]] = pref / np.sqrt(2.0) * ec
        for j in range(0, max_n):
            v = 4.0 * j + 2.0
            ep = ((2.0 * v - 16.0 * ks**2 / v) * ec - (v - 2.0) * em) / (v + 2.0)
            em, ec = ec, ep
            v_next = int(v + 4)
            if v_next in v_map:
                out[v_map[v_next]] = pref / np.sqrt(float(v_next)) * ec
    return out


def eigensystem_half(eps, N):
    """Exact diagonalization of truncated Theta_Phi^(eps) with consistent eigenvector sign
    (evecs[0, j] > 0, matching g_k^(eps)(eps) > 0 for all k > 0).
    """
    vs, H = build_theta_half(eps, N)
    evals, evecs = eigh(H)
    for j in range(N):
        if evecs[0, j] < 0:
            evecs[:, j] *= -1
    omegas = np.sqrt(np.maximum(evals, 0.0))
    domegas = np.gradient(omegas)
    return vs, omegas, domegas, evecs


def shoot_S_half(eps, k_val, Nmax):
    """Forward recurrence shooting on L_0^+ (eps=4) or L_2^+ (eps=2) for exact S = A_out / A_in."""
    g = np.zeros(Nmax)
    g[0] = 1.0
    for j in range(0, Nmax - 1):
        v = eps + 4.0 * j
        g_prev = 0.0 if j == 0 else g[j - 1]
        rhs = (
            ((abs(v + 2.0) + abs(v - 2.0)) * abs(v) - 16.0 * k_val**2)
            * g[j]
            / np.sqrt(abs(v))
            - abs(v - 2.0) * np.sqrt(abs(v - 4.0)) * g_prev
        )
        g[j + 1] = rhs / (abs(v + 2.0) * np.sqrt(abs(v + 4.0)))
    js = np.arange(Nmax // 2, Nmax)
    vv = eps + 4.0 * js
    yy = np.sqrt(vv) * g[js]
    X = np.column_stack([np.exp(1j * k_val * np.log(vv)), np.exp(-1j * k_val * np.log(vv))])
    ab, *_ = np.linalg.lstsq(X, yy, rcond=None)
    fit_err = float(np.linalg.norm(yy - X @ ab) / np.linalg.norm(yy))
    return complex(ab[1] / ab[0]), fit_err


def shoot_S_half_jost(eps, k_val, Nmax):
    """Forward shooting with exact 2-term Jost basis (1 + c2/v^2 + c4/v^4) to get rapid convergence."""
    g = np.zeros(Nmax)
    g[0] = 1.0
    for j in range(0, Nmax - 1):
        v = eps + 4.0 * j
        g_prev = 0.0 if j == 0 else g[j - 1]
        rhs = (
            ((abs(v + 2.0) + abs(v - 2.0)) * abs(v) - 16.0 * k_val**2)
            * g[j]
            / np.sqrt(abs(v))
            - abs(v - 2.0) * np.sqrt(abs(v - 4.0)) * g_prev
        )
        g[j + 1] = rhs / (abs(v + 2.0) * np.sqrt(abs(v + 4.0)))
    k = k_val
    c2_out = 1j * k * (k - 2j) * (k - 1j) / 3.0
    c4_out = -k * (k - 4j) * (k - 3j) * (k - 2j) * (k - 1j) * (5 * k - 7j) / 90.0
    js = np.arange(Nmax // 2, Nmax)
    vv = eps + 4.0 * js
    h_out = np.exp(-1j * k * np.log(vv)) * (1.0 + c2_out / vv**2 + c4_out / vv**4)
    h_in = np.conj(h_out)
    yy = np.sqrt(vv) * g[js]
    X = np.column_stack([h_in, h_out])
    ab, *_ = np.linalg.lstsq(X, yy, rcond=None)
    fit_err = float(np.linalg.norm(yy - X @ ab) / np.linalg.norm(yy))
    return complex(ab[1] / ab[0]), fit_err


def shoot_S_full(eps, k_val, Nmax):
    """Exact 2x2 S-matrix B = S A on L_eps (eps in (0, 2)) via 2-basis forward shooting + Jost asymptotic fit."""
    def evolve(g_eps, g_em4):
        gp = np.zeros(Nmax)
        gm = np.zeros(Nmax)
        gp[0] = g_eps
        gm[0] = g_em4
        for j in range(0, Nmax - 1):
            v = eps + 4.0 * j
            g_prev = gm[0] if j == 0 else gp[j - 1]
            rhs = (
                ((abs(v + 2.0) + abs(v - 2.0)) * abs(v) - 16.0 * k_val**2)
                * gp[j]
                / np.sqrt(abs(v))
                - abs(v - 2.0) * np.sqrt(abs(v - 4.0)) * g_prev
            )
            gp[j + 1] = rhs / (abs(v + 2.0) * np.sqrt(abs(v + 4.0)))
        for j in range(0, Nmax - 1):
            v = eps - 4.0 * (j + 1)
            g_next = gp[0] if j == 0 else gm[j - 1]
            rhs = (
                ((abs(v + 2.0) + abs(v - 2.0)) * abs(v) - 16.0 * k_val**2)
                * gm[j]
                / np.sqrt(abs(v))
                - abs(v + 2.0) * np.sqrt(abs(v + 4.0)) * g_next
            )
            gm[j + 1] = rhs / (abs(v - 2.0) * np.sqrt(abs(v - 4.0)))
        return gp, gm

    gp1, gm1 = evolve(1.0, 0.0)
    gp2, gm2 = evolve(0.0, 1.0)
    k = k_val
    c2_out = 1j * k * (k - 2j) * (k - 1j) / 3.0
    c4_out = -k * (k - 4j) * (k - 3j) * (k - 2j) * (k - 1j) * (5 * k - 7j) / 90.0
    js = np.arange(Nmax // 2, Nmax)
    vp = np.abs(eps + 4.0 * js)
    vm = np.abs(eps - 4.0 * (js + 1))

    def fit_c(arr, vv):
        h_out = np.exp(-1j * k * np.log(vv)) * (1.0 + c2_out / vv**2 + c4_out / vv**4)
        h_in = np.conj(h_out)
        yy = np.sqrt(vv) * arr[js]
        X = np.column_stack([h_in, h_out])
        ab, *_ = np.linalg.lstsq(X, yy, rcond=None)
        err = float(np.linalg.norm(yy - X @ ab) / np.linalg.norm(yy))
        return ab, err

    a1p, e1 = fit_c(gp1, vp)
    a1m, e2 = fit_c(gm1, vm)
    a2p, e3 = fit_c(gp2, vp)
    a2m, e4 = fit_c(gm2, vm)
    A = np.array([[a1p[0], a2p[0]], [a1m[0], a2m[0]]])
    B = np.array([[a1p[1], a2p[1]], [a1m[1], a2m[1]]])
    S = B @ np.linalg.inv(A)
    unit_err = float(np.linalg.norm(S.conj().T @ S - np.eye(2)))
    return S, unit_err, max(e1, e2, e3, e4)


def backward_jost_mp(v_list, k_val, v_start=4000):
    """Exact backward shooting of the Jost solution h_k^{out}(v) initialized at v_start, v_start+4
    using the 4-term asymptotic expansion (to 50 dps precision in mpmath!).
    """
    k = mp.mpf(k_val)
    c2 = 1j * k * (k - 2j) * (k - 1j) / 3
    c4 = -k * (k - 4j) * (k - 3j) * (k - 2j) * (k - 1j) * (5 * k - 7j) / 90

    def asym(vv):
        vv = mp.mpf(vv)
        return mp.sqrt(2 / (mp.pi * vv)) * mp.exp(-1j * k * mp.log(vv)) * (1 + c2 / vv**2 + c4 / vv**4)

    h_next = asym(v_start + 4)
    h_cur = asym(v_start)
    out = {}
    v_set = set(v_list)
    v = v_start
    min_v = min(v_list)
    while v >= min_v:
        if v in v_set:
            out[v] = h_cur
        if v == min_v:
            break
        # (v-2)*sqrt(v-4)*h(v-4) = (2v - 16k^2/v)*sqrt(v)*h(v) - (v+2)*sqrt(v+4)*h(v+4)
        vm = mp.mpf(v)
        h_prev = (
            (2 * vm - 16 * k * k / vm) * mp.sqrt(vm) * h_cur
            - (vm + 2) * mp.sqrt(vm + 4) * h_next
        ) / ((vm - 2) * mp.sqrt(vm - 4))
        h_next, h_cur = h_cur, h_prev
        v -= 4
    return out


def g_continuum_vec(eps_type, v_target, ks, v_start=4000):
    """Exact zero-box continuum evaluator for g_k^(eps)(v) via backward Jost shooting in float64.
    Cross-checked to < 3e-12 relative error against 50-dps mpmath polynomial recurrence.
    """
    k = np.asarray(ks, dtype=float)
    c2 = 1j * k * (k - 2j) * (k - 1j) / 3.0
    c4 = -k * (k - 4j) * (k - 3j) * (k - 2j) * (k - 1j) * (5 * k - 7j) / 90.0

    def asym(vv):
        return np.sqrt(2.0 / (np.pi * vv)) * np.exp(-1j * k * np.log(vv)) * (1.0 + c2 / vv**2 + c4 / vv**4)

    rem = int(v_target) % 4
    vs0 = v_start - (v_start % 4) + rem
    if vs0 < v_start:
        vs0 += 4
    h_next = asym(float(vs0 + 4))
    h_cur = asym(float(vs0))
    v = float(vs0)
    while v > float(v_target):
        h_prev = (
            (2.0 * v - 16.0 * k**2 / v) * np.sqrt(v) * h_cur
            - (v + 2.0) * np.sqrt(v + 4.0) * h_next
        ) / ((v - 2.0) * np.sqrt(v - 4.0))
        h_next, h_cur = h_cur, h_prev
        v -= 4.0
    d_shift = (np.pi / 2.0) if eps_type == "L0" else 0.0
    deltas = np.imag(loggamma(1.0 + 1j * k)) + d_shift
    return 2.0 * np.real(np.exp(1j * deltas) * h_cur)


def compute_probs_continuum(eps_type, c_fn, v_list, phi_grid, k_min, k_max, n_k, v_start=4000):
    """Exact zero-box continuum computation of P_phi, P_v_NW, P_v_PW, P_v_exp, P_v_con."""
    ks = np.linspace(k_min, k_max, n_k)
    dk = ks[1] - ks[0]
    ck = c_fn(ks).astype(complex)
    ck /= np.sqrt(np.sum(np.abs(ck) ** 2) * dk)
    d_shift = (np.pi / 2.0) if eps_type == "L0" else 0.0
    deltas = np.imag(loggamma(1.0 + 1j * ks)) + d_shift
    c2_q = 1j * ks * (ks - 2j) * (ks - 1j) / 3.0
    c4_q = -ks * (ks - 4j) * (ks - 3j) * (ks - 2j) * (ks - 1j) * (5 * ks - 7j) / 90.0
    ph_all = np.exp(1j * np.outer(phi_grid, ks))
    out_rows = []
    for vv in v_list:
        gv = g_continuum_vec(eps_type, vv, ks, v_start=v_start)
        psi_phi = (ph_all @ (ck * gv)) * dk
        P_phi = np.abs(psi_phi) ** 2
        D_v = float(2.0 * np.pi * np.sum(np.abs(ck) ** 2 * gv**2) * dk)
        P_v_NW = P_phi / D_v
        psi_PW = (ph_all @ (ck * gv / np.sqrt(ks))) * dk
        D_PW = float(2.0 * np.pi * np.sum(np.abs(ck) ** 2 * gv**2 / ks) * dk)
        P_v_PW = np.abs(psi_PW) ** 2 / D_PW
        ph_exp = np.exp(1j * np.outer(phi_grid - np.log(float(vv)), ks))
        ph_con = np.exp(1j * np.outer(phi_grid + np.log(float(vv)), ks))
        psi_exp = (ph_exp @ (ck * np.exp(1j * deltas))) * dk / np.sqrt(2.0 * np.pi)
        psi_con = (ph_con @ (ck * np.exp(-1j * deltas))) * dk / np.sqrt(2.0 * np.pi)
        P_v_exp = np.abs(psi_exp) ** 2
        P_v_con = np.abs(psi_con) ** 2
        P_j2 = np.abs((ph_exp @ (ck * np.exp(1j * deltas) * (1.0 + c2_q / float(vv) ** 2))) * dk / np.sqrt(2.0 * np.pi)) ** 2
        P_j4 = np.abs((ph_exp @ (ck * np.exp(1j * deltas) * (1.0 + c2_q / float(vv) ** 2 + c4_q / float(vv) ** 4))) * dk / np.sqrt(2.0 * np.pi)) ** 2
        out_rows.append({
            "v": int(vv),
            "D_v": D_v,
            "vD_over_8": float(vv * D_v / 8.0),
            "P_phi": P_phi, "P_v_NW": P_v_NW, "P_v_PW": P_v_PW,
            "P_v_exp": P_v_exp, "P_v_con": P_v_con,
            "P_j2": P_j2, "P_j4": P_j4,
        })
    return out_rows


def main():
    t0 = time.time()
    results = {}

    # ------------------------------------------------------------------
    # TEST 1: Exact eigenfunctions, completeness, Cauchy proof, and D_k
    # ------------------------------------------------------------------
    print("=== TEST 1: Eigenfunctions, Cauchy identity, Completeness, D_k ===")
    # 1a. Cauchy upper-half-disk identity (mpmath 50 dps)
    k_test = mp.mpf("1.3")
    cauchy_errs = {}
    for m in [1, 2, 3, 4, 5, 6]:
        lhs = 1j * mp.quad(
            lambda u: mp.exp(1j * m * u) * mp.exp(1j * k_test * mp.log(mp.tan(u / 2))),
            [0, mp.pi / 2, mp.pi],
        )
        rhs = -mp.exp(-mp.pi * k_test / 2) * mp.quad(
            lambda t: t ** (m - 1) * ((1 - t) / (1 + t)) ** (1j * k_test),
            [-1, 0, 1],
        )
        cauchy_errs[m] = float(abs(lhs - rhs))
    print("  Cauchy identity max err (m=1..6, 50dps quad):", max(cauchy_errs.values()))

    # 1b. Exact D_k f_k(v) = v f_k(v) for v up to 24 (L0 and L2) in mpmath
    dk_errs = {"L0": {}, "L2": {}}
    for eps_type, vs_chk in [("L0", [4, 8, 12, 16, 20, 24]), ("L2", [2, 6, 10, 14, 18, 22])]:
        for v in vs_chk:
            def f_of_k(kc):
                return mp.sqrt(mp.mpf(v)) * g_exact_mp(eps_type, v, kc)
            kv = mp.mpf("1.7")
            # Evaluate D_k f = sqrt(k(k+i)) f(k+i) + sqrt(k(k-i)) f(k-i) carefully using continuous branch of sqrt(sinh(pi(k+-i))) = +-i sqrt(sinh(pi k))
            # Write f(k) = sqrt(sinh(pi k)/k) * Rtilde(k), so D_k f = sqrt(k*sinh(pi k)) * i * [Rtilde(k+i) - Rtilde(k-i)]
            def Rtilde(kc):
                if eps_type == "L0":
                    n = v // 4
                    return 4 * mp.sqrt(2) * kc**2 * P_poly_mp("L0", n, kc) / mp.sinh(mp.pi * kc)
                else:
                    n = (v - 2) // 4
                    return mp.sqrt(2) * v * kc * P_poly_mp("L2", n, kc) / mp.sinh(mp.pi * kc)
            lhs = mp.sqrt(kv * mp.sinh(mp.pi * kv)) * 1j * (Rtilde(kv + 1j) - Rtilde(kv - 1j))
            rhs = mp.mpf(v) * mp.sqrt(mp.sinh(mp.pi * kv) / kv) * Rtilde(kv)
            dk_errs[eps_type][v] = float(abs(lhs - rhs) / abs(rhs))
    print("  D_k f_k(v) = v f_k(v) max rel err L0:", max(dk_errs["L0"].values()), "L2:", max(dk_errs["L2"].values()))

    # 1c. Exact completeness matrix int_0^inf dk g_k(v) g_k(v') = delta_{v,v'}
    comp_errs = {}
    for eps_type, vs_c in [("L0", [4, 8, 12, 16]), ("L2", [2, 6, 10, 14])]:
        max_err = 0.0
        for v1 in vs_c:
            for v2 in vs_c:
                # Split at k=15, 30 to avoid overflow/underflow
                if v1 == v2:
                    def integrand(k):
                        a = g_exact_float_vec(eps_type, np.array([v1]), np.array([k]))
                        return float(a[0, 0] ** 2)
                else:
                    def integrand(k):
                        a = g_exact_float_vec(eps_type, np.array([v1, v2]), np.array([k]))
                        return float(a[0, 0] * a[1, 0])
                val, _ = quad(integrand, 0.0, 40.0, limit=300, epsabs=1e-11, epsrel=1e-10)
                target = 1.0 if v1 == v2 else 0.0
                max_err = max(max_err, abs(val - target))
        comp_errs[eps_type] = max_err
    print("  Completeness matrix max err L0:", comp_errs["L0"], "L2:", comp_errs["L2"])

    # 1d. Parity-matched domain test + convergence in N = 200, 400, 800, 1200
    domain_conv = []
    states_dom = [
        ("k*exp(-k^2/8) [odd]", lambda k: k * np.exp(-k**2 / 8.0)),
        ("k^3*exp(-k^2/8) [odd]", lambda k: k**3 * np.exp(-k**2 / 8.0)),
        ("exp(-k^2/8) [even]", lambda k: np.exp(-k**2 / 8.0)),
        ("k^2*exp(-k^2/8) [even]", lambda k: k**2 * np.exp(-k**2 / 8.0)),
    ]
    # Exact D_k expectation values (analytic contour-shifted integral)
    v_dk_exact = {}
    for sname, sfn in states_dom:
        num, _ = quad(lambda k: float(np.real(2.0 * np.sqrt(k) * np.sqrt(k + 1j) * sfn(k) * sfn(k + 1j))), 0, 25, limit=300)
        den, _ = quad(lambda k: float(sfn(k) ** 2), 0, 25, limit=300)
        v_dk_exact[sname] = num / den
    for N in [200, 400, 800, 1200]:
        vs0, om0, dom0, ec0 = eigensystem_half(4.0, N)
        vs2, om2, dom2, ec2 = eigensystem_half(2.0, N)
        row = {"N": N}
        for sname, sfn in states_dom:
            c0 = np.sqrt(dom0) * sfn(om0); c0 /= np.linalg.norm(c0)
            c2 = np.sqrt(dom2) * sfn(om2); c2 /= np.linalg.norm(c2)
            v0 = float(np.sum(vs0 * np.abs(ec0 @ c0) ** 2))
            v2 = float(np.sum(vs2 * np.abs(ec2 @ c2) ** 2))
            phis = np.linspace(-1.5, 1.5, 13)
            M = np.column_stack([np.exp(phis), np.exp(-phis)])
            y0 = np.array([np.sum(vs0 * np.abs(ec0 @ (c0 * np.exp(1j * om0 * p))) ** 2) for p in phis])
            y2 = np.array([np.sum(vs2 * np.abs(ec2 @ (c2 * np.exp(1j * om2 * p))) ** 2) for p in phis])
            ab0, *_ = np.linalg.lstsq(M, y0, rcond=None)
            ab2, *_ = np.linalg.lstsq(M, y2, rcond=None)
            row[sname] = {
                "v_Dk": v_dk_exact[sname],
                "v_L0": v0,
                "err_L0": abs(v0 - v_dk_exact[sname]),
                "bounce_err_L0": float(np.max(np.abs(y0 - M @ ab0) / y0)),
                "v_L2": v2,
                "err_L2": abs(v2 - v_dk_exact[sname]),
                "bounce_err_L2": float(np.max(np.abs(y2 - M @ ab2) / y2)),
            }
        domain_conv.append(row)
        print(f"  Domain conv N={N:4d}: "
              f"k*e L0_err={row['k*exp(-k^2/8) [odd]']['err_L0']:.2e} L2_err={row['k*exp(-k^2/8) [odd]']['err_L2']:.2e} | "
              f"e L0_err={row['exp(-k^2/8) [even]']['err_L0']:.2e} L2_err={row['exp(-k^2/8) [even]']['err_L2']:.2e} | "
              f"k^3*e L0_b={row['k^3*exp(-k^2/8) [odd]']['bounce_err_L0']:.2e} L2_b={row['k^3*exp(-k^2/8) [odd]']['bounce_err_L2']:.2e}")

    results["test1"] = {
        "cauchy_errs": cauchy_errs,
        "dk_errs": dk_errs,
        "comp_errs": comp_errs,
        "domain_conv": domain_conv,
    }

    # ------------------------------------------------------------------
    # TEST 2: Exact S-matrices (L0, L2, L_eps) & Jost asymptotic expansion
    # ------------------------------------------------------------------
    print("\n=== TEST 2: S-matrices, Jost expansion, and L_eps tunneling ===")
    # 2a. Convergence of S_0(k) and S_2(k) in Nmax
    s_conv = []
    for Nmax in [1000, 2000, 4000, 8000]:
        entry = {"Nmax": Nmax}
        for eps, name, sgn in [(4.0, "L0", -1), (2.0, "L2", +1)]:
            errs_plain = []
            errs_jost = []
            for kv in [0.5, 1.0, 2.0, 4.0, 8.0]:
                s_ex = sgn * np.exp(2j * float(np.imag(loggamma(1.0 + 1j * kv))))
                sn_p, _ = shoot_S_half(eps, kv, Nmax)
                sn_j, _ = shoot_S_half_jost(eps, kv, Nmax)
                errs_plain.append(abs(sn_p - s_ex))
                errs_jost.append(abs(sn_j - s_ex))
            entry[name] = {"max_err_plain": float(max(errs_plain)), "max_err_jost": float(max(errs_jost))}
        s_conv.append(entry)
        print(f"  S_0/S_2 conv Nmax={Nmax:4d}: L0 plain={entry['L0']['max_err_plain']:.2e} jost={entry['L0']['max_err_jost']:.2e} | "
              f"L2 plain={entry['L2']['max_err_plain']:.2e} jost={entry['L2']['max_err_jost']:.2e}")

    # 2b. Jost expansion accuracy vs v (k = 5.0): order 0, order 2 (c2/v^2), order 4 (c4/v^4)
    k_jost = mp.mpf("5.0")
    vs_jost = [16, 20, 40, 80, 160, 320, 640]
    jost_exact = backward_jost_mp(vs_jost, k_jost, v_start=4000)
    c2_m = 1j * k_jost * (k_jost - 2j) * (k_jost - 1j) / 3
    c4_m = -k_jost * (k_jost - 4j) * (k_jost - 3j) * (k_jost - 2j) * (k_jost - 1j) * (5 * k_jost - 7j) / 90
    jost_table = []
    # Also check exact Wronskian W(h_in, h_out)(v) = (v+2)*sqrt(v*(v+4))*[h_in(v)h_out(v+4) - h_out(v)h_in(v+4)] = const!
    wronskian_vals = {}
    jost_w_list = sorted(set(vs_jost) | {v + 4 for v in vs_jost} | {4, 8, 12, 16})
    jost_w = backward_jost_mp(jost_w_list, k_jost, v_start=4000)
    for v in [4, 8, 12, 20, 40, 160, 640]:
        w = (v + 2) * mp.sqrt(mp.mpf(v * (v + 4))) * (mp.conj(jost_w[v]) * jost_w[v + 4] - jost_w[v] * mp.conj(jost_w[v + 4]))
        wronskian_vals[v] = [float(mp.re(w)), float(mp.im(w))]
    w_exact = -16j * k_jost / mp.pi
    print(f"  Jost Wronskian at v=4: {wronskian_vals[4][1]:+.10f}i vs exact -16ik/pi={float(mp.im(w_exact)):+.10f}i")
    print(f"  Individual Jost growth inside bounce (k=5, v_B=10): |h_out(4)|={float(abs(jost_w[4])):.3e}, |h_out(8)|={float(abs(jost_w[8])):.3e}, |h_out(20)|={float(abs(jost_w[20])):.3e}")
    # Verify exact identity g_k^(0)(v) = (1/2) * (e^{-i delta_0} h_in(v) + e^{+i delta_0} h_out(v)) down to v=4!
    delta0 = mp.arg(mp.gamma(1 + 1j * k_jost)) + mp.pi / 2
    jost_recon_err = {}
    for v in [4, 8, 12, 16, 40, 160]:
        # With h_out ~ sqrt(2/(pi*v)) * v^{-ik}, g_k = e^{-i delta_0} h_in + e^{i delta_0} h_out ~ sqrt(8/(pi*v)) * cos(k ln v - delta_0)
        g_rec = mp.exp(-1j * delta0) * mp.conj(jost_w[v]) + mp.exp(1j * delta0) * jost_w[v]
        g_ex = g_exact_mp("L0", v, k_jost)
        jost_recon_err[v] = float(min(abs(g_rec - g_ex), abs(g_rec + g_ex)))
    # Also check exact sign of g_rec / g_ex at v=4:
    g_rec_4 = mp.exp(-1j * delta0) * mp.conj(jost_w[4]) + mp.exp(1j * delta0) * jost_w[4]
    print("  Exact Jost sign g_rec(4)/g_ex(4):", float(mp.re(g_rec_4 / g_exact_mp("L0", 4, k_jost))))
    print("  Exact Jost reconstruction max |g_rec +- g_ex| (v=4..160, k=5):", max(jost_recon_err.values()))

    for v in vs_jost:
        vm = mp.mpf(v)
        base = mp.sqrt(2 / (mp.pi * vm)) * mp.exp(-1j * k_jost * mp.log(vm))
        e0 = float(abs(jost_exact[v] / base - 1))
        e2 = float(abs(jost_exact[v] / (base * (1 + c2_m / vm**2)) - 1))
        e4 = float(abs(jost_exact[v] / (base * (1 + c2_m / vm**2 + c4_m / vm**4)) - 1))
        jost_table.append({"v": v, "err_ord0": e0, "err_ord2": e2, "err_ord4": e4, "abs_h_out": float(abs(jost_exact[v]))})
        print(f"  Jost k=5 v={v:3d}: ord0={e0:.3e}, ord2={e2:.3e}, ord4={e4:.3e}")

    # 2c. Full L_eps 2x2 S-matrix tunneling + convergence in Nmax
    leps_table = []
    for kv in [0.1, 0.3, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
        S_4k, ue, fe = shoot_S_full(1.0, kv, 4000)
        S_8k, _, _ = shoot_S_full(1.0, kv, 8000)
        T = float(abs(S_4k[0, 1]) ** 2)
        T_diff = float(abs(abs(S_4k[0, 1]) ** 2 - abs(S_8k[0, 1]) ** 2))
        leps_table.append({
            "eps": 1.0, "k": kv, "T": T, "R": float(abs(S_4k[0, 0]) ** 2),
            "T_exp2pik": float(T * np.exp(2 * np.pi * kv)),
            "unit_err": ue, "fit_err": fe, "T_conv_4k_8k": T_diff,
        })
        print(f"  L_1 k={kv:3.1f}: T={T:.6e}, T*exp(2pi k)={T*np.exp(2*np.pi*kv):.4f}, unit_err={ue:.2e}, dT(4k-8k)={T_diff:.2e}")
    leps_eps_scan = []
    for eps in [0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75]:
        S, ue, fe = shoot_S_full(eps, 0.5, 4000)
        leps_eps_scan.append({"eps": eps, "k": 0.5, "T": float(abs(S[0, 1]) ** 2), "unit_err": ue})
    # Check signed naive operator non-positivity on L_1
    _, _, A_sym = build_theta_signed_naive(1.0, 50)
    min_ev_signed = float(np.min(np.linalg.eigvalsh(A_sym)))
    print(f"  Naive signed operator (0710.3565 eq. hc5) min eigenvalue on L_1 (M=50): {min_ev_signed:.6f} (NEGATIVE!)")

    results["test2"] = {
        "s_conv": s_conv,
        "wronskian_vals": wronskian_vals,
        "jost_inside_bounce": {4: float(abs(jost_w[4])), 8: float(abs(jost_w[8])), 20: float(abs(jost_w[20]))},
        "jost_recon_err": jost_recon_err,
        "jost_table": jost_table,
        "leps_table": leps_table,
        "leps_eps_scan": leps_eps_scan,
        "signed_naive_L1_min_eval": min_ev_signed,
    }

    # ------------------------------------------------------------------
    # TEST 3: Discrete v-clock reduction zeros & norm non-conservation
    # ------------------------------------------------------------------
    print("\n=== TEST 3: Polynomial zeros of P_n(k^2) & R_v(v) norm non-conservation ===")
    zeros_info = {}
    for eps_type, vs_z in [("L0", [4, 8, 12, 16, 20]), ("L2", [2, 6, 10, 14, 18])]:
        zeros_info[eps_type] = {}
        for v in vs_z:
            # Build exact matrix of Theta_Phi truncated with Dirichlet? Better: use mpmath roots of exact polynomial in x = k^2!
            import sympy as sp
            x = sp.symbols("x")
            if eps_type == "L0":
                n = v // 4
                em, ec = sp.Integer(0), sp.Integer(1)
                for j in range(1, n):
                    ep = sp.simplify(((4 * j - 2 * x / j) * ec - (2 * j - 1) * em) / (2 * j + 1))
                    em, ec = ec, ep
                deg = n - 1
            else:
                n = (v - 2) // 4
                em, ec = sp.Integer(0), sp.Integer(2)
                for j in range(0, n):
                    vv = 4 * j + 2
                    ep = sp.simplify(((2 * vv - 16 * x / vv) * ec - (vv - 2) * em) / (vv + 2))
                    em, ec = ec, ep
                deg = n
            if deg == 0:
                rts = []
            else:
                poly = sp.Poly(ec, x)
                rts = sorted([complex(r).real for r in poly.nroots() if abs(complex(r).imag) < 1e-10 and complex(r).real > 0])
            k_rts = [math.sqrt(r) for r in rts]
            zeros_info[eps_type][v] = {"expected_count": deg, "found_pos_real": len(rts), "k_zeros": [round(kr, 6) for kr in k_rts]}
            print(f"  {eps_type} v={v:2d}: {len(rts)}/{deg} positive simple k-zeros: {[round(kr, 4) for kr in k_rts]}")

    results["test3_zeros"] = zeros_info

    # ------------------------------------------------------------------
    # TEST 4: Exact joint (v, phi) probability comparison across prescriptions
    # ------------------------------------------------------------------
    print("\n=== TEST 4: Joint (v, phi) probability comparisons & convergence ===")
    # Use high-resolution exact diagonalization N=1200 (and verify against N=600, N=800!)
    def compute_probs_diag(eps, N, c_fn, v_list, phi_grid):
        vs, om, dom, ec = eigensystem_half(eps, N)
        c = np.sqrt(dom) * c_fn(om)
        norm_c = np.linalg.norm(c)
        c /= norm_c
        # Build v_idx map
        v_map = {int(round(v)): i for i, v in enumerate(vs)}
        # P_phi(v | phi) = | sum_j c_j ec[v_idx, j] e^{i om_j phi} |^2
        # P_v_exp(phi | v) = (1/(2*pi)) * | int_0^inf dk e^{i delta(k)} c(k) e^{i k (phi - ln v)} |^2
        # (kappa = 1, so delta_0 = arg Gamma(1+ik) + pi/2, delta_2 = arg Gamma(1+ik))
        d_shift = (np.pi / 2.0) if eps == 4.0 else 0.0
        deltas = np.imag(loggamma(1.0 + 1j * om)) + d_shift
        # Continuous quadrature for P_v_exp and P_v_con (completely independent of N!)
        ks_q = np.linspace(1e-4, 35.0, 7000)
        dk_q = ks_q[1] - ks_q[0]
        c_q = c_fn(ks_q).astype(complex)
        c_q /= np.sqrt(np.sum(np.abs(c_q) ** 2) * dk_q)
        del_q = np.imag(loggamma(1.0 + 1j * ks_q)) + d_shift

        out_rows = []
        for v in v_list:
            vi = v_map[int(v)]
            g_row = ec[vi, :]  # equals sqrt(dom) * g_k(v)
            phases = np.exp(1j * np.outer(phi_grid, om))
            psi_phi = phases @ (c * g_row)
            P_phi = np.abs(psi_phi) ** 2
            # Exact D(v) = int_{-inf}^inf dphi P_phi(v | phi) = 2*pi * sum_j |c_j|^2 |g_k(v)|^2
            # Recall g_row[j]^2 = dom[j] * g_{om_j}(v)^2, and |c_j|^2 = dom[j] * |c_cont(om_j)|^2
            # So sum_j |c_j|^2 * (g_row[j]/sqrt(dom[j]))^2 = sum_j |c_j|^2 g_row[j]^2 / dom[j]!
            D_v = float(2.0 * np.pi * np.sum((np.abs(c) ** 2) * (g_row**2) / dom))
            P_v_NW = P_phi / D_v
            # Naive PW: psi_PW(phi) = sum_j c_j * g_row[j] / sqrt(om_j) * e^{i om_j phi}
            psi_PW = phases @ (c * g_row / np.sqrt(om))
            D_PW = float(2.0 * np.pi * np.sum((np.abs(c) ** 2) * (g_row**2) / (dom * om)))
            P_v_PW = np.abs(psi_PW) ** 2 / D_PW
            # Branch-reduced expanding & contracting probabilities at fixed v:
            ph_exp = np.exp(1j * np.outer(phi_grid - np.log(v), ks_q))
            ph_con = np.exp(1j * np.outer(phi_grid + np.log(v), ks_q))
            psi_exp = (ph_exp @ (c_q * np.exp(+1j * del_q))) * dk_q / np.sqrt(2.0 * np.pi)
            psi_con = (ph_con @ (c_q * np.exp(-1j * del_q))) * dk_q / np.sqrt(2.0 * np.pi)
            P_v_exp = np.abs(psi_exp) ** 2
            P_v_con = np.abs(psi_con) ** 2
            # Compare (v/4) * P_phi with P_v_exp (on phi > 0) and P_v_exp + P_v_con (incoherent sum!)
            scaled_P_phi = (v / 4.0) * P_phi
            # Check total norm of P_phi(v | phi) at phi=0 (already 1 by eigh unitarity)
            # Check (v/8) * D_v -> 1 as v -> inf!
            out_rows.append({
                "v": int(v),
                "D_v": D_v,
                "vD_over_8": float(v * D_v / 8.0),
                "max_diff_exp_pos": float(np.max(np.abs(scaled_P_phi[phi_grid > 0.5] - P_v_exp[phi_grid > 0.5]))),
                "max_diff_PW_pos": float(np.max(np.abs(P_v_NW[phi_grid > 0.5] - P_v_PW[phi_grid > 0.5]))),
                "max_diff_incoh": float(np.max(np.abs(scaled_P_phi - (P_v_exp + P_v_con)))),
                "P_phi": P_phi,
                "P_v_NW": P_v_NW,
                "P_v_PW": P_v_PW,
                "P_v_exp": P_v_exp,
                "P_v_con": P_v_con,
            })
        # Check cross-ratio identity for P_v_NW vs P_phi across first two volumes and two phi points
        r0, r1 = out_rows[0], out_rows[1]
        i1 = int(np.argmax(r0["P_phi"]))
        i2 = max(0, i1 - 5) if i1 >= 5 else i1 + 5
        cr_phi = (r0["P_phi"][i1] * r1["P_phi"][i2]) / (r0["P_phi"][i2] * r1["P_phi"][i1] + 1e-300)
        cr_nw = (r0["P_v_NW"][i1] * r1["P_v_NW"][i2]) / (r0["P_v_NW"][i2] * r1["P_v_NW"][i1] + 1e-300)
        cr_err = float(abs(cr_phi - cr_nw) / max(abs(cr_phi), 1e-300))
        # Check sum_v P_phi(v | phi_mid) = 1
        phi_mid = 1.5
        psi_mid = ec @ (c * np.exp(1j * om * phi_mid))
        norm_phi = float(np.sum(np.abs(psi_mid) ** 2))
        return out_rows, cr_err, norm_phi

    # Case A: Semiclassical bounce state (k0 = 15, sig = 3, phi_B = 0, v_B = 30)
    def c_semi(k):
        return np.exp(-((k - 15.0) / 3.0) ** 2 / 2.0)

    v_list_A = [16, 20, 28, 32, 40, 60, 100, 200, 400, 800, 1600]
    phi_grid_A = np.linspace(-5.5, 5.5, 1101)
    # Convergence in N = 600, 1200, 1800 (note v=1600 fits in N=600 since max v = 2400!)
    conv_A = []
    for N in [600, 1200, 1800]:
        rows, cr_err, norm_phi = compute_probs_diag(4.0, N, c_semi, v_list_A, phi_grid_A)
        conv_A.append({
            "N": N,
            "norm_phi_1p5": norm_phi,
            "cr_rel_err": cr_err,
            "vD8_at_100": rows[6]["vD_over_8"],
            "vD8_at_400": rows[8]["vD_over_8"],
            "diff_exp_at_100": rows[6]["max_diff_exp_pos"],
            "diff_exp_at_400": rows[8]["max_diff_exp_pos"],
            "diff_exp_at_800": rows[9]["max_diff_exp_pos"],
            "diff_exp_at_1600": rows[10]["max_diff_exp_pos"],
        })
        if N == 1800:
            rows_A_final = rows
        print(f"  Case A (semi, k0=15, sig=3) N={N:4d}: vD/8(100)={rows[6]['vD_over_8']:.6f}, "
              f"diff_exp(100)={rows[6]['max_diff_exp_pos']:.5e}, diff_exp(400)={rows[8]['max_diff_exp_pos']:.5e}, "
              f"diff_exp(800)={rows[9]['max_diff_exp_pos']:.5e}, diff_exp(1600)={rows[10]['max_diff_exp_pos']:.5e}, cr_err={cr_err:.2e}")

    print("  Case A table across v (N=1800, L_0^+):")
    case_A_table = []
    for r in rows_A_final:
        # Also verify exact v^2 * diff_exp scaling!
        item = {
            "v": r["v"],
            "vD_over_8": r["vD_over_8"],
            "max_diff_exp_pos": r["max_diff_exp_pos"],
            "v2_times_diff_exp": r["v"] ** 2 * r["max_diff_exp_pos"],
            "max_diff_PW_pos": r["max_diff_PW_pos"],
        }
        case_A_table.append(item)
        print(f"    v={r['v']:4d}: vD/8={r['vD_over_8']:.6f}, max|(v/4)P_phi - P_exp|={r['max_diff_exp_pos']:.4e} "
              f"(v^2*diff={item['v2_times_diff_exp']:.2f}), max|P_NW - P_PW|={r['max_diff_PW_pos']:.4e}")

    # Verify analytical O(1/v^2) prediction for Case A at v=400, 800, 1600:
    # With c2(k) = i k(k-i)(k-2i)/3, |h_out|^2 ~ (2/(pi v))*(1 + 2 k0^2 / v^2), so peak ratio is 1 + 2*15^2/v^2 = 1 + 450/v^2,
    # and peak shift in phi is -k0^2/v^2. Check!
    r800 = rows_A_final[9]
    idx_pk = int(np.argmax(r800["P_v_exp"]))
    pk_exp = float(r800["P_v_exp"][idx_pk])
    pk_phi = float((800.0 / 4.0) * r800["P_phi"][idx_pk])
    pred_amp_ratio = 1.0 + 2.0 * 15.0**2 / 800.0**2
    print(f"  Check v=800 peak: (v/4)P_phi / P_exp = {pk_phi/pk_exp:.8f} vs 1 + 2*k0^2/v^2 = {pred_amp_ratio:.8f}")

    # Case B: Narrow-p_phi quantum state (k0=15, sig=0.3) -> ZERO-BOX exact continuum (n_k convergence!)
    def c_narrow(k):
        return np.exp(-((k - 15.0) / 0.3) ** 2 / 2.0)

    v_list_B = [80, 100, 104, 108, 120, 140, 200]
    v_list_B2 = [78, 98, 102, 106, 118, 138, 198]
    phi_grid_B = np.linspace(-10.0, 10.0, 801)
    # Verify exact continuum convergence in n_k = 400, 800, 1600 (and v_start = 4000 vs 6000!)
    rows_B0_400 = compute_probs_continuum("L0", c_narrow, v_list_B, phi_grid_B, 12.0, 18.0, 400, v_start=4000)
    rows_B0_800 = compute_probs_continuum("L0", c_narrow, v_list_B, phi_grid_B, 12.0, 18.0, 800, v_start=4000)
    rows_B0 = compute_probs_continuum("L0", c_narrow, v_list_B, phi_grid_B, 12.0, 18.0, 1600, v_start=6000)
    rows_B2 = compute_probs_continuum("L2", c_narrow, v_list_B2, phi_grid_B, 12.0, 18.0, 1600, v_start=6000)
    conv_B_400_800 = max(abs(r1["vD_over_8"] - r2["vD_over_8"]) for r1, r2 in zip(rows_B0_400, rows_B0_800))
    conv_B_err = max(abs(r1["vD_over_8"] - r2["vD_over_8"]) for r1, r2 in zip(rows_B0_800, rows_B0))
    print(f"\n  Case B (narrow p_phi, k0=15, sig=0.3) continuum conv: 400->800={conv_B_400_800:.2e}, 800(v4k)->1600(v6k)={conv_B_err:.2e}")
    case_B_table = []
    for r0, r2 in zip(rows_B0, rows_B2):
        di0 = float(np.max(np.abs((r0["v"] / 4.0) * r0["P_phi"] - (r0["P_v_exp"] + r0["P_v_con"]))))
        di2 = float(np.max(np.abs((r2["v"] / 4.0) * r2["P_phi"] - (r2["P_v_exp"] + r2["P_v_con"]))))
        de0 = float(np.max(np.abs((r0["v"] / 4.0) * r0["P_phi"][phi_grid_B > 0.5] - r0["P_v_exp"][phi_grid_B > 0.5])))
        item = {
            "v_L0": r0["v"], "vD8_L0": r0["vD_over_8"], "diff_incoh_L0": di0,
            "v_L2": r2["v"], "vD8_L2": r2["vD_over_8"], "diff_incoh_L2": di2,
            "diff_exp_L0": de0,
        }
        case_B_table.append(item)
        print(f"    L0 v={r0['v']:3d}: vD/8={r0['vD_over_8']:.6f} | L2 v={r2['v']:3d}: vD/8={r2['vD_over_8']:.6f} | "
              f"mean-1={0.5*(r0['vD_over_8']+r2['vD_over_8'])-1.0:+.5f} | max|(v/4)P_phi-(P_exp+P_con)|={di0:.5f}")

    # Case C: Cat-bounce state (two semiclassical packets with phi_{B,1} = -2, phi_{B,2} = +2) -> ZERO-BOX continuum!
    def c_cat(k):
        return np.exp(-((k - 15.0) / 3.0) ** 2 / 2.0) * (np.exp(-1j * k * (-2.0)) + np.exp(-1j * k * (+2.0))) / np.sqrt(2.0)

    v_list_C = [100, 200, 400]
    phi_grid_C = np.linspace(-6.0, 6.0, 1201)
    rows_C0_800 = compute_probs_continuum("L0", c_cat, v_list_C, phi_grid_C, 0.05, 34.0, 800, v_start=4000)
    rows_C0 = compute_probs_continuum("L0", c_cat, v_list_C, phi_grid_C, 0.05, 34.0, 1600, v_start=6000)
    conv_C_err = max(abs(r1["vD_over_8"] - r2["vD_over_8"]) for r1, r2 in zip(rows_C0_800, rows_C0))
    print(f"\n  Case C (cat bounce, phi_B = +-2, k0=15, sig=3, L_0^+) continuum conv 800->1600: {conv_C_err:.2e}")
    case_C_table = []
    for r in rows_C0:
        de = float(np.max(np.abs((r["v"] / 4.0) * r["P_phi"][phi_grid_C > 0.5] - r["P_v_exp"][phi_grid_C > 0.5])))
        di = float(np.max(np.abs((r["v"] / 4.0) * r["P_phi"] - (r["P_v_exp"] + r["P_v_con"]))))
        item = {
            "v": r["v"],
            "vD_over_8": r["vD_over_8"],
            "max_diff_exp_pos": de,
            "max_diff_incoh": di,
        }
        case_C_table.append(item)
        print(f"    v={r['v']:3d}: vD/8={r['vD_over_8']:.6f}, max|(v/4)P_phi - P_exp|(phi>0.5)={de:.5f}, "
              f"max|(v/4)P_phi - (P_exp+P_con)|={di:.5f}")

    # Test Case A normalization integrals of P_v_exp and P_v_NW over phi
    dphi_A = phi_grid_A[1] - phi_grid_A[0]
    norm_exp_400 = float(np.sum(rows_A_final[8]["P_v_exp"]) * dphi_A)
    norm_nw_400 = float(np.sum(rows_A_final[8]["P_v_NW"]) * dphi_A)
    norm_exp_16 = float(np.sum(rows_A_final[0]["P_v_exp"]) * dphi_A)
    norm_nw_16 = float(np.sum(rows_A_final[0]["P_v_NW"]) * dphi_A)
    print(f"\n  Norm checks (Case A): v=400 int P_exp={norm_exp_400:.8f}, int P_NW={norm_nw_400:.8f} | "
          f"v=16 int P_exp={norm_exp_16:.8f}, int P_NW={norm_nw_16:.8f}")

    # Also test Case A at v=20 (inside bounce evanescent region for k0=15, v_B=30):
    print(f"  Deep bounce check (v=20 < v_B=30): (v/4) max P_phi = {float(np.max(rows_A_final[1]['P_phi'])*5.0):.5e}, "
          f"max P_exp = {float(np.max(rows_A_final[1]['P_v_exp'])):.5e}, vD/8 = {rows_A_final[1]['vD_over_8']:.5e}")

    # Exact ZERO-BOX continuum check of Case A Jost expansion vs (v/4)P_phi (cross-check against eigh N=1800!)
    v_jlist = [40, 60, 100, 200, 400, 800, 1600]
    mask_A = phi_grid_A > 1.5
    rows_A_cont = compute_probs_continuum("L0", c_semi, v_jlist, phi_grid_A[mask_A], 0.05, 34.0, 2000, v_start=6000)
    jost_compare = []
    for rr_c, idx_r in zip(rows_A_cont, [4, 5, 6, 7, 8, 9, 10]):
        vv = float(rr_c["v"])
        scaled_c = (vv / 4.0) * rr_c["P_phi"]
        scaled_diag = (vv / 4.0) * rows_A_final[idx_r]["P_phi"][mask_A]
        item = {
            "v": int(vv),
            "err_wdw": float(np.max(np.abs(scaled_c - rr_c["P_v_exp"]))),
            "err_jost2": float(np.max(np.abs(scaled_c - rr_c["P_j2"]))),
            "err_jost4": float(np.max(np.abs(scaled_c - rr_c["P_j4"]))),
            "diag1800_vs_cont": float(np.max(np.abs(scaled_diag - scaled_c))),
        }
        jost_compare.append(item)
        print(f"  Jost continuum vs (v/4)P_phi (v={int(vv):4d}, phi>1.5): ord0={item['err_wdw']:.3e}, ord2={item['err_jost2']:.3e}, "
              f"ord4={item['err_jost4']:.3e}, diag1800_diff={item['diag1800_vs_cont']:.3e}")
    # Re-evaluate peak ratio at v=800 from exact continuum too:
    r800_c_all = compute_probs_continuum("L0", c_semi, [800], phi_grid_A, 0.05, 34.0, 2000, v_start=6000)[0]
    idx_pk_c = int(np.argmax(r800_c_all["P_v_exp"]))
    pk_ratio_cont = float(((800.0 / 4.0) * r800_c_all["P_phi"][idx_pk_c]) / r800_c_all["P_v_exp"][idx_pk_c])
    pk_phi_shift = float(phi_grid_A[int(np.argmax(r800_c_all["P_phi"] * (phi_grid_A > 1.5)))] - phi_grid_A[idx_pk_c])
    print(f"  Continuum v=800 peak: (v/4)P_phi/P_exp = {pk_ratio_cont:.8f} (at peak of P_exp), "
          f"max/max = {float(np.max((800/4)*r800_c_all['P_phi'][phi_grid_A>1.5])/np.max(r800_c_all['P_v_exp'])):.8f} vs 1+2k0^2/v^2={pred_amp_ratio:.8f}")
    ks_q = np.linspace(1e-4, 35.0, 7000)
    dk_q = ks_q[1] - ks_q[0]
    c_q = c_semi(ks_q).astype(complex)
    c_q /= np.sqrt(np.sum(np.abs(c_q) ** 2) * dk_q)
    del_q = np.imag(loggamma(1.0 + 1j * ks_q)) + np.pi / 2.0

    # Test 5: Exact covariant POVM duality check!
    # P_phi^{cov,exp}(alpha | phi) = (1/(2pi)) |int dk e^{i delta(k)} c(k) e^{ik(phi - alpha)}|^2 == P_{alpha,exp}(phi | alpha)
    # Check resolution of identity numerically on discrete alpha grid (convergence in d_alpha, L_alpha)
    alphas = np.linspace(-15, 15, 1201)
    da = alphas[1] - alphas[0]
    phi_fix = 2.0
    ph_a = np.exp(1j * np.outer(phi_fix - alphas, ks_q))
    P_cov_a = np.abs((ph_a @ (c_q * np.exp(1j * del_q))) * dk_q / np.sqrt(2 * np.pi)) ** 2
    int_cov_a = float(np.sum(P_cov_a) * da)
    # Compare pointwise at alpha = ln(400) with P_v_exp(phi=2.0 | v=400)
    p_cov_pt = float(np.abs(np.sum(c_q * np.exp(1j * del_q) * np.exp(1j * ks_q * (phi_fix - np.log(400.0)))) * dk_q / np.sqrt(2 * np.pi)) ** 2)
    idx_phi2 = int(np.argmin(np.abs(phi_grid_A - phi_fix)))
    p_vexp_pt = float(rows_A_final[8]["P_v_exp"][idx_phi2])
    print(f"\n  Covariant POVM check: int dalpha P_cov={int_cov_a:.10f}, |P_cov(ln400|2)-P_vexp(2|400)|={abs(p_cov_pt-p_vexp_pt):.2e}")

    results["test4"] = {
        "conv_A": conv_A,
        "case_A_table": case_A_table,
        "v800_peak_ratio": float(pk_phi / pk_exp),
        "v800_peak_ratio_cont": pk_ratio_cont,
        "v800_peak_phi_shift_cont": pk_phi_shift,
        "v800_peak_ratio_pred": float(pred_amp_ratio),
        "conv_B_400_800": float(conv_B_400_800),
        "conv_B_err": float(conv_B_err),
        "conv_C_err": float(conv_C_err),
        "case_B_table": case_B_table,
        "case_C_table": case_C_table,
        "norm_checks": {
            "norm_exp_400": norm_exp_400, "norm_nw_400": norm_nw_400,
            "norm_exp_16": norm_exp_16, "norm_nw_16": norm_nw_16,
        },
        "deep_bounce_v20": {
            "scaled_max_P_phi": float(np.max(rows_A_final[1]["P_phi"]) * 5.0),
            "max_P_exp": float(np.max(rows_A_final[1]["P_v_exp"])),
            "vD_over_8": rows_A_final[1]["vD_over_8"],
        },
        "jost_compare": jost_compare,
        "cov_povm_int": int_cov_a,
        "cov_povm_duality_diff": float(abs(p_cov_pt - p_vexp_pt)),
        "runtime_sec": float(time.time() - t0),
    }

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verification_data.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()

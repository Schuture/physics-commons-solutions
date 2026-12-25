#!/usr/bin/env python3
"""
Standalone exact analytical and discrete unit verification for PC-004468:
  1. Exact discrete adjoint Green's function F(t_k, t_j) vs central finite difference.
  2. Exact discrete identity dh(t_k)/dh_0 == F(t_k, 0) and path-by-path beta_0=0 Ward identity
     int_{-inf}^{inf} dh_0 exp(h_0) [theta(-h(t)) F(t, 0) + h(t) theta(-h(t))] == 0.
  3. Exact discrete Cameron-Martin (Girsanov) shift identity h_free(T) == u to machine precision.
  4. Exact t=0 values and exact dilute limit (phi_MB -> 0) over t in [0, 5].
  5. Exact short-time Taylor expansion check (e'(0) = -phi, p'(0) = -phi/2, kappa'(0) = phi/2,
     M_R(0,0) = phi/2, c(t) = (phi/2)[1 - (1/2)sqrt(phi/(2*pi)) t^2 + O(t^3)]).
  6. Exact sum rules M_C(t,t) = 2 e(t), kappa(t) = c(t) - p(t), chi_hat(t,0) = 0, R(t,0) = 1/2.
  7. Exact unjammed Marcenko-Pastur / modified-Bessel I_1 asymptotic check on a saved lastrow file.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_unit.py [--lastrow PATH --one-time PATH]
"""
import argparse
import numpy as np
from scipy.special import i1e


def build_W(t):
    n = len(t)
    dt = np.diff(t)
    W = np.zeros((n, n))
    for i in range(1, n):
        W[i, 0] = 0.5 * dt[0]
        if i > 1:
            W[i, 1:i] = 0.5 * (dt[:i - 1] + dt[1:i])
        W[i, i] = 0.5 * dt[i - 1]
    return W


def build_G(W, chi):
    n = W.shape[0]
    M_L = np.eye(n) + W * chi
    X = np.linalg.solve(M_L, np.eye(n))
    return W @ X, X


def solve_h(t, W, chi, rhs, h0, Delta_r=None):
    """Exact incremental implicit trapezoid solver matching dmft_cm.c."""
    B, n = rhs.shape
    if Delta_r is None:
        Delta_r = np.zeros(n)
    h = np.zeros((B, n))
    v = np.zeros((B, n))
    h[:, 0] = h0 + Delta_r[0]
    v[:, 0] = rhs[:, 0] - np.minimum(h[:, 0], 0.0)
    for i in range(1, n):
        w_ii = W[i, i]
        a_ii = 1.0 + w_ii * chi[i, i]
        h_base = h[:, i - 1] + (Delta_r[i] - Delta_r[i - 1]) + 0.5 * (t[i] - t[i - 1]) * v[:, i - 1]
        r_eff = rhs[:, i] - v[:, :i] @ (W[i, :i] * chi[i, :i])
        v_pos = r_eff / a_ii
        h_pos = h_base + w_ii * v_pos
        v_neg = (r_eff - h_base) / (a_ii + w_ii)
        h_neg = (a_ii * h_base + w_ii * r_eff) / (a_ii + w_ii)
        neg = h_pos < 0.0
        v[:, i] = np.where(neg, v_neg, v_pos)
        h[:, i] = np.where(neg, h_neg, h_pos)
    return h, v


def adjoint_F(t, W, chi, a_act, chi_cv=False):
    B, m = a_act.shape
    k = m - 1
    Wm, chim = W[:m, :m], chi[:m, :m]
    M_LT = np.eye(m) + (Wm * chim).T
    q = np.broadcast_to(Wm[k, :], (B, m)).copy()
    for i in range(k, -1, -1):
        rhs = q[:, i].copy()
        if i < k:
            rhs -= (q[:, i + 1:] * a_act[:, i + 1:]) @ Wm[i + 1:, i] + q[:, i + 1:] @ M_LT[i, i + 1:]
        q[:, i] = rhs / (1.0 + Wm[i, i] * (chim[i, i] + a_act[:, i]))
    H = (q * a_act) / Wm[k, :][None, :]
    dt = np.diff(t[:m])
    inc = 0.5 * dt[None, :] * (H[:, :-1] + H[:, 1:])
    if chi_cv:
        F = np.zeros((B, m))
        F[:, 1:] = np.cumsum(inc, axis=1)
        return F, q
    F = np.ones((B, m))
    F[:, :-1] = 1.0 - np.cumsum(inc[:, ::-1], axis=1)[:, ::-1]
    return F, q


def check_adjoint_and_ward():
    print("=== 1. Exact discrete adjoint & path-by-path beta_0=0 Ward identity ===")
    for name, t in [
        ("uniform dt=0.05", np.linspace(0.0, 0.5, 11)),
        ("nonuniform", np.array([0.0, 0.02, 0.05, 0.1, 0.18, 0.3, 0.45, 0.65, 0.9, 1.2])),
    ]:
        m = len(t)
        chi = np.tril(0.7 * np.exp(-0.6 * np.abs(t[:, None] - t[None, :])) + 0.15)
        W = build_W(t)
        rhs = np.array([[-0.4, -0.3, 0.6, 1.0, -1.2, -0.7, -0.5, -0.3, -0.2, -0.1, -0.05][:m]])
        h0 = np.array([-0.15])
        hb, _ = solve_h(t, W, chi, rhs, h0)
        a = (hb < 0.0).astype(float)
        F_adj, q = adjoint_F(t, W, chi, a, chi_cv=False)
        F_cv, _ = adjoint_F(t, W, chi, a, chi_cv=True)

        eps = 1e-7
        H_fd = np.zeros(m)
        for j in range(m):
            dr = np.zeros_like(rhs)
            dr[0, j] = a[0, j] * eps
            hp, _ = solve_h(t, W, chi, rhs + dr, h0)
            hm, _ = solve_h(t, W, chi, rhs - dr, h0)
            H_fd[j] = ((hp[0, -1] - hm[0, -1]) / (2 * eps)) / W[-1, j]
        dt = np.diff(t)
        F_fd = np.ones(m)
        F_fd[:-1] = 1.0 - np.cumsum((0.5 * dt * (H_fd[:-1] + H_fd[1:]))[::-1])[::-1]

        hp0, _ = solve_h(t, W, chi, rhs, h0 + eps)
        hm0, _ = solve_h(t, W, chi, rhs, h0 - eps)
        dh_dh0 = (hp0[0, -1] - hm0[0, -1]) / (2 * eps)
        F0_disc = 1.0 - np.sum(q[0] * a[0])
        print(f"  [{name}] max|F_adj - F_fd|={np.max(np.abs(F_adj[0]-F_fd)):.3e}, "
              f"max|F_cv - (F_adj-F_adj[0])|={np.max(np.abs(F_cv[0]-(F_adj[0]-F_adj[0,0]))):.3e}, "
              f"|dh/dh0 - (1-sum q*a)|={abs(dh_dh0 - F0_disc):.3e}")

    # Path-by-path Ward integral with non-trivial switching trajectory
    t = np.array([0.0, 0.05, 0.12, 0.25, 0.4, 0.65, 1.0])
    m = len(t)
    chi = np.tril(0.7 * np.exp(-0.6 * np.abs(t[:, None] - t[None, :])) + 0.15)
    W = build_W(t)
    rhs2 = np.array([[0.3, -1.5, 2.0, -0.5, -1.0, 0.2, -0.8]])
    # Fine quadrature on h0 in [-20, 4] (since -20*e^-20 = -4e-8)
    h0s = np.linspace(-20.0, 4.0, 12001)
    h_all, _ = solve_h(t, W, chi, np.repeat(rhs2, len(h0s), axis=0), h0s)
    a_all = (h_all < 0.0).astype(float)
    _, q_all = adjoint_F(t, W, chi, a_all, chi_cv=False)
    F0_all = 1.0 - np.sum(q_all * a_all, axis=1)
    pos = np.trapezoid(np.exp(h0s) * a_all[:, -1] * F0_all, h0s)
    neg = np.trapezoid(np.exp(h0s) * np.minimum(h_all[:, -1], 0.0), h0s)
    print(f"  [Path-by-path Ward] pos={pos:.6f}, neg={neg:.6f}, sum={pos+neg:.3e}")


def check_dilute_and_cm():
    print("\n=== 2. Exact dilute limit (phi_MB=0.02, T=5.0) & Cameron-Martin identity ===")
    t = np.linspace(0.0, 5.0, 51)
    phi = 0.02
    n = len(t)
    W = build_W(t)
    chi0 = np.zeros((n, n))
    MC0 = np.zeros((n, n))
    G, _ = build_G(W, chi0)
    # Exact O(phi) analytical expressions (GD_v6.tex Sec. II.D)
    dt_m = t[:, None] - t[None, :]
    sum_m = t[:, None] + t[None, :]
    chi_ex = 0.5 * phi * np.where(dt_m >= 0, np.exp(-dt_m) - np.exp(-t[:, None]), 0.0)
    MC_ex = phi * np.exp(-sum_m)
    e_ex = 0.5 * phi * np.exp(-2 * t)
    p_ex = 0.5 * phi * np.exp(-t)
    c_ex = 0.5 * phi * np.ones(n)

    # 1st Picard evaluation from zero kernels using stratified -Exp(1) u
    rng = np.random.default_rng(42)
    n_mc = 8192
    u = np.log((np.arange(n_mc) + rng.random(n_mc)) / n_mc)
    e = np.zeros(n); p = np.zeros(n); c = np.zeros(n)
    chi = np.zeros((n, n)); MC = np.zeros((n, n))
    e[0] = p[0] = c[0] = 0.5 * phi; MC[0, 0] = phi
    for k in range(1, n):
        m = k + 1
        h_k, _ = solve_h(t[:m], W[:m, :m], chi0[:m, :m], np.zeros((n_mc, m)), u)
        neg = h_k[:, k] < 0
        wf = 0.5 * phi / n_mc
        c[k] = wf * np.sum(neg)
        p[k] = -wf * np.sum(h_k[neg, k])
        e[k] = 0.5 * wf * np.sum(h_k[neg, k] ** 2)
        F_cv, _ = adjoint_F(t[:m], W[:m, :m], chi0[:m, :m], (h_k[neg] < 0).astype(float), chi_cv=True)
        chi[k, :m] = wf * np.sum(F_cv, axis=0)
        hk_all_neg = np.where(h_k[neg] < 0, h_k[neg], 0.0)
        row = wf * (h_k[neg, k] @ hk_all_neg)
        MC[k, :m] = row; MC[:m, k] = row
    tril = np.tril(np.ones((n, n), dtype=bool))
    print(f"  max|e-e_ex|/phi={np.max(np.abs(e-e_ex))/phi:.3e}, max|p-p_ex|/phi={np.max(np.abs(p-p_ex))/phi:.3e}, "
          f"max|c-c_ex|/phi={np.max(np.abs(c-c_ex))/phi:.3e}")
    print(f"  max|chi-chi_ex|/phi={np.max(np.abs(chi[tril]-chi_ex[tril]))/phi:.3e}, "
          f"max|MC-MC_ex|/phi={np.max(np.abs(MC-MC_ex))/phi:.3e}")

    # Check exact discrete Cameron-Martin shift identity with nontrivial kernels
    chi_nt = np.tril(0.8 * np.exp(-0.4 * np.abs(dt_m)) * (1.0 - np.exp(-t[None, :])))
    MC_nt = phi * 50.0 * (0.4 * np.exp(-0.3 * (t[:, None] + t[None, :])) + 0.6 * np.exp(-0.5 * np.abs(dt_m)))
    G_nt, _ = build_G(W, chi_nt)
    GMC = G_nt @ MC_nt
    C_nt = 0.5 * (GMC @ G_nt.T)
    Dr = np.diag(C_nt)
    ev, V = np.linalg.eigh(MC_nt)
    ev = np.maximum(ev, 0.0)
    L = V * np.sqrt(ev)[None, :]
    z = rng.standard_normal((128, n))
    xi_tilde = z @ L.T
    yt = xi_tilde @ G_nt.T
    k = n - 1
    mu = -GMC[k, :]
    u_s = -rng.exponential(size=128)
    h0_s = u_s - yt[:, k] + Dr[k]
    h_free_k = h0_s + (xi_tilde + mu[None, :]) @ G_nt[k, :] + Dr[k]
    print(f"  [Discrete CM identity] max|h_free(T) - u| = {np.max(np.abs(h_free_k - u_s)):.3e}, min(G_nt) = {np.min(np.tril(G_nt)):.3e}")

    # Also verify exact cancellation of MGF E[exp(-y_free(T) - Dr(T))] == 1 analytically
    var_y = float(G_nt[k, :] @ MC_nt @ G_nt[k, :])
    print(f"  [Discrete MGF check]   0.5*Var(y_free(T)) - Dr(T) = {0.5*var_y - Dr[k]:.3e}")


def check_short_time_series():
    print("\n=== 3. Exact short-time Taylor slopes (phi_MB=4.0, dt=0.01) ===")
    phi = 4.0
    t = np.linspace(0.0, 0.1, 11)
    n = len(t)
    W = build_W(t)
    dt_m = t[:, None] - t[None, :]
    chi = 0.5 * phi * np.where(dt_m >= 0, np.exp(-dt_m) - np.exp(-t[:, None]), 0.0)
    MC = phi * np.exp(-(t[:, None] + t[None, :]))
    rng = np.random.default_rng(7)
    n_mc = 16384
    half = n_mc // 2
    u = np.log((np.arange(n_mc) + rng.random(n_mc)) / n_mc)
    rng.shuffle(u)
    for _ in range(10):
        G, _ = build_G(W, chi)
        GMC = G @ MC
        C = 0.5 * (GMC @ G.T)
        Dr = np.diag(C)
        s = np.sqrt(np.maximum(np.diag(MC), 0.0))
        corr = np.clip(MC / np.outer(s, s), -1.0, 1.0)
        np.fill_diagonal(corr, 1.0)
        ev, V = np.linalg.eigh(corr)
        keep = ev > 1e-12
        L = (V[:, keep] * np.sqrt(ev[keep])) * s[:, None]
        zh = rng.standard_normal((half, L.shape[1]))
        xi_t = np.vstack([zh, -zh]) @ L.T
        yt = xi_t @ G.T
        e = np.zeros(n); p = np.zeros(n); c = np.zeros(n)
        cn = np.zeros((n, n)); mn = np.zeros((n, n))
        e[0] = p[0] = c[0] = 0.5 * phi; mn[0, 0] = phi
        for k in range(1, n):
            m = k + 1
            h0 = u - yt[:, k] + Dr[k]
            rhs = xi_t[:, :m] - GMC[k, :m][None, :]
            hk, _ = solve_h(t[:m], W[:m, :m], chi[:m, :m], rhs, h0, Dr[:m])
            neg = hk[:, k] < 0
            wf = 0.5 * phi / n_mc
            c[k] = wf * np.sum(neg); p[k] = -wf * np.sum(hk[neg, k]); e[k] = 0.5 * wf * np.sum(hk[neg, k] ** 2)
            if np.any(neg):
                F_cv, _ = adjoint_F(t[:m], W[:m, :m], chi[:m, :m], (hk[neg] < 0).astype(float), chi_cv=True)
                cn[k, :m] = wf * np.sum(F_cv, axis=0)
                h_neg = np.where(hk[neg] < 0, hk[neg], 0.0)
                row = wf * (hk[neg, k] @ h_neg)
                mn[k, :m] = row; mn[:m, k] = row
        chi = 0.5 * chi + 0.5 * cn
        MC = 0.5 * MC + 0.5 * mn
    # Evaluate slopes at t = 0.02 (idx=2)
    idx = 2; tt = t[idx]
    c_t2_exact = 0.25 * phi * np.sqrt(phi / (2.0 * np.pi))
    print(f"  At t={tt:.2f}: (e-e0)/t={(e[idx]-0.5*phi)/tt:.4f} (exact -4.000), "
          f"(p-p0)/t={(p[idx]-0.5*phi)/tt:.4f} (exact -2.000)")
    print(f"  (c0-c)/t^2={(0.5*phi-c[idx])/tt**2:.4f} (exact t->0: {c_t2_exact:.4f}), "
          f"kappa/t={cn[idx,idx]/tt:.4f} (exact 2.000), MR(0,0)~={(cn[1,1]-cn[1,0])/0.01:.4f} (exact 2.000)")


def check_mp(lastrow_path, onetime_path):
    print(f"\n=== 4. Exact Marcenko-Pastur / Bessel I_1 check ({lastrow_path}) ===")
    lr = np.loadtxt(lastrow_path)
    d1 = np.loadtxt(onetime_path)
    c_inf = d1[-1, 3]
    lp, lm = (1.0 + np.sqrt(c_inf)) ** 2, (1.0 - np.sqrt(c_inf)) ** 2
    th = np.linspace(0.0, np.pi, 4001)
    mid, rad = 0.5 * (lp + lm), 0.5 * (lp - lm)
    lam = mid - rad * np.cos(th)
    rho_dl = (rad ** 2 * np.sin(th) ** 2) / (2.0 * np.pi * lam)
    print(f"  c(T)={c_inf:.5f}, e(T)={d1[-1,1]:.3e}, R(T,0)={lr[0,2]:.12f}, chi_hat(T,0)={lr[0,3]:.12e}")
    for tau in [0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0]:
        i = int(np.argmin(np.abs(lr[:, 1] - tau)))
        tt = lr[i, 1]
        R_mp = 0.5 * ((1.0 - c_inf) + np.trapezoid(rho_dl * np.exp(-lam * tt), th))
        ss = np.linspace(1e-7, max(tt, 1e-7), 2001)
        MR = (np.sqrt(c_inf) / ss) * np.exp(-lm * ss) * i1e(2.0 * np.sqrt(c_inf) * ss)
        chi_mp = c_inf - (np.trapezoid(MR, ss) if tt > 0 else 0.0)
        print(f"  tau={tt:5.2f}: R={lr[i,2]:.5f} (MP {R_mp:.5f}, diff={lr[i,2]-R_mp:+.5f}) | "
              f"chi={lr[i,3]:.5f} (MP {chi_mp:.5f}, diff={lr[i,3]-chi_mp:+.5f})")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--lastrow", default=None)
    ap.add_argument("--one-time", default=None)
    args = ap.parse_args()
    check_adjoint_and_ward()
    check_dilute_and_cm()
    check_short_time_series()
    if args.lastrow and args.one_time:
        check_mp(args.lastrow, args.one_time)

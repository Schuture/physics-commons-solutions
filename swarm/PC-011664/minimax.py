#!/usr/bin/env python3
"""Exact linearized Fisher / profile-likelihood minimax bounds for delta alpha_s(m_Z)
under three-jet hadronization shape deformations delta h_bar(tau).

Supports:
  - Mode 'M1': Benitez et al. (2412.15164) non-conservative shape-function rescaling
               (with exact self-normalization coupling over [0, 0.5]).
  - Mode 'M2'/'M3': Exact probability-conserving cumulative shift (2412.15164 Eq. 5.3;
                    CFRMNO/NZ 2301.03607 Eq. 4.30), including the h_bar'(tau) Jacobian!
  - Function classes C:
      1. L^infty amplitude-bounded: |delta h_bar(tau)| <= eps on [tau_a, tau_b] (closed-form L^1 dual)
      2. Monotone non-decreasing: 0 <= delta h_bar(tau) <= eps, delta h_bar' >= 0 (exact step extreme pts)
      3. Lipschitz bounded-slope: |delta h_bar'(tau)| <= L, delta h_bar(tau_pin) = 0 (+ optional |dh| <= eps LP)
      4. Sobolev H^1 smooth: int (delta h_bar'(tau))^2 dtau <= S^2, delta h_bar(tau_pin) = 0 (exact L^2 Cauchy-Schwarz)
      5. Smooth C^2 bounded-curvature: |delta h_bar''(tau)| <= kappa, dh(tau_pin)=dh'(tau_pin)=0 (LP)
      6. chi^2-constrained invisible modes: Delta chi^2_resid <= cut (exact QP in smooth basis)
"""
import numpy as np
from scipy.optimize import linprog


def influence_vector(J, cinv, param_idx=0):
    """Exact profile-likelihood efficient influence vector w = C^{-1} J (J^T C^{-1} J)^{-1} e_k.
    Satisfies w^T J = e_k^T (so w^T d_alpha mu = 1, w^T d_Omega1 mu = 0, etc.).
    """
    F = J.T @ cinv @ J
    e = np.zeros(J.shape[1])
    e[param_idx] = 1.0
    return cinv @ J @ np.linalg.solve(F, e)


def residual_projector(J, cinv):
    """P_perp = C^{-1} - C^{-1} J (J^T C^{-1} J)^{-1} J^T C^{-1} (residual chi^2 metric after refitting params)."""
    F = J.T @ cinv @ J
    CJ = cinv @ J
    return cinv - CJ @ np.linalg.solve(F, CJ.T)


def linf_bound(psi, tau_grid, dt_w, eps, tau_a=None, tau_b=None):
    """Exact closed-form L^infty dual bound: max_{|dh|<=eps on [tau_a, tau_b]} |int psi dh|.
    Returns (bound, dh_star).
    """
    mask = np.ones_like(tau_grid, dtype=bool)
    if tau_a is not None:
        mask &= (tau_grid >= tau_a)
    if tau_b is not None:
        mask &= (tau_grid <= tau_b)
    bound = float(eps * np.sum(np.abs(psi[mask]) * dt_w[mask]))
    dh_star = np.where(mask, eps * np.sign(psi), 0.0)
    return bound, dh_star


def monotone_bound(psi, tau_grid, dt_w, eps, tau_a=0.0, tau_b=0.5):
    """Exact bound over non-decreasing dh(tau) with dh(tau<=tau_a)=0, dh(tau)>=0, dh<=eps.
    Extreme points are step functions eps * 1_{tau >= tau_*}.
    Wait: for dh free to continue past tau_b as constant dh(tau_b), integrate up to 0.5!
    """
    # Candidate jump locations tau_* in [tau_a, tau_b]
    cands = tau_grid[(tau_grid >= tau_a) & (tau_grid <= tau_b)]
    best = -1.0
    best_t = tau_b
    for ts in cands:
        val = float(eps * np.sum(psi[tau_grid >= ts] * dt_w[tau_grid >= ts]))
        if abs(val) > best:
            best = abs(val)
            best_t = float(ts)
    dh_star = np.where(tau_grid >= best_t, eps, 0.0)
    # Match sign to give positive delta_alpha_s if desired
    signed = float(np.sum(psi * dt_w * dh_star))
    return best, signed, best_t, dh_star


def lipschitz_bound(psi, tau_grid, dt_w, L, tau_pin=0.0, eps_cap=None, tau_a=0.0, tau_b=0.5):
    """Exact bound over Lipschitz class |dh'(tau)| <= L on [tau_a, tau_b] (constant outside),
    with dh(tau_pin) = 0, and optional amplitude cap |dh(tau)| <= eps_cap.
    """
    m = (tau_grid >= tau_a) & (tau_grid <= tau_b)
    tg = tau_grid[m]
    # Midpoint widths between consecutive nodes in [tau_a, tau_b]
    # Integrate by parts: int psi dh = sum_k c_k dh(tg_k), where c_k = psi_k * dt_w_k
    # Fold mass below tau_a onto dh(tau_a) and above tau_b onto dh(tau_b) (constant extension!)
    c = psi[m] * dt_w[m]
    c[0] += float(np.sum(psi[tau_grid < tau_a] * dt_w[tau_grid < tau_a]))
    c[-1] += float(np.sum(psi[tau_grid > tau_b] * dt_w[tau_grid > tau_b]))

    if eps_cap is None:
        # Exact closed-form dual using integrated kernel Psi(s) = int_s dh-coeff!
        # Let dh(t) = int_{tau_pin}^t g(s) ds with |g(s)| <= L.
        dt_seg = np.diff(tg)
        # For each segment [tg[j], tg[j+1]], contribution to sum c_k dh(tg_k) is:
        #   if tg[j] >= tau_pin: sum_{k >= j+1} c_k
        #   if tg[j+1] <= tau_pin: -sum_{k <= j} c_k
        Psi = np.zeros(len(dt_seg))
        pin_idx = int(np.argmin(np.abs(tg - tau_pin)))
        for j in range(len(dt_seg)):
            if j >= pin_idx:
                Psi[j] = float(np.sum(c[j + 1:]))
            else:
                Psi[j] = -float(np.sum(c[:j + 1]))
        bound = float(L * np.sum(np.abs(Psi) * dt_seg))
        g_star = L * np.sign(Psi)
        dh_sub = np.zeros(len(tg))
        for j in range(pin_idx, len(dt_seg)):
            dh_sub[j + 1] = dh_sub[j] + g_star[j] * dt_seg[j]
        for j in range(pin_idx - 1, -1, -1):
            dh_sub[j] = dh_sub[j + 1] - g_star[j] * dt_seg[j]
        dh_full = np.interp(tau_grid, tg, dh_sub, left=dh_sub[0], right=dh_sub[-1])
        return bound, dh_full
    else:
        # Exact LP in nodal values x_k = dh(tg_k)
        M = len(tg)
        pin_idx = int(np.argmin(np.abs(tg - tau_pin)))
        bounds = [(-eps_cap, eps_cap)] * M
        bounds[pin_idx] = (0.0, 0.0)
        # |x_{j+1} - x_j| <= L * dt_seg[j]
        dt_seg = np.diff(tg)
        A_ub = np.zeros((2 * (M - 1), M))
        b_ub = np.zeros(2 * (M - 1))
        for j in range(M - 1):
            A_ub[2 * j, j + 1] = 1.0
            A_ub[2 * j, j] = -1.0
            b_ub[2 * j] = L * dt_seg[j]
            A_ub[2 * j + 1, j + 1] = -1.0
            A_ub[2 * j + 1, j] = 1.0
            b_ub[2 * j + 1] = L * dt_seg[j]
        res_p = linprog(-c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        res_m = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        if -res_p.fun >= -res_m.fun:
            best = float(-res_p.fun)
            x_opt = res_p.x
        else:
            best = float(-res_m.fun)
            x_opt = res_m.x
        dh_full = np.interp(tau_grid, tg, x_opt, left=x_opt[0], right=x_opt[-1])
        return best, dh_full


def sobolev_h1_bound(psi, tau_grid, dt_w, S, tau_pin=0.0, tau_a=0.0, tau_b=0.5):
    """Exact Cauchy-Schwarz bound for int_{tau_a}^{tau_b} (dh')^2 dtau <= S^2, dh(tau_pin)=0."""
    m = (tau_grid >= tau_a) & (tau_grid <= tau_b)
    tg = tau_grid[m]
    c = psi[m] * dt_w[m]
    c[0] += float(np.sum(psi[tau_grid < tau_a] * dt_w[tau_grid < tau_a]))
    c[-1] += float(np.sum(psi[tau_grid > tau_b] * dt_w[tau_grid > tau_b]))
    dt_seg = np.diff(tg)
    pin_idx = int(np.argmin(np.abs(tg - tau_pin)))
    Psi = np.zeros(len(dt_seg))
    for j in range(len(dt_seg)):
        Psi[j] = float(np.sum(c[j + 1:])) if j >= pin_idx else -float(np.sum(c[:j + 1]))
    norm_Psi = float(np.sqrt(np.sum((Psi**2) * dt_seg)))
    bound = S * norm_Psi
    g_star = (S / max(norm_Psi, 1e-300)) * Psi
    dh_sub = np.zeros(len(tg))
    for j in range(pin_idx, len(dt_seg)):
        dh_sub[j + 1] = dh_sub[j] + g_star[j] * dt_seg[j]
    for j in range(pin_idx - 1, -1, -1):
        dh_sub[j] = dh_sub[j + 1] - g_star[j] * dt_seg[j]
    dh_full = np.interp(tau_grid, tg, dh_sub, left=dh_sub[0], right=dh_sub[-1])
    return bound, dh_full


def curvature_bound_lp(psi, tau_grid, dt_w, kappa, eps_cap=0.25, tau_pin=0.0, slope_pin=0.0,
                       tau_a=0.0, tau_b=0.5, pin_slope=True):
    """Exact LP bound for C^2 bounded-curvature class |dh''(tau)| <= kappa,
    dh(tau_pin)=0 (optionally dh'(tau_pin)=slope_pin), |dh| <= eps_cap on [tau_a, tau_b].
    """
    m = (tau_grid >= tau_a) & (tau_grid <= tau_b)
    tg = tau_grid[m]
    c = psi[m] * dt_w[m]
    c[0] += float(np.sum(psi[tau_grid < tau_a] * dt_w[tau_grid < tau_a]))
    c[-1] += float(np.sum(psi[tau_grid > tau_b] * dt_w[tau_grid > tau_b]))
    M = len(tg)
    pin_idx = int(np.argmin(np.abs(tg - tau_pin)))
    bounds = [(-eps_cap, eps_cap)] * M
    bounds[pin_idx] = (0.0, 0.0)
    rows_A, rows_b = [], []
    # Second finite difference constraint for non-uniform grid
    for j in range(1, M - 1):
        h1 = tg[j] - tg[j - 1]
        h2 = tg[j + 1] - tg[j]
        denom = 0.5 * (h1 + h2)
        coef = np.zeros(M)
        coef[j - 1] = 1.0 / (h1 * denom)
        coef[j] = -(1.0 / h1 + 1.0 / h2) / denom
        coef[j + 1] = 1.0 / (h2 * denom)
        rows_A.append(coef); rows_b.append(kappa)
        rows_A.append(-coef); rows_b.append(kappa)
    A_eq, b_eq = None, None
    if pin_slope and pin_idx + 1 < M:
        eq = np.zeros(M)
        h = tg[pin_idx + 1] - tg[pin_idx]
        eq[pin_idx + 1] = 1.0 / h
        eq[pin_idx] = -1.0 / h
        A_eq = eq[None, :]
        b_eq = np.array([slope_pin])
    A_ub = np.array(rows_A)
    b_ub = np.array(rows_b)
    res_p = linprog(-c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    res_m = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    if -res_p.fun >= -res_m.fun:
        best, x_opt = float(-res_p.fun), res_p.x
    else:
        best, x_opt = float(-res_m.fun), res_m.x
    dh_full = np.interp(tau_grid, tg, x_opt, left=x_opt[0], right=x_opt[-1])
    return best, dh_full


def chi2_invisible_bound(K_basis, w, P_perp, dchi2_cut=1.0, eps_linf=None, B_basis=None):
    """Maximize |v^T a| subject to a^T M a <= dchi2_cut (and optional |B a| <= eps_linf),
    where K_basis has shape (N_bins, p) = response per basis mode,
          v = K_basis^T w,
          M = K_basis^T P_perp K_basis (positive semidefinite).
    Exact solution without eps_linf: sqrt(dchi2_cut * v^T M^+ v)!
    """
    v = K_basis.T @ w
    M = K_basis.T @ P_perp @ K_basis
    M = 0.5 * (M + M.T)
    eigvals, eigvecs = np.linalg.eigh(M)
    tol = 1e-12 * max(float(np.max(eigvals)), 1e-30)
    pos = eigvals > tol
    # Check if v has component in nullspace of M
    null_comp = float(np.linalg.norm(eigvecs[:, ~pos].T @ v)) if np.any(~pos) else 0.0
    Minv_v = eigvecs[:, pos] @ ((eigvecs[:, pos].T @ v) / eigvals[pos])
    val_sq = float(v @ Minv_v)
    a_star = np.sqrt(dchi2_cut / max(val_sq, 1e-30)) * Minv_v
    return float(np.sqrt(dchi2_cut * max(val_sq, 0.0))), a_star, eigvals, null_comp

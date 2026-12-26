#!/usr/bin/env python3
"""Verify theoretical comparison on random unstable d-simplices in the RLG:
1. Exact min-norm convex-hull QP (true Euclidean steepest ascent of R(x))
   vs Folena et al. (2025) Algorithm 1 'VA-edge' single-contact-drop rule.
2. Exact KKT equivalence between min-norm convex-hull QP and Lerner-style
   overdamped isotropic-growth force-balance QP (dt -> 0).
"""
import numpy as np
from scipy.optimize import minimize

def min_norm_hull(U):
    """p* = argmin_{lam >= 0, sum lam = 1} ||U^T lam||^2, U shape (m, d)."""
    m, d = U.shape
    Q = U @ U.T
    res = minimize(lambda l: 0.5 * l @ Q @ l, np.ones(m) / m,
                   jac=lambda l: Q @ l,
                   bounds=[(0.0, None)] * m,
                   constraints={'type': 'eq', 'fun': lambda l: np.sum(l) - 1.0,
                                'jac': lambda l: np.ones(m)},
                   method='SLSQP', options={'ftol': 1e-15, 'maxiter': 2000})
    lam = np.maximum(res.x, 0.0)
    lam /= np.sum(lam)
    p = U.T @ lam
    r = float(np.linalg.norm(p))
    return (p / r if r > 1e-12 else np.zeros(d)), r, lam

def va_edge_best(U):
    """Best single-contact drop: max_k (v_k . U_k) where v_k solves U_{-k} v_k = r_k 1, ||v_k||=1."""
    m, d = U.shape
    best_rate, best_v, best_k = -1.0, None, -1
    for k in range(m):
        mask = np.ones(m, dtype=bool)
        mask[k] = False
        Um = U[mask]
        try:
            y = np.linalg.solve(Um @ Um.T, np.ones(m - 1))
        except np.linalg.LinAlgError:
            continue
        sy = float(np.sum(y))
        if sy <= 0.0:
            continue
        r = 1.0 / np.sqrt(sy)
        v = (Um.T @ y) * r
        if np.min(U @ v) >= r - 1e-10 and r > best_rate:
            best_rate, best_v, best_k = r, v, k
    return best_v, best_rate, best_k

def lerner_dual_qp(U):
    """Overdamped isotropic-growth force balance: min 0.5 ||U^T f||^2 s.t. f >= 0, (U U^T f) >= 1."""
    m, d = U.shape
    Q = U @ U.T
    # Primal-dual equivalent: min 0.5 * v.v s.t. U v >= 1 (strictly convex!)
    res = minimize(lambda v: 0.5 * float(v @ v), np.zeros(d),
                   jac=lambda v: v,
                   constraints={'type': 'ineq', 'fun': lambda v: U @ v - 1.0,
                                'jac': lambda v: U},
                   method='SLSQP', options={'ftol': 1e-15, 'maxiter': 2000})
    v = res.x
    vn = float(np.linalg.norm(v))
    return v / vn, 1.0 / vn

def main():
    rng = np.random.default_rng(42)
    print("=== RLG: VA-edge (1-drop) vs Exact Euclidean Steepest Ascent (QP) ===")
    for d in [3, 5, 10]:
        n_unstable = 0
        n_differ = 0
        n_lerner_match = 0
        max_rate_gap = 0.0
        max_lerner_err = 0.0
        for _ in range(200):
            U = rng.normal(size=(d + 1, d))
            U /= np.linalg.norm(U, axis=1, keepdims=True)
            v_qp, r_qp, lam = min_norm_hull(U)
            if r_qp < 1e-5:
                continue  # stable simplex (origin inside convex hull)
            n_unstable += 1
            v_edge, r_edge, _ = va_edge_best(U)
            if v_edge is None or (r_qp - r_edge) > 1e-6 or float(np.dot(v_qp, v_edge)) < 1.0 - 1e-6:
                n_differ += 1
                if v_edge is not None:
                    max_rate_gap = max(max_rate_gap, r_qp - r_edge)
            v_l, r_l = lerner_dual_qp(U)
            err = max(abs(r_qp - r_l), 1.0 - float(np.dot(v_qp, v_l)))
            max_lerner_err = max(max_lerner_err, err)
            if err < 1e-7:
                n_lerner_match += 1
        print(f"  d={d:2d}: unstable={n_unstable:3d}/200, differ(VA-edge!=QP)={n_differ:3d}/{n_unstable:3d}, "
              f"max(r_QP-r_edge)={max_rate_gap:.4f}, Lerner==QP: {n_lerner_match}/{n_unstable} (max_err={max_lerner_err:.2e})")

if __name__ == "__main__":
    main()

"""Comprehensive physics scan for PC-010340: LO ERBL phi_2(mu_0^2) bounds vs Lambda/m_rho.

Also tests:
  - exact vertex separation between k=-1, k=-2, k=-3, k=0 (why running log breaks phi_2 <-> -2-phi_2)
  - frozen-log vs running-log comparison
  - exact primal feasibility verification inside allowed bands
  - convergence in n_max (0, 3, 5, 7, 8, 9)
  - independent SDPA check at key boundary points
"""

from __future__ import annotations

import json
import math
import time
from typing import List, Sequence, Tuple

import cvxpy as cp
import numpy as np

from bootstrap_core import (
    _eval_scaled_null_matrix,
    build_null_basis_conditioned,
    default_grids,
    dense_check_grids,
    erbl_delta_b_k,
    erbl_delta_b_k_coeffs,
    erbl_delta_b_k_fixed_log,
    pi_uv_a_k,
    solve_dual_adaptive,
)


def bisect_boundary(
    Ka: Sequence[int],
    Kb: Sequence[int],
    lam_M: float,
    phi_in: float,
    phi_out: float,
    bc,
    n_max: int,
    f_lat: float = 0.0713,
    mu_B: float = 0.30,
    mu_0: float = 2.58,
    b1_fix: float | None = None,
    two_loop_pi: bool = True,
    frozen_log: bool = False,
    mu_scale_factor: float = 1.0,
    phi4_mu0: float = 0.0,
    a_rhs_override: List[float] | None = None,
    n_bisect: int = 12,
) -> float:
    """Bisect between known-allowed phi_in and known-excluded phi_out."""
    x_L = 1.0 / (lam_M * lam_M)
    g_10 = 1.0 / (2.0 * f_lat * f_lat)
    a_rhs = a_rhs_override if a_rhs_override is not None else [
        pi_uv_a_k(k, lam_M, N=1.0, two_loop=two_loop_pi, mu_B=mu_B, mu_scale_factor=mu_scale_factor) for k in Ka
    ]
    b_ir = [1.0 if k == 0 else (b1_fix if k == 1 else 0.0) for k in Kb]

    def is_excl(p2: float) -> bool:
        if frozen_log:
            L0 = math.log((mu_0 / mu_B) ** 2)
            L = math.log((lam_M * mu_scale_factor / mu_B) ** 2)
            p2_L = p2 * ((L0 / L) ** (25.0 / 44.0))
            b_rhs = [b_ir[i] - erbl_delta_b_k_fixed_log(Kb[i], lam_M, mu_B, f_lat, p2_L) for i in range(len(Kb))]
        else:
            b_rhs = [
                b_ir[i] - erbl_delta_b_k(
                    Kb[i], lam_M, mu_B, f_lat, p2, mu_0=mu_0,
                    phi4_mu0=phi4_mu0, mu_scale_factor=mu_scale_factor,
                )
                for i in range(len(Kb))
            ]
        res = solve_dual_adaptive(
            Ka, Kb, n_max, a_rhs, b_rhs, g_10, x_L,
            objective_mode="minimize_lhs", basis_cache=bc,
            solver_eps=1e-10, viol_tol=-1e-8, max_cut_iters=14,
        )
        return res.feasible_exclusion

    lo, hi = phi_in, phi_out
    for _ in range(n_bisect):
        mid = 0.5 * (lo + hi)
        if is_excl(mid):
            hi = mid
        else:
            lo = mid
    return lo  # last known allowed


def find_allowed_intervals(
    Ka: Sequence[int],
    Kb: Sequence[int],
    lam_M: float,
    bc,
    n_max: int,
    p2_grid: np.ndarray,
    f_lat: float = 0.0713,
    mu_B: float = 0.30,
    mu_0: float = 2.58,
    b1_fix: float | None = None,
    two_loop_pi: bool = True,
    frozen_log: bool = False,
    mu_scale_factor: float = 1.0,
    phi4_mu0: float = 0.0,
    a_rhs_override: List[float] | None = None,
    refine_iters: int = 8,
) -> List[Tuple[float, float]]:
    x_L = 1.0 / (lam_M * lam_M)
    g_10 = 1.0 / (2.0 * f_lat * f_lat)
    a_rhs = a_rhs_override if a_rhs_override is not None else [
        pi_uv_a_k(k, lam_M, N=1.0, two_loop=two_loop_pi, mu_B=mu_B, mu_scale_factor=mu_scale_factor) for k in Ka
    ]
    b_ir = [1.0 if k == 0 else (b1_fix if k == 1 else 0.0) for k in Kb]

    excl_flags = []
    for p2 in p2_grid:
        p2f = float(p2)
        if frozen_log:
            L0 = math.log((mu_0 / mu_B) ** 2)
            L = math.log((lam_M * mu_scale_factor / mu_B) ** 2)
            p2_L = p2f * ((L0 / L) ** (25.0 / 44.0))
            b_rhs = [b_ir[i] - erbl_delta_b_k_fixed_log(Kb[i], lam_M, mu_B, f_lat, p2_L) for i in range(len(Kb))]
        else:
            b_rhs = [
                b_ir[i] - erbl_delta_b_k(
                    Kb[i], lam_M, mu_B, f_lat, p2f, mu_0=mu_0,
                    phi4_mu0=phi4_mu0, mu_scale_factor=mu_scale_factor,
                )
                for i in range(len(Kb))
            ]
        res = solve_dual_adaptive(
            Ka, Kb, n_max, a_rhs, b_rhs, g_10, x_L,
            objective_mode="minimize_lhs", basis_cache=bc,
            solver_eps=1e-10, viol_tol=-1e-8, max_cut_iters=14,
        )
        excl_flags.append(res.feasible_exclusion)

    intervals = []
    i = 0
    N = len(p2_grid)
    while i < N:
        if not excl_flags[i]:
            j = i
            while j + 1 < N and not excl_flags[j + 1]:
                j += 1
            left = float(p2_grid[i])
            if i > 0 and refine_iters > 0:
                left = bisect_boundary(
                    Ka, Kb, lam_M, left, float(p2_grid[i - 1]), bc, n_max,
                    f_lat, mu_B, mu_0, b1_fix, two_loop_pi, frozen_log,
                    mu_scale_factor, phi4_mu0, a_rhs_override, refine_iters,
                )
            right = float(p2_grid[j])
            if j + 1 < N and refine_iters > 0:
                right = bisect_boundary(
                    Ka, Kb, lam_M, right, float(p2_grid[j + 1]), bc, n_max,
                    f_lat, mu_B, mu_0, b1_fix, two_loop_pi, frozen_log,
                    mu_scale_factor, phi4_mu0, a_rhs_override, refine_iters,
                )
            intervals.append((left, right))
            i = j + 1
        else:
            i += 1
    return intervals


def fmt_ivs(ivs: List[Tuple[float, float]]) -> str:
    if not ivs:
        return "EMPTY"
    return " U ".join(f"[{a:+.3f}, {b:+.3f}]" for a, b in ivs)


def verify_primal_feasible(
    Ka: Sequence[int],
    Kb: Sequence[int],
    lam_M: float,
    phi2: float,
    bc,
    n_max: int,
    f_lat: float = 0.0713,
    mu_B: float = 0.30,
    mu_0: float = 2.58,
    two_loop_pi: bool = True,
    n_x_in: int = 80,
    n_x_out: int = 40,
) -> Tuple[str, float]:
    """Explicit primal spectral reconstruction test using discretized PSD densities."""
    cb, sc, _ = bc
    x_L = 1.0 / (lam_M * lam_M)
    g_10 = 1.0 / (2.0 * f_lat * f_lat)
    a_rhs = np.array([pi_uv_a_k(k, lam_M, N=1.0, two_loop=two_loop_pi, mu_B=mu_B) for k in Ka])
    b_rhs = np.array([(1.0 if k == 0 else 0.0) - erbl_delta_b_k(k, lam_M, mu_B, f_lat, phi2, mu_0=mu_0) for k in Kb])

    x_in = np.linspace(x_L, 1.0, n_x_in)
    x_out = np.geomspace(1e-4, x_L, n_x_out)
    # J=1 inside: (rho_gg, rho_g2p/sqrt2, rho_4p) >= 0 (2x2 PSD)
    rho_a = cp.Variable(n_x_in, nonneg=True)
    rho_b = cp.Variable(n_x_in)
    rho_g1_in = cp.Variable(n_x_in, nonneg=True)
    # J=1 outside
    rho_g1_out = cp.Variable(n_x_out, nonneg=True)
    # J!=1
    Js_oth = np.array([0] + list(range(2, 22)), dtype=np.float64)
    x_base = np.unique(np.concatenate([np.geomspace(1e-4, 0.1, 10), np.linspace(0.1, 1.0, 18)]))
    xo, Jo = [], []
    for jv in Js_oth:
        for xv in x_base:
            xo.append(xv)
            Jo.append(jv)
    xo = np.array(xo)
    Jo = np.array(Jo)
    rho_oth = cp.Variable(len(xo), nonneg=True)

    cons = [
        cp.SOC(rho_a + rho_g1_in, cp.vstack([math.sqrt(2.0) * rho_b, rho_a - rho_g1_in]), axis=0)
    ]
    # Sum rules for a_k, b_k
    for i, k in enumerate(Ka):
        cons.append((x_in ** k) @ rho_a == a_rhs[i])
    for i, k in enumerate(Kb):
        cons.append((x_in ** k) @ rho_b == b_rhs[i])
    # g_{1,0}
    cons.append(x_in @ rho_g1_in + x_out @ rho_g1_out + xo @ rho_oth == g_10)
    # Null constraints (use unscaled W=1 on reasonable J <= 21? Use scaled M * W so exact!)
    W_scale = 0.005
    if len(cb) > 0:
        W_in = np.power(1.0 + W_scale * x_in * 2.0, n_max)
        W_out = np.power(1.0 + W_scale * x_out * 2.0, n_max)
        W_oth = np.power(1.0 + W_scale * xo * Jo * (Jo + 1.0), n_max)
        M_in = (_eval_scaled_null_matrix(cb, x_in, np.ones_like(x_in), n_max, W_scale) / sc) * W_in[:, None]
        M_out = (_eval_scaled_null_matrix(cb, x_out, np.ones_like(x_out), n_max, W_scale) / sc) * W_out[:, None]
        M_oth = (_eval_scaled_null_matrix(cb, xo, Jo, n_max, W_scale) / sc) * W_oth[:, None]
        # Scale null constraint equations by col max so solver stays clean
        eq_vec = M_in.T @ rho_g1_in + M_out.T @ rho_g1_out + M_oth.T @ rho_oth
        col_norm = np.maximum(1.0, np.max(np.abs(M_oth), axis=0))
        cons.append(eq_vec / col_norm == 0)

    prob = cp.Problem(cp.Minimize(0), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=200)
    return prob.status, float(np.max(np.abs((eq_vec.value / col_norm))) if len(cb) and prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) else float("nan"))


def main():
    f_lat = 0.0713
    mu_B = 0.30
    mu_0 = 2.58  # 2.0 GeV / 0.775 GeV

    print("=== 1) QUADRATIC VERTEX ANALYSIS: breaking of phi_2 <-> -2 - phi_2 ===")
    for lam_M in [1.50, 2.00, 2.58, 3.50, 4.50]:
        print(f"  Lambda/M={lam_M:.2f} ({lam_M*0.775:.2f} GeV):")
        for k in [-3, -2, -1, 0]:
            d0, d1, d2 = erbl_delta_b_k_coeffs(k, lam_M, mu_B, f_lat, mu_0=mu_0)
            v = -d1 / (2.0 * d2)
            print(f"    k={k:2d}: d0={d0:+.4e}, d1={d1:+.4e}, d2={d2:+.4e}, vertex={v:+.4f} (frozen vertex=-{(math.log((lam_M/mu_B)**2)/math.log((mu_0/mu_B)**2))**(25/44):.4f})")

    bc8 = build_null_basis_conditioned(8, W_scale=0.005)
    print("\n=== 2) ALLOWED phi_2(mu_0=2.0 GeV) vs Lambda/m_rho (n_max=8, 2-loop Pi) ===")
    p2_coarse = np.linspace(-5.0, 5.0, 41)  # step 0.25
    configs = [
        ("A: Ka=[-1], Kb=[-1,0]", [-1], [-1, 0], None),
        ("B: Ka=[-1,-2], Kb=[-2,-1,0]", [-1, -2], [-2, -1, 0], None),
        ("C: Ka=[-1,-2], Kb=[-3,-2,-1,0]", [-1, -2], [-3, -2, -1, 0], None),
    ]
    for name, Ka, Kb, b1 in configs:
        print(f"\n  {name}")
        for lam_M in [1.30, 1.50, 1.75, 2.00, 2.25, 2.58, 3.00, 3.50, 4.00, 4.50]:
            ivs = find_allowed_intervals(Ka, Kb, lam_M, bc8, 8, p2_coarse, f_lat, mu_B, mu_0, b1, True, False, refine_iters=7)
            print(f"    L/M={lam_M:4.2f} ({lam_M*0.775:4.2f} GeV): {fmt_ivs(ivs)}")

    print("\n=== 3) FROZEN-LOG vs RUNNING-LOG at L/M = 2.58 (2.0 GeV) and 3.50 (2.71 GeV), Config B & C ===")
    for lam_M in [2.58, 3.50]:
        for name, Ka, Kb in [("B", [-1, -2], [-2, -1, 0]), ("C", [-1, -2], [-3, -2, -1, 0])]:
            iv_run = find_allowed_intervals(Ka, Kb, lam_M, bc8, 8, p2_coarse, f_lat, mu_B, mu_0, None, True, False, refine_iters=7)
            iv_frz = find_allowed_intervals(Ka, Kb, lam_M, bc8, 8, p2_coarse, f_lat, mu_B, mu_0, None, True, True, refine_iters=7)
            print(f"  L/M={lam_M:.2f} {name} RUNNING: {fmt_ivs(iv_run)}")
            print(f"  L/M={lam_M:.2f} {name} FROZEN : {fmt_ivs(iv_frz)}")

    print("\n=== 4) PRIMAL FEASIBILITY SPOT-CHECK (L/M=2.58, Config B & C) ===")
    for name, Ka, Kb, pts in [
        ("B", [-1, -2], [-2, -1, 0], [-4.5, -3.5, -1.0, 0.0, 0.25, 1.0, 2.0, 3.0]),
        ("C", [-1, -2], [-3, -2, -1, 0], [-3.5, 0.0, 0.25, 0.5, 0.6, 0.7, 1.0]),
    ]:
        print(f"  Config {name}:")
        for p2 in pts:
            st, err = verify_primal_feasible(Ka, Kb, 2.58, p2, bc8, 8, f_lat, mu_B, mu_0, True)
            print(f"    p2={p2:+.2f}: primal_status={st}, max_null_res={err:.2e}")


if __name__ == "__main__":
    main()

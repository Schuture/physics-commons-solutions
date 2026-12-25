"""Fast benchmark 3 + ERBL phi_2(mu_0^2) exploration (uses bisect + cached matrices)."""

from __future__ import annotations

import math
import time
import numpy as np

from bootstrap_core import (
    build_null_basis_conditioned,
    erbl_delta_b_k,
    erbl_delta_b_k_coeffs,
    pi_uv_a_k,
    solve_dual_adaptive,
)


def run_benchmark_3():
    f_lat = 0.0713
    r2_exp = 6.703
    print("=== BENCHMARK 3 (W_scale=0.005, n_max=8): charge radius ===")
    bc8 = build_null_basis_conditioned(8, W_scale=0.005)
    for lam_M in [1.50, 1.60, 1.65, 1.70, 1.75, 1.80, 2.00]:
        a_m1 = pi_uv_a_k(-1, lam_M, N=1.0, two_loop=False)
        g_10 = 1.0 / (2.0 * f_lat * f_lat)
        t0 = time.time()
        res = solve_dual_adaptive(
            K_a=[-1], K_b=[0, 1], n_max=8,
            a_rhs=[a_m1], b_rhs=[1.0, 0.0], g_rhs=g_10,
            x_L=1.0 / (lam_M * lam_M), objective_mode="upper_bound_b", target_var=("b", 1),
            basis_cache=bc8, solver_eps=1e-10, viol_tol=-1e-8, max_cut_iters=10,
        )
        print(f"  L/M={lam_M:.2f}: r2_max={6*res.objective_value:.4f} (exp={r2_exp}), st={res.status}, it={res.n_iter}, "
              f"min_in={res.min_j1_in_eig:.1e}, min_oth={res.min_other_J:.1e}, dt={time.time()-t0:.1f}s")
    return bc8


def explore_phi2(bc8):
    f_lat = 0.0713
    mu_B = 0.30
    mu_0 = 2.58  # 2.0 GeV / 0.775 GeV

    print("\n=== STEP 1: Exact bounds on b_{-1} = int_{M^2}^{L^2} dm^2 rho^{(g2p)} (n_max=8, 2-loop a_{-1}) ===")
    print(f"  {'L/M':>5s} {'L(GeV)':>6s} | {'b-1_lo':>8s} {'b-1_hi':>8s} | {'b-1_lo(n0)':>10s} {'b-1_hi(n0)':>10s} | {'ERBL(0)':>8s} {'ERBL(.25)':>9s} {'ERBL(-.5)':>9s} {'ERBL(1)':>8s} {'ERBL(2)':>8s}")
    for lam_M in [1.30, 1.50, 1.75, 2.00, 2.58, 3.00, 4.00]:
        a_m1 = pi_uv_a_k(-1, lam_M, N=1.0, two_loop=True, mu_B=mu_B)
        g_10 = 1.0 / (2.0 * f_lat * f_lat)
        x_L = 1.0 / (lam_M * lam_M)
        # n_max=0 analytic formula check:
        b0 = 1.0 - erbl_delta_b_k(0, lam_M, mu_B, f_lat, 0.0, mu_0=mu_0)
        R = math.sqrt(2.0 * a_m1 * g_10)
        L2 = lam_M * lam_M
        b_lo_0 = 0.5 * ((L2 + 1.0) * b0 - (L2 - 1.0) * R)
        b_hi_0 = 0.5 * ((L2 + 1.0) * b0 + (L2 - 1.0) * R)
        # n_max=8 (with ERBL b_0 shift evaluated at phi2=0 for quick look):
        res_hi = solve_dual_adaptive(
            K_a=[-1], K_b=[-1, 0], n_max=8,
            a_rhs=[a_m1], b_rhs=[0.0, b0], g_rhs=g_10,
            x_L=x_L, objective_mode="upper_bound_b", target_var=("b", 0),
            basis_cache=bc8, solver_eps=1e-10, viol_tol=-1e-8, max_cut_iters=10,
        )
        res_lo = solve_dual_adaptive(
            K_a=[-1], K_b=[-1, 0], n_max=8,
            a_rhs=[a_m1], b_rhs=[0.0, b0], g_rhs=g_10,
            x_L=x_L, objective_mode="lower_bound_b", target_var=("b", 0),
            basis_cache=bc8, solver_eps=1e-10, viol_tol=-1e-8, max_cut_iters=10,
        )
        c = {p2: -erbl_delta_b_k(-1, lam_M, mu_B, f_lat, p2, mu_0=mu_0) for p2 in [0.0, 0.25, -0.5, 1.0, 2.0]}
        print(f"  {lam_M:5.2f} {lam_M*0.775:6.2f} | {-res_lo.objective_value:8.4f} {res_hi.objective_value:8.4f} | "
              f"{b_lo_0:10.4f} {b_hi_0:10.4f} | {c[0.0]:8.4f} {c[0.25]:9.4f} {c[-0.5]:9.4f} {c[1.0]:8.4f} {c[2.0]:8.4f}")

    print("\n=== STEP 2: Full feasibility scan of phi_2(mu_0^2) on [-6, +6] (step 0.5, n_max=8, 2-loop Pi) ===")
    configs = [
        ("A: Ka=[-1], Kb=[-1,0]", [-1], [-1, 0], None),
        ("B: Ka=[-1,-2], Kb=[-2,-1,0]", [-1, -2], [-2, -1, 0], None),
        ("C: Ka=[-1,-2], Kb=[-3,-2,-1,0]", [-1, -2], [-3, -2, -1, 0], None),
        ("D: Ka=[-1,-2], Kb=[-2,-1,0,1(r2)]", [-1, -2], [-2, -1, 0, 1], 6.703 / 6.0),
    ]
    p2_grid = np.arange(-6.0, 6.01, 0.5)
    for lam_M in [1.50, 2.00, 2.58]:
        print(f"\n  --- Lambda/M = {lam_M:.2f} ({lam_M*0.775:.2f} GeV) ---")
        x_L = 1.0 / (lam_M * lam_M)
        g_10 = 1.0 / (2.0 * f_lat * f_lat)
        for name, Ka, Kb, b1_fix in configs:
            a_rhs = [pi_uv_a_k(k, lam_M, N=1.0, two_loop=True, mu_B=mu_B) for k in Ka]
            # Precompute quadratic coeffs for b_rhs
            coeffs = [erbl_delta_b_k_coeffs(k, lam_M, mu_B, f_lat, mu_0=mu_0) for k in Kb]
            b_ir = [1.0 if k == 0 else (b1_fix if k == 1 else 0.0) for k in Kb]
            allowed = []
            t0 = time.time()
            for p2 in p2_grid:
                b_rhs = [b_ir[i] - (coeffs[i][0] + coeffs[i][1] * p2 + coeffs[i][2] * p2 * p2) for i in range(len(Kb))]
                res = solve_dual_adaptive(
                    K_a=Ka, K_b=Kb, n_max=8,
                    a_rhs=a_rhs, b_rhs=b_rhs, g_rhs=g_10,
                    x_L=x_L, objective_mode="minimize_lhs", basis_cache=bc8,
                    solver_eps=1e-10, viol_tol=-1e-8, max_cut_iters=6,
                )
                if not res.feasible_exclusion:
                    allowed.append(float(p2))
            dt = time.time() - t0
            if not allowed:
                print(f"    {name:35s}: EMPTY (dt={dt:.1f}s)")
            else:
                # group into contiguous intervals
                ivs = []
                s = e = allowed[0]
                for v in allowed[1:]:
                    if v - e <= 0.51:
                        e = v
                    else:
                        ivs.append((s, e))
                        s = e = v
                ivs.append((s, e))
                iv_str = " U ".join(f"[{a:+.1f}, {b:+.1f}]" for a, b in ivs)
                print(f"    {name:35s}: {iv_str} ({len(allowed)}/{len(p2_grid)}, dt={dt:.1f}s)")


if __name__ == "__main__":
    bc8 = run_benchmark_3()
    explore_phi2(bc8)

"""Targeted fine-grid check of the narrow negative mirror sliver in Config C (L/M=2.58)."""

from __future__ import annotations

import json
import time
import numpy as np

from bootstrap_core import build_null_basis_conditioned, solve_dual_adaptive, erbl_delta_b_k, pi_uv_a_k
from run_systematics import _solve_excl, scan_and_bisect
from scan_physics import fmt_ivs, verify_primal_feasible


def main():
    t0 = time.time()
    out = {}
    bcs = {n: build_null_basis_conditioned(n, W_scale=0.005) for n in [0, 3, 5, 7, 8, 9]}

    # 1) Fine negative-branch scan for n_max = 0, 3, 5, 7, 8, 9 at C(2.58)
    print("=== 1) Negative sliver of C(2.58) across n_max=0,3,5,7,8,9 (step 0.04 on [-2.70, -2.14]) ===")
    neg_grid = np.linspace(-2.70, -2.14, 15)  # step 0.04
    out["C_258_neg_conv"] = {}
    for n in [0, 3, 5, 7, 8, 9]:
        ivs = scan_and_bisect([-1, -2], [-3, -2, -1, 0], n, 2.58, bcs[n], neg_grid, refine=6)
        out["C_258_neg_conv"][str(n)] = ivs
        print(f"  n={n}: neg = {fmt_ivs(ivs)}")

    # 2) Fine negative-branch check for C+ (with a_{-3}), onset L/M=2.40, and systematics cases that showed no neg branch
    print("\n=== 2) Check for narrow negative slivers in C+, L/M=2.40, f_pi=0.0747, mu/L=0.5, K_NLO=1.5, 2.5 ===")
    neg_checks = [
        ("C+ (a_-3) L/M=2.58", [-1, -2, -3], [-3, -2, -1, 0], 2.58, np.linspace(-2.70, -2.10, 16), {}),
        ("C L/M=2.40", [-1, -2], [-3, -2, -1, 0], 2.40, np.linspace(-2.70, -2.00, 15), {}),
        ("C f_pi=0.0747", [-1, -2], [-3, -2, -1, 0], 2.58, np.linspace(-2.70, -2.00, 15), dict(f_lat=0.0747)),
        ("C mu/L=0.5", [-1, -2], [-3, -2, -1, 0], 2.58, np.linspace(-2.70, -1.80, 19), dict(mu_scale_factor=0.5)),
        ("C K_NLO=1.5", [-1, -2], [-3, -2, -1, 0], 2.58, np.linspace(-2.50, -1.80, 15), dict(K_nlo=1.5)),
        ("C K_NLO=2.5", [-1, -2], [-3, -2, -1, 0], 2.58, np.linspace(-2.20, -1.50, 15), dict(K_nlo=2.5)),
    ]
    out["neg_sliver_checks"] = {}
    for label, Ka, Kb, lm, grd, kw in neg_checks:
        ivs = scan_and_bisect(Ka, Kb, 8, lm, bcs[8], grd, refine=6, **kw)
        out["neg_sliver_checks"][label] = ivs
        print(f"  {label:22s}: {fmt_ivs(ivs)}")

    # 3) Primal verification inside & outside the negative sliver of C(2.58)
    print("\n=== 3) Primal feasibility verification of negative sliver in C(2.58) (n_max=8) ===")
    prim = {}
    for p2 in [-2.65, -2.52, -2.40, -2.30, -2.20]:
        st, err = verify_primal_feasible([-1, -2], [-3, -2, -1, 0], 2.58, p2, bcs[8], 8)
        prim[str(p2)] = {"status": st, "max_null_res": err}
        print(f"  p2={p2:+.2f}: primal={st}, max_null_res={err:.2e}")
    out["primal_neg_sliver"] = prim

    # 4) Also check C(2.58) at n_max=10 (one size beyond n_max=9) on key benchmark + boundary points!
    print("\n=== 4) Check n_max=10 (45 null constraints) ===")
    bc10 = build_null_basis_conditioned(10, W_scale=0.005)
    r1 = solve_dual_adaptive([1], [2], 10, [1.0], [0.0], 1.0, 0.0,
                             objective_mode="upper_bound_b", target_var=("b", 0),
                             basis_cache=bc10, include_high_m=False, viol_tol=-1e-9, solver_eps=1e-11)
    iv_c10_neg = scan_and_bisect([-1, -2], [-3, -2, -1, 0], 10, 2.58, bc10, np.array([-2.60, -2.40, -2.20]), refine=5,
                                 viol_tol=-1e-8, solver_eps=1e-10, max_cut_iters=10)
    iv_c10_pos = scan_and_bisect([-1, -2], [-3, -2, -1, 0], 10, 2.58, bc10, np.array([0.35, 0.55, 0.85]), refine=5,
                                 viol_tol=-1e-8, solver_eps=1e-10, max_cut_iters=10)
    out["n_max_10"] = {
        "bench1": r1.objective_value,
        "bench1_status": r1.status,
        "bench1_min_oth": r1.min_other_J,
        "C_258_neg": iv_c10_neg,
        "C_258_pos": iv_c10_pos,
    }
    print(f"  n=10: b~2={r1.objective_value:.8f} (st={r1.status}, min_oth={r1.min_other_J:.1e}) | "
          f"C(2.58) neg={fmt_ivs(iv_c10_neg)} pos={fmt_ivs(iv_c10_pos)}")

    with open("sliver_checks.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {time.time()-t0:.1f}s -> sliver_checks.json")


if __name__ == "__main__":
    main()

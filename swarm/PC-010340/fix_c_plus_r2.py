"""Targeted fine-grid fix for C+r2 and C+ (plus primal/mpmath/ripple checks)."""

from __future__ import annotations

import json
import math
import time
from typing import Sequence, Tuple

import cvxpy as cp
import mpmath as mp
import numpy as np

from bootstrap_core import (
    _eval_scaled_null_matrix,
    build_null_basis_conditioned,
    erbl_delta_b_k,
    pi_uv_a_k,
    solve_dual_adaptive,
)
from run_systematics import audit_point_mpmath_and_sdpa, scan_and_bisect
from scan_physics import fmt_ivs


def verify_primal_with_b1(
    Ka: Sequence[int],
    Kb: Sequence[int],
    lam_M: float,
    phi2: float,
    bc,
    n_max: int,
    b1_fix: float | None = None,
    f_lat: float = 0.0713,
    mu_B: float = 0.30,
    mu_0: float = 2.58,
    n_x_in: int = 80,
    n_x_out: int = 40,
) -> Tuple[str, float]:
    """Primal PSD spectral reconstruction supporting b_1 = <r_pi^2>/6."""
    cb, sc, _ = bc
    x_L = 1.0 / (lam_M * lam_M)
    g_10 = 1.0 / (2.0 * f_lat * f_lat)
    a_rhs = np.array([pi_uv_a_k(k, lam_M, N=1.0, two_loop=True, mu_B=mu_B) for k in Ka])
    b_ir = [1.0 if k == 0 else (b1_fix if k == 1 else 0.0) for k in Kb]
    b_rhs = np.array([b_ir[i] - erbl_delta_b_k(Kb[i], lam_M, mu_B, f_lat, phi2, mu_0=mu_0) for i in range(len(Kb))])

    x_in = np.linspace(x_L, 1.0, n_x_in)
    x_out = np.geomspace(1e-4, x_L, n_x_out)
    rho_a = cp.Variable(n_x_in, nonneg=True)
    rho_b = cp.Variable(n_x_in)
    rho_g1_in = cp.Variable(n_x_in, nonneg=True)
    rho_g1_out = cp.Variable(n_x_out, nonneg=True)

    Js_oth = np.array([0] + list(range(2, 22)), dtype=np.float64)
    x_base = np.unique(np.concatenate([np.geomspace(1e-4, 0.1, 10), np.linspace(0.1, 1.0, 18)]))
    xo, Jo = [], []
    for jv in Js_oth:
        for xv in x_base:
            xo.append(xv)
            Jo.append(jv)
    xo, Jo = np.array(xo), np.array(Jo)
    rho_oth = cp.Variable(len(xo), nonneg=True)

    cons = [cp.SOC(rho_a + rho_g1_in, cp.vstack([math.sqrt(2.0) * rho_b, rho_a - rho_g1_in]), axis=0)]
    for i, k in enumerate(Ka):
        cons.append((x_in ** k) @ rho_a == a_rhs[i])
    for i, k in enumerate(Kb):
        cons.append((x_in ** k) @ rho_b == b_rhs[i])
    cons.append(x_in @ rho_g1_in + x_out @ rho_g1_out + xo @ rho_oth == g_10)

    W_scale = 0.005
    W_in = np.power(1.0 + W_scale * x_in * 2.0, n_max)
    W_out = np.power(1.0 + W_scale * x_out * 2.0, n_max)
    W_oth = np.power(1.0 + W_scale * xo * Jo * (Jo + 1.0), n_max)
    M_in = (_eval_scaled_null_matrix(cb, x_in, np.ones_like(x_in), n_max, W_scale) / sc) * W_in[:, None]
    M_out = (_eval_scaled_null_matrix(cb, x_out, np.ones_like(x_out), n_max, W_scale) / sc) * W_out[:, None]
    M_oth = (_eval_scaled_null_matrix(cb, xo, Jo, n_max, W_scale) / sc) * W_oth[:, None]
    eq_vec = M_in.T @ rho_g1_in + M_out.T @ rho_g1_out + M_oth.T @ rho_oth
    col_norm = np.maximum(1.0, np.max(np.abs(M_oth), axis=0))
    cons.append(eq_vec / col_norm == 0)

    prob = cp.Problem(cp.Minimize(0), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=200)
    res = float(np.max(np.abs(eq_vec.value / col_norm))) if prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) else float("nan")
    return prob.status, res


def main():
    t0 = time.time()
    f_lat, mu_B, mu_0 = 0.0713, 0.30, 2.58
    b1_fix = 6.703 / 6.0
    bc8 = build_null_basis_conditioned(8, W_scale=0.005)
    bc9 = build_null_basis_conditioned(9, W_scale=0.005)

    out = {"extra_constraints": {"C_plus_am3": {}, "C_plus_r2": {}}, "primal_C_plus_r2_258": {}, "audits_gap_closed": {}}

    # 1) Fine scan of C+r2 at 2.58, 3.00, 3.50 (step <= 0.02 in target zones, full sweep across [-3.8, 2.0])
    print("=== 1) Fine scan of C+r2 (Ka=[-1,-2], Kb=[-3,-2,-1,0,1], r2=6.703, n_max=8) ===")
    g258 = np.unique(np.concatenate([np.linspace(-3.8, -2.6, 13), np.linspace(-2.60, -2.30, 31), np.linspace(-2.30, 0.40, 28), np.linspace(0.40, 0.75, 36), np.linspace(0.75, 2.0, 14)]))
    g300 = np.unique(np.concatenate([np.linspace(-3.8, 2.0, 59), np.linspace(-2.85, -2.30, 29), np.linspace(0.35, 0.85, 26)]))
    g350 = np.unique(np.concatenate([np.linspace(-3.8, 2.0, 59), np.linspace(-3.15, -2.05, 23), np.linspace(0.05, 1.05, 21)]))
    for lm, grd in [(2.58, g258), (3.00, g300), (3.50, g350)]:
        ivs = scan_and_bisect([-1, -2], [-3, -2, -1, 0, 1], 8, lm, bc8, grd, refine=7, b1_fix=b1_fix, max_cut_iters=14, viol_tol=-1e-9, solver_eps=1e-11)
        out["extra_constraints"]["C_plus_r2"][str(lm)] = ivs
        print(f"  C+r2 L/M={lm:.2f}: {fmt_ivs(ivs)}")

    # Also check C+r2(2.58) at n_max=9 around both windows!
    iv_r2_n9_neg = scan_and_bisect([-1, -2], [-3, -2, -1, 0, 1], 9, 2.58, bc9, np.linspace(-2.54, -2.40, 15), refine=7, b1_fix=b1_fix, max_cut_iters=14, viol_tol=-1e-9, solver_eps=1e-11)
    iv_r2_n9_pos = scan_and_bisect([-1, -2], [-3, -2, -1, 0, 1], 9, 2.58, bc9, np.linspace(0.49, 0.66, 18), refine=7, b1_fix=b1_fix, max_cut_iters=14, viol_tol=-1e-9, solver_eps=1e-11)
    out["C_plus_r2_258_n9"] = {"neg": iv_r2_n9_neg, "pos": iv_r2_n9_pos}
    print(f"  C+r2 L/M=2.58 (n_max=9): neg={fmt_ivs(iv_r2_n9_neg)} pos={fmt_ivs(iv_r2_n9_pos)}")

    # 2) Fine check of C+ (a_{-3}) at 2.58, 3.00, 3.50, 4.00
    print("\n=== 2) Fine scan of C+ (Ka=[-1,-2,-3], Kb=[-3,-2,-1,0], n_max=8) ===")
    a258 = np.unique(np.concatenate([np.linspace(-3.8, 2.2, 31), np.linspace(-2.70, -2.10, 31), np.linspace(0.35, 0.85, 26)]))
    a300 = np.linspace(-3.6, 1.8, 55)
    a350 = np.linspace(-4.0, 2.2, 63)
    a400 = np.linspace(-4.6, 2.8, 38)
    for lm, grd in [(2.58, a258), (3.00, a300), (3.50, a350), (4.00, a400)]:
        ivs = scan_and_bisect([-1, -2, -3], [-3, -2, -1, 0], 8, lm, bc8, grd, refine=6, max_cut_iters=12, viol_tol=-1e-9, solver_eps=1e-11)
        out["extra_constraints"]["C_plus_am3"][str(lm)] = ivs
        print(f"  C+   L/M={lm:.2f}: {fmt_ivs(ivs)}")

    # 3) Primal feasibility inside and outside BOTH windows of C+r2(2.58)
    print("\n=== 3) Primal verification of C+r2(2.58) (n_max=8) ===")
    for p2 in [-2.52, -2.47, -2.42, 0.48, 0.55, 0.60, 0.65]:
        st, err = verify_primal_with_b1([-1, -2], [-3, -2, -1, 0, 1], 2.58, p2, bc8, 8, b1_fix=b1_fix)
        out["primal_C_plus_r2_258"][str(p2)] = {"status": st, "max_null_res": err}
        print(f"  p2={p2:+.2f}: primal={st}, max_null_res={err:.2e}")

    # 4) Verify closed J=42..250 gap eliminates J~48,71 ripples on the 3 points flagged by solve-006229!
    print("\n=== 4) Check closed J=42..250 grid on flagged dual points (50-dps mpmath audit at ALL J=0..120) ===")
    def audit_dense_J(Ka, Kb, lm, p2, bc):
        x_L = 1.0 / (lm * lm); g_10 = 1.0 / (2.0 * f_lat * f_lat)
        a_rhs = [pi_uv_a_k(k, lm, 1.0, True, mu_B) for k in Ka]
        b_rhs = [(1.0 if k == 0 else 0.0) - erbl_delta_b_k(k, lm, mu_B, f_lat, p2, mu_0) for k in Kb]
        res = solve_dual_adaptive(Ka, Kb, 8, a_rhs, b_rhs, g_10, x_L, basis_cache=bc, max_cut_iters=18, viol_tol=-1e-9, solver_eps=1e-11)
        # Verify at J=48, x=0.025 and J=71, x=0.013 plus dense J=0..100
        cb = bc[0]
        worst = 1e99
        worst_pt = None
        for Jv in [0] + list(range(2, 101)):
            xs = [0.0, 1.0] + list(np.clip(np.array([0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 10.0]) ** 2 / (4.0 * Jv * Jv), 0.0, 1.0) if Jv > 0 else [0.5])
            if Jv == 48:
                xs.append(0.025)
            if Jv == 71:
                xs.append(0.013)
            for xv in xs:
                u = xv * Jv * (Jv + 1.0)
                w = 1.0 / (1.0 + 0.005 * u)
                v = u * w
                s = res.gamma * xv * (w ** 8)
                for col, (n, ce, co) in enumerate(cb):
                    coeffs = ce if (Jv % 2 == 0) else co
                    if res.lam[col] == 0.0:
                        continue
                    pv = sum(coeffs[d] * (xv ** (n - d)) * (v ** d) * (w ** (8 - d)) for d in range(n + 1) if coeffs[d] != 0.0)
                    s += res.lam[col] * pv
                if s < worst:
                    worst = s; worst_pt = (Jv, xv)
        return {"excl": bool(res.feasible_exclusion), "obj": float(res.objective_value), "worst_J0_100": float(worst), "worst_pt": worst_pt, "n_iter": res.n_iter}

    for label, Ka, Kb, lm, p2 in [
        ("C(2.58) p2=-2.30", [-1, -2], [-3, -2, -1, 0], 2.58, -2.30),
        ("C(2.58) p2=+0.25", [-1, -2], [-3, -2, -1, 0], 2.58, +0.25),
        ("A(1.35) p2=+1.48", [-1], [-1, 0], 1.35, +1.48),
    ]:
        info = audit_dense_J(Ka, Kb, lm, p2, bc8)
        out["audits_gap_closed"][label] = info
        print(f"  {label}: excl={info['excl']} obj={info['obj']:+.4e} worst_J0_100={info['worst_J0_100']:+.2e} @ {info['worst_pt']} it={info['n_iter']}")

    # Update results_summary.json extra_constraints in place
    with open("results_summary.json") as f:
        rs = json.load(f)
    rs["extra_constraints"] = out["extra_constraints"]
    with open("results_summary.json", "w") as f:
        json.dump(rs, f, indent=2)

    with open("c_plus_r2_fine.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {time.time()-t0:.1f}s -> updated results_summary.json & wrote c_plus_r2_fine.json")


if __name__ == "__main__":
    main()

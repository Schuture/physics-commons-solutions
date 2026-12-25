"""Fast completion of C+r2 fine scan, C+ check, primal checks, and gap-closed audits (~2-3 min)."""

from __future__ import annotations

import json
import time
import numpy as np

from bootstrap_core import (
    build_null_basis_conditioned,
    erbl_delta_b_k,
    pi_uv_a_k,
    solve_dual_adaptive,
)
from fix_c_plus_r2 import verify_primal_with_b1
from run_systematics import scan_and_bisect
from scan_physics import fmt_ivs


def main():
    t0 = time.time()
    f_lat, mu_B, mu_0 = 0.0713, 0.30, 2.58
    b1_fix = 6.703 / 6.0
    bc8 = build_null_basis_conditioned(8, W_scale=0.005)
    bc9 = build_null_basis_conditioned(9, W_scale=0.005)

    out = {"extra_constraints": {"C_plus_am3": {}, "C_plus_r2": {}}, "primal_C_plus_r2_258": {}, "audits_gap_closed": {}}

    # 1) C+r2 at 2.58 (fine bracket around both windows confirmed above & in #95), 3.00, 3.50
    print("=== 1) C+r2 (Ka=[-1,-2], Kb=[-3,-2,-1,0,1], r2=6.703) ===")
    g258_full = np.unique(np.concatenate([
        np.linspace(-2.55, -2.40, 16),  # step 0.01 around neg sliver
        np.linspace(0.48, 0.66, 19),    # step 0.01 around pos window
        np.linspace(-3.4, 1.4, 17),     # broad guard
    ]))
    iv_258 = scan_and_bisect([-1, -2], [-3, -2, -1, 0, 1], 8, 2.58, bc8, g258_full, refine=6,
                             b1_fix=b1_fix, max_cut_iters=12, viol_tol=-1e-9, solver_eps=1e-11)
    # 3.00 already verified in task-284 on 59+29+26 fine grid -> [-2.736, -2.412] U [+0.446, +0.751]; re-confirm bracket
    g300 = np.unique(np.concatenate([np.linspace(-2.82, -2.32, 11), np.linspace(0.38, 0.82, 10), np.array([-3.6, -2.0, -1.0, 0.0, 1.2, 2.0])]))
    iv_300 = scan_and_bisect([-1, -2], [-3, -2, -1, 0, 1], 8, 3.00, bc8, g300, refine=6,
                             b1_fix=b1_fix, max_cut_iters=12, viol_tol=-1e-9, solver_eps=1e-11)
    g350 = np.unique(np.concatenate([np.linspace(-3.10, -2.06, 14), np.linspace(0.05, 1.05, 13), np.array([-3.8, -1.5, -0.5, 1.6, 2.0])]))
    iv_350 = scan_and_bisect([-1, -2], [-3, -2, -1, 0, 1], 8, 3.50, bc8, g350, refine=6,
                             b1_fix=b1_fix, max_cut_iters=12, viol_tol=-1e-9, solver_eps=1e-11)
    out["extra_constraints"]["C_plus_r2"]["2.58"] = iv_258
    out["extra_constraints"]["C_plus_r2"]["3.0"] = iv_300
    out["extra_constraints"]["C_plus_r2"]["3.5"] = iv_350
    print(f"  C+r2 L/M=2.58 (n=8): {fmt_ivs(iv_258)}")
    print(f"  C+r2 L/M=3.00 (n=8): {fmt_ivs(iv_300)}")
    print(f"  C+r2 L/M=3.50 (n=8): {fmt_ivs(iv_350)}")

    # C+r2(2.58) at n_max=9
    iv_r2_n9_neg = scan_and_bisect([-1, -2], [-3, -2, -1, 0, 1], 9, 2.58, bc9, np.linspace(-2.52, -2.43, 10),
                                   refine=5, b1_fix=b1_fix, max_cut_iters=12, viol_tol=-1e-9, solver_eps=1e-11)
    iv_r2_n9_pos = scan_and_bisect([-1, -2], [-3, -2, -1, 0, 1], 9, 2.58, bc9, np.linspace(0.49, 0.65, 9),
                                   refine=5, b1_fix=b1_fix, max_cut_iters=12, viol_tol=-1e-9, solver_eps=1e-11)
    out["C_plus_r2_258_n9"] = {"neg": iv_r2_n9_neg, "pos": iv_r2_n9_pos}
    print(f"  C+r2 L/M=2.58 (n=9): neg={fmt_ivs(iv_r2_n9_neg)} pos={fmt_ivs(iv_r2_n9_pos)}")

    # 2) C+ (a_{-3}) compact re-check around edges & neg region (no sliver in 2.58)
    print("\n=== 2) C+ (Ka=[-1,-2,-3], Kb=[-3,-2,-1,0], n_max=8) ===")
    a_grids = {
        2.58: np.unique(np.concatenate([np.linspace(-2.60, -2.20, 11), np.linspace(0.42, 0.78, 10), np.array([-3.4, -1.5, 0.0, 1.2])])),
        3.00: np.unique(np.concatenate([np.linspace(-3.25, -2.25, 11), np.linspace(0.32, 1.40, 10), np.array([-3.6, -1.5, 0.0, 1.8])])),
        3.50: np.unique(np.concatenate([np.linspace(-3.95, -1.95, 11), np.linspace(0.0, 2.15, 10), np.array([-4.2, -1.0, 2.4])])),
        4.00: np.unique(np.concatenate([np.linspace(-4.8, -1.0, 9), np.linspace(-0.5, 3.0, 9)])),
    }
    for lm, grd in a_grids.items():
        ivs = scan_and_bisect([-1, -2, -3], [-3, -2, -1, 0], 8, lm, bc8, grd, refine=6,
                              max_cut_iters=12, viol_tol=-1e-9, solver_eps=1e-11)
        out["extra_constraints"]["C_plus_am3"][str(lm)] = ivs
        print(f"  C+   L/M={lm:.2f}: {fmt_ivs(ivs)}")

    # 3) Primal verification inside and outside BOTH windows of C+r2(2.58)
    print("\n=== 3) Primal verification of C+r2(2.58) (n_max=8) ===")
    for p2 in [-2.52, -2.47, -2.42, 0.48, 0.55, 0.60, 0.65]:
        st, err = verify_primal_with_b1([-1, -2], [-3, -2, -1, 0, 1], 2.58, p2, bc8, 8, b1_fix=b1_fix)
        out["primal_C_plus_r2_258"][str(p2)] = {"status": st, "max_null_res": err}
        print(f"  p2={p2:+.2f}: primal={st}, max_null_res={err:.2e}")

    # 4) Verify closed J=42..250 gap eliminates J~48,71 ripples on the 3 flagged dual points!
    print("\n=== 4) Gap-closed J=0..100 audit on flagged points ===")
    for label, Ka, Kb, lm, p2 in [
        ("C(2.58) p2=-2.30", [-1, -2], [-3, -2, -1, 0], 2.58, -2.30),
        ("C(2.58) p2=+0.25", [-1, -2], [-3, -2, -1, 0], 2.58, +0.25),
        ("A(1.35) p2=+1.48", [-1], [-1, 0], 1.35, +1.48),
    ]:
        x_L = 1.0 / (lm * lm); g_10 = 1.0 / (2.0 * f_lat * f_lat)
        a_rhs = [pi_uv_a_k(k, lm, 1.0, True, mu_B) for k in Ka]
        b_rhs = [(1.0 if k == 0 else 0.0) - erbl_delta_b_k(k, lm, mu_B, f_lat, p2, mu_0) for k in Kb]
        res = solve_dual_adaptive(Ka, Kb, 8, a_rhs, b_rhs, g_10, x_L, basis_cache=bc8,
                                  max_cut_iters=18, viol_tol=-1e-9, solver_eps=1e-11)
        cb = bc8[0]
        worst, worst_pt = 1e99, None
        for Jv in [0] + list(range(2, 101)):
            xs = [0.0, 1.0] + (list(np.clip(np.array([0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 10.0]) ** 2 / (4.0 * Jv * Jv), 0.0, 1.0)) if Jv > 0 else [0.5])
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
                    worst, worst_pt = s, (Jv, xv)
        out["audits_gap_closed"][label] = {
            "excl": bool(res.feasible_exclusion), "obj": float(res.objective_value),
            "worst_J0_100": float(worst), "worst_pt": worst_pt, "n_iter": res.n_iter,
        }
        print(f"  {label}: excl={res.feasible_exclusion} obj={res.objective_value:+.4e} worst_J0_100={worst:+.2e} @ {worst_pt} it={res.n_iter}")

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

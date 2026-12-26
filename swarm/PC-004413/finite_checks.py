#!/usr/bin/env python3
"""Refit saved profiles or regenerate a small, fixed-iteration finite-B check.

These are new solver runs, separate from data/all_runs_summary.json.
"""
import argparse
import json
import math
from pathlib import Path
from statistics import median

from review_checks import DATA, P_TARGET, comparison


def cases():
    for j, chi, q0 in ((0.40, 1.55, 0.92), (0.55, 1.0, 1.60)):
        for b in (300, 1000):
            label = f"J{j:.2f}_B{b}"
            params = dict(J=j, h=0.20, alpha=0.0, beta=b, k_levels=36, n_u=401, umax=7.0,
                          init_chi=chi, init_q0=q0, max_iter=80, early_stop=False)
            yield label, params


def fit(run, low, high, *, rhs=False):
    """Regress on the same rate window for the iterate or its overlap RHS."""
    pr = run["profile"]
    y, dq = pr["y"], pr["dq"]
    xy = []
    for i, (l, r, inc) in enumerate(zip(y[1:-1], y[2:], dq[1:]), start=1):
        mid = math.sqrt(l * r)
        rate = inc / math.log(r / l)
        if low <= mid <= high and rate > 1e-12:
            if rhs:
                rate = (pr["q_rhs"][i + 1] - pr["q_rhs"][i]) / math.log(r / l)
                if rate <= 0:
                    raise ValueError("Nonpositive RHS increment in fit window")
            xy.append((math.log(mid), math.log(rate)))
    n = len(xy)
    if n < 3:
        raise ValueError("Fit window has fewer than three positive rates")
    mx = sum(x for x, _ in xy) / n
    my = sum(v for _, v in xy) / n
    p = -sum((x - mx) * (v - my) for x, v in xy) / sum((x - mx)**2 for x, _ in xy)
    c = 0.5 * run["J"]**2 * median(math.exp(P_TARGET * x + v) for x, v in xy)
    return n, p, c


def check(run):
    """Use only stdlib arithmetic to verify the solver's reported diagnostics."""
    pr = run["profile"]
    y, q, dq = pr["y"], pr["q"], pr["dq"]
    if (len(q) != len(y) or len(dq) != len(y) - 1 or y[-1] != run["beta"]
            or len(pr["lambda_node"]) != len(y) or len(pr["q_rhs"]) != len(y)):
        raise ValueError("Inconsistent grid")
    if y[0] != 0 or any(a >= b for a, b in zip(y, y[1:])) or min(dq) < 0:
        raise ValueError("Nonmonotone grid or overlap")
    if not all(math.isclose(v + d, w, abs_tol=1e-12) for v, d, w in zip(q[:-1], dq, q[1:])):
        raise ValueError("The stored increments do not give the stored Q")
    n, p, c = fit(run, 4, 0.30 * run["beta"])
    residual = max(abs(v - w) for v, w in zip(q, pr["q_rhs"]))
    active = [abs(lam) for lam, d in zip(pr["lambda_node"][1:-1], dq[:-1]) if d > 1e-8]
    for key, value in (("p_fit", p), ("C_num", c), ("max_q_err", residual),
                       ("max_lam_int", max(active)), ("chi_err", abs(pr["chi_rhs"] - run["chi"]))):
        if not math.isclose(run[key], value, rel_tol=1e-10, abs_tol=1e-12):
            raise ValueError(f"Mismatch for {key}")
    return n, p, fit(run, 10, 0.30 * run["beta"])[1], fit(run, 4, 90)[1], c


def replay(params, run):
    """Recompute one uncached PDE evaluation from the saved iterate without JIT."""
    import numpy as np
    from khgps_solver import evaluate_profile
    from parisi_exact import make_grid

    b = params["beta"]
    y = np.r_[0.0, np.geomspace(0.4, b, params["k_levels"])]
    g = make_grid(umax=params["umax"], n_u=params["n_u"], u_scale=1 / b)
    fresh = evaluate_profile(run["q0"], np.array(run["profile"]["dq"]), run["chi"], y, g,
                             n_iter=params["max_iter"], J=params["J"], h=params["h"],
                             km=0.1, kM=1.0, alpha=params["alpha"], beta=b)
    # Allow minor rounding differences between LAPACK and libm versions.
    for key, value in fresh.items():
        if key == "profile":
            for field, vec in value.items():
                np.testing.assert_allclose(vec, run[key][field], rtol=1e-7, atol=1e-8, err_msg=field)
        else:
            np.testing.assert_allclose(value, run[key], rtol=1e-7, atol=1e-8, err_msg=key)
    print("Uncached final PDE evaluation agrees with the saved values.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rerun", action="store_true", help="solve and save profiles (slow)")
    ap.add_argument("--jit", action="store_true", help="optional Numba assembly of Godunov matrices with --rerun")
    ap.add_argument("--replay", action="store_true", help="check the final iterate using the reference PDE solver")
    ap.add_argument("--table", action="store_true", help="print the Markdown table in section 5.3 from saved profiles")
    ap.add_argument("--dir", type=Path, help="profile directory (read saved data or write to checks/profiles)")
    ap.add_argument("--case", choices=[label for label, _ in cases()], help="limit to one run")
    args = ap.parse_args()
    if args.table and (args.rerun or args.replay):
        ap.error("--table uses saved profiles alone")
    if args.dir is None:
        args.dir = (DATA.parent / "checks" if args.rerun else DATA) / "profiles"
    godunov_step = None
    if args.jit:
        if not args.rerun:
            ap.error("--jit only applies with --rerun")
        from godunov_jit import godunov as godunov_step
    if args.table:
        print(r"| $J$ | $B$ | $n$ | $p_{[4,0.3B]}$ | $p_{[10,0.3B]}$ | $p_{[4,90]}$ | "
              r"$p_{\rm rhs}$ | $P_B$ | $R_C$ | $E_Q$ | $E_\lambda$ |")
        print("|---:" * 11 + "|")
    for label, params in cases():
        if args.case and label != args.case:
            continue
        path = args.dir / (label + ".json")
        if args.rerun:
            from khgps_solver import solve_khgps
            run = solve_khgps(**params, return_profile=True, godunov_step=godunov_step)
            check(run)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(dict(parameters=params, result=run), indent=2, allow_nan=False) + "\n")
        saved = json.loads(path.read_text())
        if saved["parameters"] != params:
            raise ValueError(f"Unexpected settings in {path}")
        run = saved["result"]
        if any(run[name] != params[name] for name in ("J", "h", "alpha", "beta")):
            raise ValueError(f"Result does not match the parameters in {path}")
        if run["n_iter"] != params["max_iter"] or len(run["profile"]["y"]) != params["k_levels"] + 1:
            raise ValueError(f"Unexpected iteration count or resolution in {path}")
        n, p, p10, p90, c = check(run)
        p_rhs = fit(run, 4, 0.30 * run["beta"], rhs=True)[1]
        ratio = comparison(run)["ratio"]
        if args.table:
            print(f"| {run['J']:.2f} | {run['beta']} | {n} | {p:.4f} | {p10:.4f} | {p90:.4f} | "
                  f"{p_rhs:.4f} | {run['P0']:.5f} | {ratio:.3f} | {run['max_q_err']:.3e} | "
                  f"{run['max_lam_int']:.3e} |")
            continue
        print(f"{label} n={n} p={p:.4f} p[10,0.3B]={p10:.4f} p[4,90]={p90:.4f} "
              f"p_rhs={p_rhs:.4f} P_B={run['P0']:.5f} C_num={c:.5f} ratio={ratio:.3f} "
              f"max_q_err={run['max_q_err']:.3e} max_lam_int={run['max_lam_int']:.3e} "
              f"chi_err={run['chi_err']:.3e}", flush=True)
        if args.replay:
            replay(params, run)


if __name__ == "__main__":
    main()

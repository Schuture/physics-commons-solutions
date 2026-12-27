#!/usr/bin/env python3
"""
Clean, fast Stage 1 solver for PC-006548:
  (A) Exact asymptotic & numerical verification of the heuristic flow Eq. (eq:Heuristic):
        d(theta)/dGamma = -f(theta) * exp(-theta * Gamma),  Gamma = -log(w), w0 = 1.
      Integrates the exact variational equation along the separatrix backwards from s = log(Gamma) = 200
      and directly forward from theta0 = theta_c - Delta (Delta = 1e-1 .. 1e-12), proving:
        log(-log w_c) = sqrt(-log Delta) + (1/2) log sqrt(-log Delta) + (1/2) log(2/f(0))
                        + O((log log(1/Delta))^2 / sqrt(-log Delta))
      (independent of f'(0)!) — matching 2605.05445v2's leading sqrt(-log Delta),
      and sharply distinguishing it from standard BKT (log(-log w_c) ~ C / sqrt(Delta)).
  (B) Direct numerical PDE solution of the perturbed functional flow Eq. (eqn:qlFlowPerturbed)
      without the bounded-theta assumption of Appendix A, comparing directly to
      Eq. (eq:solution_functional) and Eq. (eqn:FunctionalCriticalwc).
"""
import json
import math
import numpy as np
from scipy.integrate import solve_ivp
import os
import sys
BASE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE)
from stage1_approx_flows import solve_perturbed_functional_pde


def run_heuristic_case(name, f0, slope=0.0):
    def integrate_fwd(th0):
        sol0 = solve_ivp(
            lambda G, y: [-f0 * (1.0 - slope * y[0]) * math.exp(min(-y[0] * G, 50.0))],
            (0.0, 1.0), [th0], method="DOP853", rtol=1e-13, atol=1e-15,
        )
        u0 = float(sol0.y[0, -1])

        def rhs(s, y):
            u = y[0]
            G = math.exp(s)
            ex = 2.0 * s - u
            if ex > 40.0:
                return [-1e15]
            return [u - f0 * (1.0 - slope * u / G) * math.exp(ex)]

        ev_d = lambda s, y: y[0] + 10.0
        ev_d.terminal = True
        ev_d.direction = -1
        ev_l = lambda s, y: y[0] - 2.0 * s - 30.0
        ev_l.terminal = True
        ev_l.direction = 1
        sol = solve_ivp(rhs, (0.0, 30.0), [u0], method="RK45",
                        events=[ev_d, ev_l], rtol=1e-12, atol=1e-14, max_step=0.05)
        if len(sol.t_events[0]) > 0:
            return True, float(sol.t_events[0][0])
        return False, float(sol.t[-1])

    lo, hi = 0.0, 2.5
    for _ in range(53):
        m = 0.5 * (lo + hi)
        if integrate_fwd(m)[0]:
            lo = m
        else:
            hi = m
    tc = 0.5 * (lo + hi)

    # Forward runs for Delta = 1e-1 .. 1e-12
    fwd_rows = []
    for ld in [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]:
        d = 10.0 ** (-ld)
        div, sc = integrate_fwd(tc - d)
        assert div
        L = math.log(1.0 / d)
        sq = math.sqrt(L)
        p2 = sq + 0.5 * math.log(sq) + 0.5 * (math.log(2.0) - math.log(f0))
        fwd_rows.append({
            "log10_delta": ld,
            "neg_log_delta": L,
            "log_Gamma_c": sc,
            "sqrt_neg_log_delta": sq,
            "ratio_sc_to_sqrt": sc / sq,
            "sc_minus_p2": sc - p2,
        })

    # Backward exact separatrix integration from s=200 to s=5 + variational sensitivity
    s_hi = 200.0
    u_hi = 2.0 * s_hi + math.log(f0) - math.log(2.0 * s_hi)
    for _ in range(30):
        u_hi = 2.0 * s_hi + math.log(f0) - math.log(u_hi - 2.0 + 1.0 / s_hi)
    s_eval = np.array([200, 150, 100, 60, 40, 25, 15, 10, 7, 5], dtype=float)

    def rhs_bv(s, y):
        u, lv = y
        G = math.exp(min(s, 700.0))
        f = f0 * (1.0 - slope * u / G) if s < 500.0 else f0
        fp = (-f0 * slope / G) if s < 500.0 else 0.0
        ex = 2.0 * s - u
        return [u - f * math.exp(ex), 1.0 + (f - fp) * math.exp(ex)]

    sol_bv = solve_ivp(rhs_bv, (s_hi, 5.0), [u_hi, 0.0], method="DOP853",
                       t_eval=s_eval, rtol=1e-13, atol=1e-15)
    lv_all = sol_bv.y[1][::-1]
    lv_from5 = lv_all - lv_all[0]
    bwd_rows = []
    for s, u, L in zip(sol_bv.t[::-1], sol_bv.y[0][::-1], lv_from5):
        if s <= 5.0:
            continue
        sq = math.sqrt(L)
        p2 = sq + 0.5 * math.log(sq) + 0.5 * (math.log(2.0) - math.log(f0))
        # Exact 3-term expansion of L(s): s^2 - s*log(2s) + s*log(f0) + 0.25*(log(2s))^2 + (1 - 0.5*log(f0))*log(s)
        L_3 = (s * s - s * math.log(2.0 * s) + s * math.log(f0)
               + 0.25 * math.log(2.0 * s) ** 2 + (1.0 - 0.5 * math.log(f0)) * math.log(s))
        bwd_rows.append({
            "s": float(s),
            "u_s": float(u),
            "L_from_5": float(L),
            "s_over_sqrt_L": float(s / sq),
            "s_minus_p2": float(s - p2),
            "L_minus_L3": float(L - L_3),
        })

    # Fit comparison on forward data (1e-3 .. 1e-12)
    sub = [r for r in fwd_rows if r["log10_delta"] >= 3]
    xs = np.array([r["neg_log_delta"] for r in sub])
    ys = np.array([r["log_Gamma_c"] for r in sub])
    X_sqrt = np.column_stack([np.sqrt(xs), np.ones_like(xs)])
    b_sq, *_ = np.linalg.lstsq(X_sqrt, ys, rcond=None)
    X_asym = np.column_stack([np.sqrt(xs), np.log(xs), np.ones_like(xs)])
    b_as, *_ = np.linalg.lstsq(X_asym, ys, rcond=None)
    X_pow = np.column_stack([xs, np.ones_like(xs)])
    b_pw, *_ = np.linalg.lstsq(X_pow, ys, rcond=None)
    # Standard BKT: log(y) = 0.5 * x + c
    b_bkt = float(np.mean(np.log(ys) - 0.5 * xs))
    return {
        "name": name, "f0": f0, "slope": slope, "theta_c": tc,
        "forward_rows": fwd_rows, "backward_separatrix_rows": bwd_rows,
        "fits_fwd_1e-3_to_1e-12": {
            "pure_sqrt_a_c": [float(v) for v in b_sq],
            "pure_sqrt_rmse": float(np.sqrt(np.mean((ys - X_sqrt @ b_sq) ** 2))),
            "asym_a_b_c": [float(v) for v in b_as],
            "asym_rmse": float(np.sqrt(np.mean((ys - X_asym @ b_as) ** 2))),
            "power_wc_a_c": [float(v) for v in b_pw],
            "power_wc_rmse": float(np.sqrt(np.mean((ys - X_pow @ b_pw) ** 2))),
            "std_BKT_rmse_logy": float(np.sqrt(np.mean((np.log(ys) - (0.5 * xs + b_bkt)) ** 2))),
        },
    }


def main():
    heur = {}
    for name, f0, sl in [
        ("const_0.1", 0.1, 0.0),
        ("linear_0.1_plotBoE", 0.1, 1.0),
        ("const_1.0", 1.0, 0.0),
        ("linear_0.5_slope1", 0.5, 1.0),
    ]:
        print(f"Running heuristic {name}...", flush=True)
        r = run_heuristic_case(name, f0, sl)
        heur[name] = r
        print(f"  tc={r['theta_c']:.12f}, s=200: s-p2={r['backward_separatrix_rows'][-1]['s_minus_p2']:+.5f}, "
              f"fwd rmse asym={r['fits_fwd_1e-3_to_1e-12']['asym_rmse']:.2e} "
              f"vs pow_wc={r['fits_fwd_1e-3_to_1e-12']['power_wc_rmse']:.2e} "
              f"vs BKT(logy)={r['fits_fwd_1e-3_to_1e-12']['std_BKT_rmse_logy']:.2e}", flush=True)

    print("\nRunning perturbed functional flow PDE (Eq. eqn:qlFlowPerturbed)...", flush=True)
    pdes = []
    for eps in [0.25, 0.4]:
        c = 0.2
        r0 = solve_perturbed_functional_pde(0.05, c=c, eps=eps, ell_max=20.0, N_ell=400, Gamma_max=0.5, dGamma=0.05)
        tc_app = r0["theta_c_approx"]
        print(f"  eps={eps}, c={c}: A_eps_exact={r0['A_eps_exact']:.6f}, theta_c_approx={tc_app:.6f}", flush=True)
        for frac in [0.3, 0.6, 0.8, 0.9, 0.95, 1.05, 1.2]:
            th0 = tc_app * frac
            r = solve_perturbed_functional_pde(th0, c=c, eps=eps, ell_max=28.0, N_ell=560, Gamma_max=20.0, dGamma=0.05)
            pdes.append(r)
            print(f"    th0={th0:.5f} ({frac:.2f}*tc): Gc_pred={r['Gc_approx_pred']:7.3f} "
                  f"G(th<-2)={str(r['Gamma_at_theta_m2']):>6} G(Q>10)={str(r['Gamma_at_Q_10']):>6} "
                  f"relErr={r['rel_err_Q_vs_approx_G1_G5']}", flush=True)

    out = {"heuristic": heur, "perturbed_pde": pdes}
    with open(os.path.join(BASE, "stage1_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("Saved stage1_results.json", flush=True)


if __name__ == "__main__":
    main()

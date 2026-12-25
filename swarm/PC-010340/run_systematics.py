"""Fast, thorough systematics, convergence (n_max=0..9), and independent audits for PC-010340.

Saves results_summary.json. Runtime target: ~4-6 minutes on 2 CPU threads.
"""

from __future__ import annotations

import json
import math
import time
from typing import Dict, List, Sequence, Tuple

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
from scan_physics import fmt_ivs


def _solve_excl(Ka, Kb, n_max, lam_M, p2, bc, f_lat=0.0713, mu_B=0.30, mu_0=2.58,
                b1_fix=None, two_loop_pi=True, frozen_log=False, mu_scale_factor=1.0,
                phi4_mu0=0.0, a_mult=None, K_nlo=1.0, max_cut_iters=10, viol_tol=-1e-8, solver_eps=1e-10):
    x_L = 1.0 / (lam_M * lam_M)
    g_10 = 1.0 / (2.0 * f_lat * f_lat)
    a_rhs = [
        pi_uv_a_k(k, lam_M, N=1.0, two_loop=two_loop_pi, mu_B=mu_B, mu_scale_factor=mu_scale_factor)
        * (a_mult[i] if a_mult else 1.0)
        for i, k in enumerate(Ka)
    ]
    b_ir = [1.0 if k == 0 else (b1_fix if k == 1 else 0.0) for k in Kb]
    if frozen_log:
        L0 = math.log((mu_0 / mu_B) ** 2)
        L = math.log((lam_M * mu_scale_factor / mu_B) ** 2)
        p2_L = p2 * ((L0 / L) ** (25.0 / 44.0))
        b_rhs = []
        for i, k in enumerate(Kb):
            A = 4.5 * (48.0 * math.pi ** 2 / 11.0) * (f_lat ** 2)
            # fixed log at Lambda*mu_scale_factor
            nodes, weights = np.polynomial.legendre.leggauss(256)
            psi = np.pi * nodes; w = np.pi * weights
            val = float(np.real(np.dot(w, np.exp(-1j * (k + 1) * psi) / (L + 1j * psi))) / (2.0 * np.pi))
            arc = A * ((1.0 + p2_L) ** 2) * ((-1.0) ** k) / (lam_M ** (2 * (k + 1))) * val
            b_rhs.append(b_ir[i] - K_nlo * arc)
    else:
        b_rhs = [
            b_ir[i] - K_nlo * erbl_delta_b_k(
                Kb[i], lam_M, mu_B, f_lat, p2, mu_0=mu_0,
                phi4_mu0=phi4_mu0, mu_scale_factor=mu_scale_factor, n_quad=256,
            )
            for i in range(len(Kb))
        ]
    return solve_dual_adaptive(
        Ka, Kb, n_max, a_rhs, b_rhs, g_10, x_L,
        objective_mode="minimize_lhs", basis_cache=bc,
        solver_eps=solver_eps, viol_tol=viol_tol, max_cut_iters=max_cut_iters,
    )


def scan_and_bisect(Ka, Kb, n_max, lam_M, bc, grid, refine=6, **kw) -> List[Tuple[float, float]]:
    flags = [_solve_excl(Ka, Kb, n_max, lam_M, float(p), bc, **kw).feasible_exclusion for p in grid]
    ivs = []
    i = 0
    while i < len(grid):
        if not flags[i]:
            j = i
            while j + 1 < len(grid) and not flags[j + 1]:
                j += 1
            lo = float(grid[i])
            if i > 0 and refine:
                a, b = lo, float(grid[i - 1])
                for _ in range(refine):
                    m = 0.5 * (a + b)
                    if _solve_excl(Ka, Kb, n_max, lam_M, m, bc, **kw).feasible_exclusion:
                        b = m
                    else:
                        a = m
                lo = a
            hi = float(grid[j])
            if j + 1 < len(grid) and refine:
                a, b = hi, float(grid[j + 1])
                for _ in range(refine):
                    m = 0.5 * (a + b)
                    if _solve_excl(Ka, Kb, n_max, lam_M, m, bc, **kw).feasible_exclusion:
                        b = m
                    else:
                        a = m
                hi = a
            ivs.append((round(lo, 4), round(hi, 4)))
            i = j + 1
        else:
            i += 1
    return ivs


def audit_point_mpmath_and_sdpa(Ka, Kb, n_max, lam_M, phi2, bc, f_lat=0.0713, mu_B=0.30, mu_0=2.58,
                                two_loop_pi=True, frozen_log=False, do_sdpa=True) -> Dict:
    res = _solve_excl(Ka, Kb, n_max, lam_M, phi2, bc, f_lat=f_lat, mu_B=mu_B, mu_0=mu_0,
                      two_loop_pi=two_loop_pi, frozen_log=frozen_log,
                      max_cut_iters=18, viol_tol=-1e-9, solver_eps=1e-11)
    x_L = 1.0 / (lam_M * lam_M)
    g_10 = 1.0 / (2.0 * f_lat * f_lat)
    a_rhs = [pi_uv_a_k(k, lam_M, N=1.0, two_loop=two_loop_pi, mu_B=mu_B) for k in Ka]
    if frozen_log:
        L0 = math.log((mu_0 / mu_B) ** 2)
        L = math.log((lam_M / mu_B) ** 2)
        p2_L = phi2 * ((L0 / L) ** (25.0 / 44.0))
        A = 4.5 * (48.0 * math.pi ** 2 / 11.0) * (f_lat ** 2)
        nodes, weights = np.polynomial.legendre.leggauss(512)
        psi = np.pi * nodes; w = np.pi * weights
        b_rhs = []
        for k in Kb:
            val = float(np.real(np.dot(w, np.exp(-1j * (k + 1) * psi) / (L + 1j * psi))) / (2.0 * np.pi))
            arc = A * ((1.0 + p2_L) ** 2) * ((-1.0) ** k) / (lam_M ** (2 * (k + 1))) * val
            b_rhs.append((1.0 if k == 0 else 0.0) - arc)
    else:
        b_rhs = [(1.0 if k == 0 else 0.0) - erbl_delta_b_k(k, lam_M, mu_B, f_lat, phi2, mu_0=mu_0, n_quad=512) for k in Kb]

    cb, sc, _ = bc
    old_dps = mp.mp.dps
    mp.mp.dps = 50
    try:
        def eval_Pg_mp(xv: float, Jv: int) -> mp.mpf:
            xm = mp.mpf(repr(float(xv)))
            u = xm * Jv * (Jv + 1)
            db = mp.mpf(1) + mp.mpf("0.005") * u
            v = u / db
            w = mp.mpf(1) / db
            s_sc = mp.mpf(repr(float(res.gamma))) * xm * (w ** n_max)
            for col, (n, ce, co) in enumerate(cb):
                coeffs = ce if (Jv % 2 == 0) else co
                lam_c = mp.mpf(repr(float(res.lam[col])))
                if lam_c == 0:
                    continue
                pv = mp.mpf(0)
                for d in range(n + 1):
                    if coeffs[d] != 0.0:
                        pv += mp.mpf(repr(float(coeffs[d]))) * (xm ** (n - d)) * (v ** d) * (w ** (n_max - d))
                s_sc += lam_c * pv
            return s_sc

        lhs_mp = mp.mpf(repr(float(res.gamma))) * mp.mpf(repr(float(g_10)))
        for i in range(len(Ka)):
            lhs_mp += mp.mpf(repr(float(res.alpha[i]))) * mp.mpf(repr(float(a_rhs[i])))
        for i in range(len(Kb)):
            lhs_mp += mp.mpf(repr(float(res.beta[i]))) * mp.mpf(repr(float(b_rhs[i])))

        min_in = min(
            float(
                0.5 * (
                    (Pa := sum(mp.mpf(repr(float(res.alpha[i]))) * (mp.mpf(repr(float(xv))) ** Ka[i]) for i in range(len(Ka)))
                           * (mp.mpf(1) + mp.mpf("0.005") * mp.mpf(repr(float(xv))) * 2) ** (-n_max))
                    + (Pg := eval_Pg_mp(float(xv), 1))
                    - mp.sqrt((Pa - Pg) ** 2 + 2 * (
                        sum(mp.mpf(repr(float(res.beta[i]))) * (mp.mpf(repr(float(xv))) ** Kb[i]) for i in range(len(Kb)))
                        * (mp.mpf(1) + mp.mpf("0.005") * mp.mpf(repr(float(xv))) * 2) ** (-n_max)
                    ) ** 2)
                )
            )
            for xv in np.linspace(x_L, 1.0, 51)
        )
        min_out = min(float(eval_Pg_mp(float(xv), 1)) for xv in np.linspace(0.0, x_L, 26))
        min_oth = min(
            float(eval_Pg_mp(float(xv), Jv))
            for Jv in [0, 2, 3, 4, 5, 7, 10, 15, 25, 60, 200, 1000, 10000]
            for xv in ([0.0, 0.2, 0.5, 0.8, 1.0] if Jv <= 25 else [0.0, 1.0, 1.0 / (Jv * Jv), 9.0 / (Jv * Jv)])
        )
    finally:
        mp.mp.dps = old_dps

    row = {
        "phi2": phi2,
        "excluded": bool(res.feasible_exclusion),
        "status": res.status,
        "lhs_mp": float(lhs_mp),
        "min_j1_in_mp": min_in,
        "min_j1_out_mp": min_out,
        "min_other_mp": min_oth,
        "n_iter": res.n_iter,
    }
    if do_sdpa:
        x_in = np.linspace(x_L, 1.0, 41)
        x_out = np.geomspace(1e-4, x_L, 21)
        xo, Jo = [], []
        for jv in [0] + list(range(2, 16)) + [20, 40]:
            for xv in ([0.0, 0.05, 0.25, 0.55, 0.8, 1.0] if jv <= 15 else [0.0, 1.0, 1.0 / (jv * jv), 4.0 / (jv * jv)]):
                xo.append(xv); Jo.append(jv)
        xo, Jo = np.array(xo), np.array(Jo)
        W_scale = 0.005
        na, nb, nl = len(Ka), len(Kb), len(cb)
        a_sc = np.array([max(1.0, x_L ** k) for k in Ka])
        b_sc = np.array([max(1.0, x_L ** k) for k in Kb])
        ua, ub, ug = cp.Variable(na), cp.Variable(nb), cp.Variable()
        ul = cp.Variable(nl) if nl else None
        w_in = (1.0 + W_scale * x_in * 2.0) ** (-n_max)
        Ma = np.column_stack([(x_in ** k) * w_in / a_sc[i] for i, k in enumerate(Ka)])
        Mb = np.column_stack([(x_in ** k) * w_in / b_sc[i] for i, k in enumerate(Kb)])
        Ml_in = _eval_scaled_null_matrix(cb, x_in, np.ones_like(x_in), n_max, W_scale) / sc
        Pa, Pb, Pg = Ma @ ua, Mb @ ub, ug * (x_in * w_in) + (Ml_in @ ul if nl else 0.0)
        cons = [ua <= 1, ua >= -1, ub <= 1, ub >= -1, ug <= 1, ug >= -1]
        for i in range(len(x_in)):
            cons.append(cp.bmat([[Pa[i], Pb[i] / math.sqrt(2.0)], [Pb[i] / math.sqrt(2.0), Pg[i]]]) >> 0)
        w_out = (1.0 + W_scale * x_out * 2.0) ** (-n_max)
        Ml_out = _eval_scaled_null_matrix(cb, x_out, np.ones_like(x_out), n_max, W_scale) / sc
        cons.append(ug * (x_out * w_out) + (Ml_out @ ul if nl else 0.0) >= 0)
        w_oth = (1.0 + W_scale * xo * Jo * (Jo + 1.0)) ** (-n_max)
        Ml_oth = _eval_scaled_null_matrix(cb, xo, Jo, n_max, W_scale) / sc
        cons.append(ug * (xo * w_oth) + (Ml_oth @ ul if nl else 0.0) >= 0)
        lhs = (np.array(a_rhs) / a_sc) @ ua + (np.array(b_rhs) / b_sc) @ ub + g_10 * ug
        prob = cp.Problem(cp.Minimize(lhs), cons)
        try:
            prob.solve(solver=cp.SDPA)
            row["sdpa_status"] = prob.status
            row["sdpa_lhs"] = float(prob.value) if prob.value is not None else float("nan")
        except Exception as e:
            row["sdpa_status"] = f"ERR:{e}"
            row["sdpa_lhs"] = float("nan")
    return row


def main():
    t0_all = time.time()
    out: Dict = {}
    f_lat, mu_B, mu_0 = 0.0713, 0.30, 2.58

    bcs = {n: build_null_basis_conditioned(n, W_scale=0.005) for n in [0, 3, 5, 7, 8, 9]}
    print(f"[init] bases built in {time.time()-t0_all:.1f}s")

    # 1) Exact feasibility onset of A, B, C
    print("\n=== 1) FEASIBILITY ONSET (n_max=8, 2-loop Pi) ===")
    onset = {"A": {}, "B": {}, "C": {}}
    # We already confirmed A: 1.28 EMPTY, 1.30 EMPTY, 1.35 [+1.167, +1.425], 1.40 [-3.778,-3.467] U [+1.145,+1.880]
    for lm in [1.30, 1.33, 1.35, 1.40]:
        ivs = scan_and_bisect([-1], [-1, 0], 8, lm, bcs[8], np.linspace(-4.2, 2.2, 25), refine=6)
        onset["A"][str(lm)] = ivs
        print(f"  A L/M={lm:.2f}: {fmt_ivs(ivs)}")
    for lm in [1.80, 1.85, 1.90, 1.95]:
        ivs = scan_and_bisect([-1, -2], [-2, -1, 0], 8, lm, bcs[8], np.linspace(0.4, 1.2, 9), refine=6)
        onset["B"][str(lm)] = ivs
        print(f"  B L/M={lm:.2f} (pos): {fmt_ivs(ivs)}")
    for lm in [2.35, 2.40, 2.45, 2.50, 2.58]:
        ivs = scan_and_bisect([-1, -2], [-3, -2, -1, 0], 8, lm, bcs[8], np.linspace(0.3, 1.0, 15), refine=6)
        onset["C"][str(lm)] = ivs
        print(f"  C L/M={lm:.2f} (pos): {fmt_ivs(ivs)}")
    out["onset"] = onset

    # 2) n_max convergence table (0, 3, 5, 7, 8, 9)
    print("\n=== 2) CONVERGENCE IN n_max (0, 3, 5, 7, 8, 9) ===")
    conv = {"bench1": {}, "bench2": {}, "B_258": {}, "C_258": {}, "C_300": {}}
    # Compact bracketing grids around known regions
    grid_b = np.array([-5.0, -4.2, -3.5, -2.5, -2.0, -1.0, 0.0, 0.25, 1.0, 1.8, 2.2, 2.6])
    grid_c258 = np.array([-3.4, -2.9, -2.6, -2.40, -2.2, -1.0, 0.0, 0.35, 0.50, 0.65, 0.85, 1.1])
    grid_c300 = np.array([-3.6, -3.0, -2.5, -2.0, -1.0, 0.0, 0.3, 0.7, 1.1, 1.5, 1.9])
    for n in [0, 3, 5, 7, 8, 9]:
        r1 = solve_dual_adaptive(
            [1], [2], n, [1.0], [0.0], 1.0, 0.0,
            objective_mode="upper_bound_b", target_var=("b", 0),
            basis_cache=bcs[n], include_high_m=False,
        )
        conv["bench1"][str(n)] = r1.objective_value
        lo, hi = 1.01, 1.60
        for _ in range(13):
            mid = 0.5 * (lo + hi)
            r2 = solve_dual_adaptive(
                [-1], [0], n, [1.0], [0.0], 1.0, 1.0 / (mid * mid),
                objective_mode="upper_bound_b", target_var=("b", 0),
                basis_cache=bcs[n], max_cut_iters=10, viol_tol=-1e-8, solver_eps=1e-10,
            )
            if r2.objective_value * mid / (4.0 * math.sqrt(3.0) * math.pi) < f_lat:
                lo = mid
            else:
                hi = mid
        conv["bench2"][str(n)] = round(0.5 * (lo + hi), 5)
        iv_b = scan_and_bisect([-1, -2], [-2, -1, 0], n, 2.58, bcs[n], grid_b, refine=6)
        iv_c = scan_and_bisect([-1, -2], [-3, -2, -1, 0], n, 2.58, bcs[n], grid_c258, refine=6)
        iv_c3 = scan_and_bisect([-1, -2], [-3, -2, -1, 0], n, 3.00, bcs[n], grid_c300, refine=6)
        conv["B_258"][str(n)] = iv_b
        conv["C_258"][str(n)] = iv_c
        conv["C_300"][str(n)] = iv_c3
        print(f"  n={n}: b~2={r1.objective_value:.7f} | L_min={conv['bench2'][str(n)]:.5f} | "
              f"B(2.58)={fmt_ivs(iv_b)} | C(2.58)={fmt_ivs(iv_c)} | C(3.0)={fmt_ivs(iv_c3)}")
    out["convergence"] = conv

    # 3) Systematics for Config C at L/M=2.58 (2.00 GeV), n_max=8
    print("\n=== 3) SYSTEMATICS FOR CONFIG C AT L/M=2.58 (2.00 GeV), n_max=8 ===")
    g_sys = np.linspace(-3.4, 1.4, 25)  # step 0.2
    cases = [
        ("central (2-loop Pi)", dict(f_lat=f_lat, mu_B=mu_B, mu_scale_factor=1.0, phi4_mu0=0.0, two_loop_pi=True, K_nlo=1.0, a_mult=None)),
        ("1-loop Pi", dict(f_lat=f_lat, mu_B=mu_B, mu_scale_factor=1.0, phi4_mu0=0.0, two_loop_pi=False, K_nlo=1.0, a_mult=None)),
        ("f_pi/sqrtN = 0.0679 (-1sig)", dict(f_lat=0.0679, mu_B=mu_B, mu_scale_factor=1.0, phi4_mu0=0.0, two_loop_pi=True, K_nlo=1.0, a_mult=None)),
        ("f_pi/sqrtN = 0.0747 (+1sig)", dict(f_lat=0.0747, mu_B=mu_B, mu_scale_factor=1.0, phi4_mu0=0.0, two_loop_pi=True, K_nlo=1.0, a_mult=None)),
        ("mu_B/m_rho = 0.29 (-1sig)", dict(f_lat=f_lat, mu_B=0.29, mu_scale_factor=1.0, phi4_mu0=0.0, two_loop_pi=True, K_nlo=1.0, a_mult=None)),
        ("mu_B/m_rho = 0.31 (+1sig)", dict(f_lat=f_lat, mu_B=0.31, mu_scale_factor=1.0, phi4_mu0=0.0, two_loop_pi=True, K_nlo=1.0, a_mult=None)),
        ("mu/Lambda = 0.5", dict(f_lat=f_lat, mu_B=mu_B, mu_scale_factor=0.5, phi4_mu0=0.0, two_loop_pi=True, K_nlo=1.0, a_mult=None)),
        ("mu/Lambda = 2.0", dict(f_lat=f_lat, mu_B=mu_B, mu_scale_factor=2.0, phi4_mu0=0.0, two_loop_pi=True, K_nlo=1.0, a_mult=None)),
        ("phi_4(mu0) = -0.2", dict(f_lat=f_lat, mu_B=mu_B, mu_scale_factor=1.0, phi4_mu0=-0.2, two_loop_pi=True, K_nlo=1.0, a_mult=None)),
        ("phi_4(mu0) = +0.2", dict(f_lat=f_lat, mu_B=mu_B, mu_scale_factor=1.0, phi4_mu0=+0.2, two_loop_pi=True, K_nlo=1.0, a_mult=None)),
        ("a_{-2} * 0.90 (-10% OPE)", dict(f_lat=f_lat, mu_B=mu_B, mu_scale_factor=1.0, phi4_mu0=0.0, two_loop_pi=True, K_nlo=1.0, a_mult=[1.0, 0.90])),
        ("a_{-2} * 1.10 (+10% OPE)", dict(f_lat=f_lat, mu_B=mu_B, mu_scale_factor=1.0, phi4_mu0=0.0, two_loop_pi=True, K_nlo=1.0, a_mult=[1.0, 1.10])),
        ("K_NLO = 1.5", dict(f_lat=f_lat, mu_B=mu_B, mu_scale_factor=1.0, phi4_mu0=0.0, two_loop_pi=True, K_nlo=1.5, a_mult=None)),
        ("K_NLO = 2.0", dict(f_lat=f_lat, mu_B=mu_B, mu_scale_factor=1.0, phi4_mu0=0.0, two_loop_pi=True, K_nlo=2.0, a_mult=None)),
        ("K_NLO = 2.5", dict(f_lat=f_lat, mu_B=mu_B, mu_scale_factor=1.0, phi4_mu0=0.0, two_loop_pi=True, K_nlo=2.5, a_mult=None)),
    ]
    syst = {}
    for label, kw in cases:
        ivs = scan_and_bisect([-1, -2], [-3, -2, -1, 0], 8, 2.58, bcs[8], g_sys, refine=6, **kw)
        syst[label] = ivs
        print(f"  {label:30s}: {fmt_ivs(ivs)}")
    out["systematics_C_258"] = syst

    # 4) Extra constraints: a_{-3} and charge radius r2=6.703 (fine grids to catch narrow slivers!)
    print("\n=== 4) EXTRA CONSTRAINTS: Ka=[-1,-2,-3] and charge radius b_1 (r2=6.703) ===")
    extra = {"C_plus_am3": {}, "C_plus_r2": {}}
    fine_am3 = {
        2.58: np.unique(np.concatenate([np.linspace(-2.70, -2.10, 31), np.linspace(0.35, 0.85, 26), np.linspace(-3.8, 2.2, 31)])),
        3.00: np.linspace(-3.6, 1.8, 55),
        3.50: np.linspace(-4.0, 2.2, 63),
        4.00: np.linspace(-4.6, 2.8, 38),
    }
    for lm in [2.58, 3.00, 3.50, 4.00]:
        ivs = scan_and_bisect([-1, -2, -3], [-3, -2, -1, 0], 8, lm, bcs[8], fine_am3[lm], refine=6)
        extra["C_plus_am3"][str(lm)] = ivs
        print(f"  C+ (a_-3) L/M={lm:.2f}: {fmt_ivs(ivs)}")
    fine_r2 = {
        2.58: np.unique(np.concatenate([np.linspace(-2.60, -2.30, 31), np.linspace(0.45, 0.70, 26), np.linspace(-3.8, 2.0, 30)])),
        3.00: np.unique(np.concatenate([np.linspace(-2.85, -2.30, 29), np.linspace(0.35, 0.85, 26), np.linspace(-3.8, 2.0, 30)])),
        3.50: np.unique(np.concatenate([np.linspace(-3.15, -2.05, 23), np.linspace(0.05, 1.05, 21), np.linspace(-3.8, 2.0, 30)])),
    }
    for lm in [2.58, 3.00, 3.50]:
        ivs = scan_and_bisect([-1, -2], [-3, -2, -1, 0, 1], 8, lm, bcs[8], fine_r2[lm], refine=6, b1_fix=6.703 / 6.0)
        extra["C_plus_r2"][str(lm)] = ivs
        print(f"  C+r2      L/M={lm:.2f}: {fmt_ivs(ivs)}")
    out["extra_constraints"] = extra

    # 5) Independent 50-dps mpmath audit + SDPA cross-check on Config C (L/M=2.58, n_max=8)
    print("\n=== 5) INDEPENDENT AUDIT: 50-dps mpmath + SDPA (Config C, L/M=2.58, n_max=8) ===")
    audit = []
    for p2 in [-3.0, -2.65, -1.0, 0.0, 0.25, 0.55, 0.85, 1.5]:
        row = audit_point_mpmath_and_sdpa([-1, -2], [-3, -2, -1, 0], 8, 2.58, p2, bcs[8], do_sdpa=True)
        audit.append(row)
        print(f"  p2={p2:+.2f}: excl={str(row['excluded']):5s} lhs={row['lhs_mp']:+.3e} "
              f"mp_in={row['min_j1_in_mp']:+.2e} mp_out={row['min_j1_out_mp']:+.2e} mp_oth={row['min_other_mp']:+.2e} "
              f"| SDPA={row['sdpa_status']} lhs={row['sdpa_lhs']:+.3e}")
    out["audit_C_258"] = audit

    # Degeneracy break test at p2 = -2.65 (frozen vs running)
    d_frz = audit_point_mpmath_and_sdpa([-1, -2], [-3, -2, -1, 0], 8, 2.58, -2.65, bcs[8], frozen_log=True, do_sdpa=False)
    d_run = audit_point_mpmath_and_sdpa([-1, -2], [-3, -2, -1, 0], 8, 2.58, -2.65, bcs[8], frozen_log=False, do_sdpa=False)
    print(f"  DEGEN BREAK p2=-2.65: FROZEN excl={d_frz['excluded']} (lhs={d_frz['lhs_mp']:+.3e}) | "
          f"RUNNING excl={d_run['excluded']} (lhs={d_run['lhs_mp']:+.3e}, mp_in={d_run['min_j1_in_mp']:+.2e}, mp_oth={d_run['min_other_mp']:+.2e})")
    out["degeneracy_break_test"] = {"frozen": d_frz, "running": d_run}

    with open("results_summary.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {time.time()-t0_all:.1f}s -> results_summary.json")


if __name__ == "__main__":
    main()

"""Reproducible independent on-shell three-body unitarity validation suite for PC-006686.

Tests continuum on-shell unitarity of the ladder amplitude D_inf^{(u,u), Q, J^P} (and
dressed K_{df,3} / T-matrix alpha_K) above 3 M_N with M_2 != 0, including P-wave pairs
(l_max = 1) and spin-1/2 Wigner rotations, using completely independent evaluators for
Delta_G^{Q, J^P}(E*; p, k), rho_2^{Q,(l)}(E*; q), and real-E* M_2^{Q,(j,l,s)}(E*; q).

Outputs checkpointed JSON to data/onshell_unitarity.json.
"""

import argparse
import json
import math
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from kinematics import build_JP_channels, qcotd_schaaf_sharpe
from fast_g import FastGProjector
from observables import solve_JP_point, make_cusp_real_mesh
from solver import measure_weights, eval_M2Q_diag
from onshell_unitarity import (
    IndependentDeltaG, _axis_angle_wigner_batch, _expm_wigner_single,
    indep_qcotd_nn, indep_rho2_Q, indep_M2_Q_real, indep_JP_channels,
    solve_and_prepare_D_evaluators, evaluate_D_onshell_unitarity,
    evaluate_T_onshell_unitarity, run_D_unitarity_eps_sequence,
)

DATA_DIR = os.path.join(HERE, "data")
os.makedirs(DATA_DIR, exist_ok=True)
OUT_PATH = os.path.join(DATA_DIR, "onshell_unitarity.json")


def _to_json(obj):
    if isinstance(obj, (np.floating, float)):
        return float(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.complexfloating, complex)):
        return {"re": float(obj.real), "im": float(obj.imag)}
    if isinstance(obj, np.ndarray):
        return [_to_json(x) for x in obj]
    if isinstance(obj, dict):
        return {str(k): _to_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_json(x) for x in obj]
    return obj


def _jp_lbl(J, P):
    return f"{int(round(2 * J))}/2{'+' if P > 0 else '-'}"


def stage_1_indep_evaluator_checks():
    print("[1/6] Independent Delta_G, Wigner expm, and two-body M2/rho2 checks ...", flush=True)
    rng = np.random.default_rng(2026)
    b1s = rng.uniform(-0.4, 0.4, (25, 3))
    b2s = rng.uniform(-0.4, 0.4, (25, 3))
    D_vec = _axis_angle_wigner_batch(b1s, b2s, inverse=True)
    wigner_expm_max = max(
        float(np.max(np.abs(D_vec[i] - _expm_wigner_single(b1s[i], b2s[i], inverse=True))))
        for i in range(25)
    )

    # Cross-check IndependentDeltaG vs FastGProjector.build_delta_G_grid (sanity only)
    E = 3.10
    ks = np.array([0.10, 0.15, 0.25, 0.30, 0.35])
    dG_vs_fastg = {}
    for J, P in [(0.5, +1), (0.5, -1), (1.5, +1), (1.5, -1)]:
        lbl = _jp_lbl(J, P)
        dG_i = IndependentDeltaG(J, P, lmax=1, include_wigner=True).eval_rect(E, ks, ks)
        dG_f = FastGProjector(J, P, lmax=1, n_x=16, include_wigner=True).build_delta_G_grid(E, ks)
        dG_vs_fastg[lbl] = float(np.max(np.abs(dG_i - dG_f)) / np.max(np.abs(dG_f)))

    # Independent 2-body unitarity check Im(M2) = |M2|^2 rho2 across all 4 nn channels
    chans = indep_JP_channels(0.5, +1, lmax=1)
    q_test = np.array([0.05, 0.15, 0.25, 0.35])
    M2_r = indep_M2_Q_real(chans, E, q_test)
    rho2_r = indep_rho2_Q(chans, E, q_test)
    err_2b = float(np.max(np.abs(M2_r.imag - (np.abs(M2_r) ** 2) * rho2_r) / np.maximum(np.abs(M2_r.imag), 1e-30)))

    res = {
        "axis_angle_vs_scipy_expm_max": wigner_expm_max,
        "indep_dG_vs_fastg_sanity_rel": dG_vs_fastg,
        "indep_2body_unitarity_rel": err_2b,
    }
    print("  ", res, flush=True)
    return res


def stage_2_multi_JP_eps_convergence():
    print("[2/6] Multi-J^P on-shell D unitarity (S+P, Wigner ON, eps->0 convergence) ...", flush=True)
    E = 3.10
    configs = [
        (0.5, +1, [(4e-3, 120), (2e-3, 160), (1e-3, 220), (5e-4, 280)]),
        (0.5, -1, [(4e-3, 120), (2e-3, 160), (1e-3, 220), (5e-4, 280)]),
        (1.5, +1, [(4e-3, 100), (2e-3, 140), (1e-3, 180)]),
        (1.5, -1, [(4e-3, 100), (2e-3, 140), (1e-3, 180)]),
    ]
    out = {}
    for (J, P, en_list) in configs:
        lbl = _jp_lbl(J, P)
        r = run_D_unitarity_eps_sequence(
            E, J, P, 0.25, 0.25, en_list,
            lmax=1, n_sub=24, n_x=14, n_quad=14, n_quad_inner=12, n_interp=18,
        )
        out[lbl] = r
        fin = [(row["eps"], f"{row['rel_max']:.3e}") for row in r["finite_eps"]]
        ex = {k: f"{v['rel_max']:.3e}" for k, v in r["extrap_eps0"].items()}
        print(f"  {lbl} (0.25,0.25): finite={fin}, extrap={ex}", flush=True)
    return out


def stage_3_kinematics_and_pwave_only():
    print("[3/6] Off-diagonal (0.15,0.25), high-p (0.35,0.35), and pure P-wave-only (M2_1S0=0) ...", flush=True)
    E = 3.10
    res = {}

    # 3a. Off-diagonal inside exchange cut: (0.15, 0.25) in 1/2+
    r_off = run_D_unitarity_eps_sequence(
        E, 0.5, +1, 0.15, 0.25, [(4e-3, 120), (2e-3, 160), (1e-3, 220), (5e-4, 280)],
        lmax=1, n_sub=24, n_x=14, n_quad=14, n_quad_inner=12, n_interp=18,
    )
    res["1/2+_offdiag_015_025"] = r_off
    fin_off = [(x["eps"], f"{x['rel_max']:.3e}") for x in r_off["finite_eps"]]
    ex_off = {k: f"{v['rel_max']:.3e}" for k, v in r_off["extrap_eps0"].items()}
    print(f"  1/2+ (0.15,0.25): finite={fin_off}, extrap={ex_off}", flush=True)

    # 3b. High momentum p = k = 0.35 > k_0 = 0.3193 (where Method B fails by ~50%!)
    r_hi = run_D_unitarity_eps_sequence(
        E, 0.5, +1, 0.35, 0.35, [(4e-3, 120), (2e-3, 160), (1e-3, 220)],
        lmax=1, n_sub=24, n_x=14, n_quad=14, n_quad_inner=12, n_interp=18,
    )
    res["1/2+_highp_035_035"] = r_hi
    fin_hi = [(x["eps"], f"{x['rel_max']:.3e}") for x in r_hi["finite_eps"]]
    ex_hi = {k: f"{v['rel_max']:.3e}" for k, v in r_hi["extrap_eps0"].items()}
    print(f"  1/2+ (0.35,0.35): finite={fin_hi}, extrap={ex_hi}", flush=True)

    # 3c. Pure P-wave-only test: turn off 1S0 completely (qcotd(1S0) = 1e30 -> M2(1S0) = 0), keep 3P0,3P1,3P2 + Wigner ON!
    def qcotd_pwave_only_solver(j, l, s, q2, m_n=1.0):
        if l == 0:
            return np.full_like(np.asarray(q2, dtype=np.complex128), 1e30) if np.ndim(q2) > 0 else 1e30
        return qcotd_schaaf_sharpe(j, l, s, q2, m_n=m_n)

    def qcotd_pwave_only_indep(j, l, s, q2, m_n=1.0):
        if l == 0:
            return np.full_like(np.asarray(q2, dtype=np.float64), 1e30) if np.ndim(q2) > 0 else 1e30
        return indep_qcotd_nn(j, l, s, q2, m_n=m_n)

    r_pw = run_D_unitarity_eps_sequence(
        E, 0.5, +1, 0.25, 0.25, [(4e-3, 120), (2e-3, 160), (1e-3, 220), (5e-4, 280)],
        lmax=1, n_sub=24, n_x=14,
        qcotd_fn_solver=qcotd_pwave_only_solver, qcotd_fn_indep=qcotd_pwave_only_indep,
        n_quad=14, n_quad_inner=12, n_interp=18,
    )
    res["1/2+_pwave_only_025_025"] = r_pw
    fin_pw = [(x["eps"], f"{x['rel_max']:.3e}") for x in r_pw["finite_eps"]]
    ex_pw = {k: f"{v['rel_max']:.3e}" for k, v in r_pw["extrap_eps0"].items()}
    print(f"  1/2+ P-wave only: finite={fin_pw}, extrap={ex_pw}", flush=True)
    return res


def stage_4_grid_and_quad_convergence():
    print("[4/6] Grid-size (n_phys) and independent RHS quadrature convergence ...", flush=True)
    E = 3.10
    res = {}

    # 4a. Sweep n_phys at fixed eps = 1e-3 in 1/2+ at (0.25, 0.25)
    rows_12p = []
    D_list = []
    for n_p in [60, 100, 140, 200, 260]:
        ev = solve_and_prepare_D_evaluators(E, 1e-3, 0.5, +1, lmax=1, n_phys=n_p, n_sub=24, n_x=14)
        fp = ev["make_row_eval"](0.25)
        D_pk = fp([0.25])
        D_list.append(D_pk)
        out = evaluate_D_onshell_unitarity(E, 0.5, +1, 0.25, 0.25, D_pk, D_pk, fp, fp,
                                           n_quad=14, n_quad_inner=12, n_interp=18)
        rows_12p.append({
            "n_phys": n_p,
            "rel_max": out["rel_max"],
            "rel_frob": out["rel_frob"],
            "rel_S_block": out["rel_S_block"],
            "rel_P_block": out["rel_P_block"],
            "interp_err": out["interp_err"],
            "D00": complex(D_pk[0, 0]),
        })
    D_ref = D_list[-1]
    for row, Dm in zip(rows_12p, D_list):
        row["D_rel_vs_finest"] = float(np.max(np.abs(Dm - D_ref)) / np.max(np.abs(D_ref)))
    res["n_phys_sweep_12p_eps1e3"] = rows_12p
    print("  1/2+ eps=1e-3 n_phys:", [(r["n_phys"], f"unit={r['rel_max']:.4e}", f"dD={r['D_rel_vs_finest']:.2e}") for r in rows_12p], flush=True)

    # 4b. Sweep n_phys at fixed eps = 5e-4 in 1/2- at (0.25, 0.25)
    rows_12m = []
    D_list_m = []
    for n_p in [80, 140, 200, 280]:
        ev = solve_and_prepare_D_evaluators(E, 5e-4, 0.5, -1, lmax=1, n_phys=n_p, n_sub=24, n_x=14)
        fp = ev["make_row_eval"](0.25)
        D_pk = fp([0.25])
        D_list_m.append(D_pk)
        out = evaluate_D_onshell_unitarity(E, 0.5, -1, 0.25, 0.25, D_pk, D_pk, fp, fp,
                                           n_quad=14, n_quad_inner=12, n_interp=18)
        rows_12m.append({
            "n_phys": n_p,
            "rel_max": out["rel_max"],
            "rel_frob": out["rel_frob"],
            "rel_S_block": out["rel_S_block"],
            "rel_P_block": out["rel_P_block"],
            "interp_err": out["interp_err"],
        })
    D_ref_m = D_list_m[-1]
    for row, Dm in zip(rows_12m, D_list_m):
        row["D_rel_vs_finest"] = float(np.max(np.abs(Dm - D_ref_m)) / np.max(np.abs(D_ref_m)))
    res["n_phys_sweep_12m_eps5e4"] = rows_12m
    print("  1/2- eps=5e-4 n_phys:", [(r["n_phys"], f"unit={r['rel_max']:.4e}", f"dD={r['D_rel_vs_finest']:.2e}") for r in rows_12m], flush=True)

    # 4c. Independent RHS quadrature convergence check (fixed solver solution 1/2+, eps=1e-3, n_phys=200)
    ev = solve_and_prepare_D_evaluators(E, 1e-3, 0.5, +1, lmax=1, n_phys=200, n_sub=24, n_x=14)
    fp = ev["make_row_eval"](0.25)
    D_pk = fp([0.25])
    q_rows = []
    rhs_list = []
    for (nq, nqi, ni) in [(10, 8, 12), (14, 12, 18), (20, 16, 24)]:
        out = evaluate_D_onshell_unitarity(E, 0.5, +1, 0.25, 0.25, D_pk, D_pk, fp, fp,
                                           n_quad=nq, n_quad_inner=nqi, n_interp=ni)
        rhs_list.append(out["rhs"])
        q_rows.append({"n_quad": nq, "n_quad_inner": nqi, "n_interp": ni,
                       "rel_max": out["rel_max"], "interp_err": out["interp_err"]})
    rhs_ref = rhs_list[-1]
    for row, rm in zip(q_rows, rhs_list):
        row["rhs_rel_vs_finest"] = float(np.max(np.abs(rm - rhs_ref)) / np.max(np.abs(rhs_ref)))
    res["rhs_quad_convergence"] = q_rows
    print("  RHS quad conv:", [(r["n_quad"], f"rhs_diff={r['rhs_rel_vs_finest']:.2e}", f"interp={r['interp_err']:.2e}") for r in q_rows], flush=True)
    return res


def stage_5_negative_controls():
    print("[5/6] Negative-control mutation checks (old discrete uD vs independent on-shell unitarity) ...", flush=True)
    E = 3.10

    def _discrete_uD_tautology(G_mat, M2_vec, mu_vec):
        A = np.eye(len(mu_vec), dtype=np.complex128) + G_mat * (M2_vec * mu_vec)[None, :]
        d = np.linalg.solve(A, -G_mat)
        D = (M2_vec[:, None] * d) * M2_vec[None, :]
        dG = -(G_mat - G_mat.conj().T) / (2.0j)
        rho2 = -(1.0 / M2_vec - 1.0 / M2_vec.conj()) / (2.0j)
        lhs = (D - D.conj().T) / (2.0j)
        rhs = (
            (D * (mu_vec * rho2)[None, :]) @ D.conj().T
            + (M2_vec * rho2)[:, None] * D.conj().T
            + D * (rho2 * M2_vec.conj())[None, :]
            + (M2_vec[:, None] * dG) * M2_vec.conj()[None, :]
            + (M2_vec[:, None] * (dG * mu_vec[None, :])) @ D.conj().T
            + D @ ((mu_vec[:, None] * dG) * M2_vec.conj()[None, :])
            + (D @ ((mu_vec[:, None] * dG) * mu_vec[None, :])) @ D.conj().T
        )
        return float(np.max(np.abs(lhs - rhs)) / max(np.max(np.abs(lhs)), 1e-30))

    # Build small grid to demonstrate algebraic tautology of discrete uD under sign-flip, rescaling, and random G
    chans = build_JP_channels(0.5, +1, lmax=1)
    nc = len(chans)
    k_pts, w_pts = make_cusp_real_mesh(E, n_phys=60, n_sub=16)
    mu_vec = np.repeat(measure_weights(k_pts, w_pts).real, nc)
    fp_g = FastGProjector(0.5, +1, lmax=1, n_x=14, include_wigner=True)
    G_ok = fp_g.build_grid(E + 2e-3j, k_pts, k_pts, real_E_wigner=True)
    M2_ok = eval_M2Q_diag(chans, E + 2e-3j, k_pts, qcotd_schaaf_sharpe, 1.0).reshape(-1)
    rng = np.random.default_rng(7)
    G_rand = rng.standard_normal(G_ok.shape) + 1j * rng.standard_normal(G_ok.shape)
    G_rand = 0.5 * (G_rand + G_rand.T)

    tautology_demo = {
        "discrete_uD_physical": _discrete_uD_tautology(G_ok, M2_ok, mu_vec),
        "discrete_uD_sign_flipped_G": _discrete_uD_tautology(-G_ok, M2_ok, mu_vec),
        "discrete_uD_rescaled_1p2_G": _discrete_uD_tautology(1.2 * G_ok, M2_ok, mu_vec),
        "discrete_uD_random_G": _discrete_uD_tautology(G_rand, M2_ok, mu_vec),
    }

    # Now test independent on-shell unitarity (eps -> 0 deg2 from [4,2,1]e-3) under mutations!
    en_mut = [(4e-3, 100), (2e-3, 140), (1e-3, 180)]
    mutations = {}
    cases = [
        ("physical_baseline", dict(fermi_sign_solver=-1.0, G_scale_solver=1.0, include_wigner_solver=True, eps_sign=+1.0)),
        ("sign_flipped_G", dict(fermi_sign_solver=+1.0, G_scale_solver=1.0, include_wigner_solver=True, eps_sign=+1.0)),
        ("rescaled_1p2_G", dict(fermi_sign_solver=-1.0, G_scale_solver=1.2, include_wigner_solver=True, eps_sign=+1.0)),
        ("wigner_disabled_in_solver", dict(fermi_sign_solver=-1.0, G_scale_solver=1.0, include_wigner_solver=False, eps_sign=+1.0)),
        ("wrong_ieps_sign", dict(fermi_sign_solver=-1.0, G_scale_solver=1.0, include_wigner_solver=True, eps_sign=-1.0)),
    ]
    for name, kw in cases:
        es_signed = [(kw["eps_sign"] * ep, n_p) for ep, n_p in en_mut]
        r = run_D_unitarity_eps_sequence(
            E, 0.5, +1, 0.25, 0.25, es_signed,
            lmax=1, n_sub=24, n_x=14,
            include_wigner_solver=kw["include_wigner_solver"],
            include_wigner_indep=True,
            fermi_sign_solver=kw["fermi_sign_solver"],
            fermi_sign_indep=-1.0,
            G_scale_solver=kw["G_scale_solver"],
            n_quad=14, n_quad_inner=12, n_interp=16,
        )
        mutations[name] = {
            "eps_finest_rel_max": r["finite_eps"][-1]["rel_max"],
            "eps_finest_rel_S": r["finite_eps"][-1]["rel_S_block"],
            "eps_finest_rel_P": r["finite_eps"][-1]["rel_P_block"],
            "extrap_deg2_rel_max": r["extrap_eps0"]["deg2"]["rel_max"],
            "extrap_deg2_rel_frob": r["extrap_eps0"]["deg2"]["rel_frob"],
            "extrap_deg2_rel_S": r["extrap_eps0"]["deg2"]["rel_S_block"],
            "extrap_deg2_rel_P": r["extrap_eps0"]["deg2"]["rel_P_block"],
        }
        print(f"  mutation {name:26s}: deg2 rel_max={mutations[name]['extrap_deg2_rel_max']:.3e}, "
              f"rel_S={mutations[name]['extrap_deg2_rel_S']:.3e}, rel_P={mutations[name]['extrap_deg2_rel_P']:.3e}", flush=True)

    return {"discrete_tautology_demo": tautology_demo, "onshell_mutations": mutations}


def stage_6_dressed_T_onshell_unitarity():
    print("[6/6] Dressed T-matrix (alpha_K) on-shell unitarity with M_2 != 0 (1/2-, 3/2-) ...", flush=True)
    E = 3.10
    en_list = [(4e-3, 100), (2e-3, 140), (1e-3, 180)]
    out = {}
    for (J, P) in [(0.5, -1), (1.5, -1)]:
        lbl = _jp_lbl(J, P)
        out[lbl] = {}
        for wig in [False, True]:
            rows = []
            for eps, n_p in en_list:
                r = evaluate_T_onshell_unitarity(
                    E, eps, J, P, lmax=1, n_phys=n_p, n_sub=24, n_x=14, n_x_K=8,
                    include_wigner=wig, n_quad=14, n_quad_inner=12,
                )
                r["eps"] = eps
                r["n_phys"] = n_p
                rows.append(r)
            # Quadratic eps -> 0 extrapolation of lhs and rhs separately!
            es = np.array([r["eps"] for r in rows])
            lhs_0 = float(np.polyfit(es, [r["lhs_minus_Im_alphaK"] for r in rows], 2)[-1])
            rhs_0 = float(np.polyfit(es, [r["rhs_onshell_total"] for r in rows], 2)[-1])
            rel_0 = abs(lhs_0 - rhs_0) / max(abs(lhs_0), abs(rhs_0), 1e-30)
            out[lbl][f"wigner={wig}"] = {
                "finite_eps": rows,
                "extrap_deg2": {
                    "lhs_minus_Im_alphaK": lhs_0,
                    "rhs_onshell_total": rhs_0,
                    "rel_err": float(rel_0),
                },
            }
            fin_rels = [f"{r['rel_err']:.3e}" for r in rows]
            print(f"  T {lbl} wig={str(wig):5s}: finite={fin_rels}, deg2 rel={rel_0:.3e}", flush=True)
    return out


STAGES = [
    ("indep_evaluator_checks", stage_1_indep_evaluator_checks),
    ("multi_JP_eps_convergence", stage_2_multi_JP_eps_convergence),
    ("kinematics_and_pwave_only", stage_3_kinematics_and_pwave_only),
    ("grid_and_quad_convergence", stage_4_grid_and_quad_convergence),
    ("negative_controls", stage_5_negative_controls),
    ("dressed_T_onshell_unitarity", stage_6_dressed_T_onshell_unitarity),
]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--stages", type=str, default="all",
                        help="Comma-separated 1-based stage indices (e.g. '1,2,3') or 'all'")
    parser.add_argument("--out", type=str, default=OUT_PATH)
    args = parser.parse_args()

    if args.stages == "all":
        sel = list(range(1, len(STAGES) + 1))
    else:
        sel = [int(x.strip()) for x in args.stages.split(",") if x.strip()]

    t_start = time.time()
    results = {}
    if os.path.isfile(args.out) and args.stages != "all":
        with open(args.out) as f:
            results = json.load(f)

    for idx in sel:
        name, fn = STAGES[idx - 1]
        t0 = time.time()
        results[name] = fn()
        results[name]["_elapsed_s"] = round(time.time() - t0, 2)
        with open(args.out, "w") as f:
            json.dump(_to_json(results), f, indent=2)

    results["_total_elapsed_s"] = round(time.time() - t_start, 2)
    with open(args.out, "w") as f:
        json.dump(_to_json(results), f, indent=2)
    print(f"\nON-SHELL UNITARITY SUITE DONE in {results['_total_elapsed_s']:.1f} s -> {args.out}", flush=True)


if __name__ == "__main__":
    main()

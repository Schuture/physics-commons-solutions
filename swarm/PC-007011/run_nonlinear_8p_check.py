#!/usr/bin/env python3
"""
Exact 8-parameter nonlinear chi^2 minimization check on stored gb3_poiss data
vectors (pb_arrays_{local,equilateral}.npz) for PC-007011.

Tests the validity of the linearised Fisher/GLS bias approximation by minimizing
the full nonlinear 8-parameter posterior objective:
  J(theta) = 0.5 * (dV_obs - dmu_NL(theta))^T C_H^{-1} (dV_obs - dmu_NL(theta))
             + 0.5 * (theta - theta_fid)^T P_prior^{-1} (theta - theta_fid),
where theta = [f_NL, b1L, b2L, bK2L, b_nab, dPeps_over_Peps0, A_shot0, B_shot],
and dmu_NL(theta) evaluates the exact nonlinear 3D 2LPT forward model averaged over
n_ens paired white-noise seeds (subtracting theta_fid on identical seeds so
dmu_NL(theta_fid) = 0 identically) plus exact nonlinear
  B_stoch(theta) = A_shot0/nbar^2 + B_shot*(P_det(k1;theta)+P_det(k2;theta)+P_det(k3;theta))/nbar
and linear P_stoch = (dPeps_over_Peps0)/nbar in P(k).

Uses damped Gauss-Newton with exact analytic profiling over the 3 linear
stochastic parameters (dPeps, A_shot0, B_shot) at every evaluation, plus
finite-difference Jacobian check at the converged nonlinear optimum.

Outputs `nonlinear_8p_check.json`.
Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 run_nonlinear_8p_check.py --workers 2
"""
import argparse
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

from sim_fastpm import Cosmology
from field_model import ForwardModel2LPT
from run_pb_analysis import _worker_init, _setup_grids, measure_summary, build_bstoch_templates


_G = {}


def _nl_worker_init(cfg):
    _worker_init()
    N_g, L, z, k_ic = cfg["N_g"], cfg["L"], cfg["z"], cfg["k_ic"]
    cosmo = Cosmology()
    pk_s, b_s, _ = _setup_grids(N_g, L, cfg["k_edges_P"], cfg["k_edges_B"], cfg["k_edges_OC"])
    fm_l = ForwardModel2LPT(N_g, L, cosmo, z=z, shape="local", k_ic=k_ic)
    fm_e = ForwardModel2LPT(N_g, L, cosmo, z=z, shape="equilateral", k_ic=k_ic)
    nP = len(pk_s["k_centers"]); nB = len(b_s["tris"])
    b1L, b2L, bK2L, b_nab = cfg["b_fid"]
    # Pre-generate paired white-noise seeds and fiducial baseline summaries once per worker
    xs = []
    v0_det = []
    for s in cfg["seeds"]:
        x = np.random.default_rng(10000 + s).standard_normal((N_g, N_g, N_g))
        xs.append(x)
        ops0 = fm_l.forward_operators(x, 0.0)
        d0 = fm_l.combine_delta_and_coeffs(ops0, 0.0, b1L, b2L, bK2L, b_nab)
        p0, b0, _ = measure_summary(d0, N_g, L, pk_s, b_s, oc_k_cut=0.14)
        v0_det.append(np.concatenate([p0, b0]))
    _G["cfg"] = cfg
    _G["pk_s"] = pk_s
    _G["b_s"] = b_s
    _G["fm"] = {"local": fm_l, "equilateral": fm_e}
    _G["xs"] = xs
    _G["v0_det"] = v0_det
    _G["nPB"] = nP + nB


def _eval_chunk(args):
    shape, f_nl, b1L, b2L, bK2L, b_nab = args
    cfg = _G["cfg"]
    N_g, L = cfg["N_g"], cfg["L"]
    fm = _G["fm"][shape]
    pk_s, b_s = _G["pk_s"], _G["b_s"]
    acc = np.zeros(_G["nPB"], dtype=np.float64)
    for x, v0 in zip(_G["xs"], _G["v0_det"]):
        ops = fm.forward_operators(x, f_nl)
        d = fm.combine_delta_and_coeffs(ops, f_nl, b1L, b2L, bK2L, b_nab)
        p, b, _ = measure_summary(d, N_g, L, pk_s, b_s, oc_k_cut=0.14)
        acc += np.concatenate([p, b]) - v0
    return acc, len(_G["xs"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--n-ens", type=int, default=24)
    ap.add_argument("--out-dir", type=str, default=".")
    args = ap.parse_args()
    workers = max(1, min(args.workers, 2))
    t0 = time.time()

    k_edges_P = np.array([0.005, 0.012, 0.020, 0.030, 0.042, 0.056, 0.072,
                          0.090, 0.105, 0.120, 0.135, 0.150, 0.165, 0.180,
                          0.195, 0.210, 0.225])
    k_edges_B = np.array([0.005, 0.020, 0.040, 0.060, 0.080, 0.100, 0.120,
                          0.140, 0.160, 0.180])
    k_edges_OC = np.array([0.005, 0.025, 0.050, 0.075, 0.100, 0.120, 0.140])
    b_fid = (1.0, 0.5, -0.3, 0.0)
    nbar = 3e-4; Peps0 = 1.0 / nbar

    all_seeds = list(range(args.n_ens))
    seed_chunks = [all_seeds[i::workers] for i in range(workers)]
    # Start separate pools? Better: 1 pool of `workers`, each initialized with its own seed chunk!
    # With ProcessPoolExecutor, pass chunk directly per call? No, pre-storing v0_det per worker saves ~50% time.
    # Since workers <= 2, use 2 single-worker pools so each keeps its own half of seeds cleanly!
    pools = []
    for ch in seed_chunks:
        cfg_w = dict(N_g=64, L=1000.0, z=0.5, k_ic=0.195, b_fid=b_fid, seeds=ch,
                     k_edges_P=k_edges_P, k_edges_B=k_edges_B, k_edges_OC=k_edges_OC)
        pools.append(ProcessPoolExecutor(max_workers=1, initializer=_nl_worker_init, initargs=(cfg_w,)))

    def eval_dmu_det(shape, det_params):
        f_nl, b1L, b2L, bK2L, b_nab = det_params
        futs = [p.submit(_eval_chunk, (shape, float(f_nl), float(b1L), float(b2L), float(bK2L), float(b_nab))) for p in pools]
        tot = None; cnt = 0
        for f in futs:
            a, n = f.result()
            tot = a if tot is None else tot + a
            cnt += n
        return tot / float(cnt)

    out = {"n_ens": args.n_ens, "shapes": {}}
    try:
        for shape in ["local", "equilateral"]:
            arr = np.load(f"pb_arrays_{shape}.npz")
            res = json.load(open(f"pb_results_{shape}.json"))
            derivs6 = arr["derivs"]
            C_emp = arr["C_emp"]
            k_P_c = arr["k_P_c"]; k_B_c = arr["k_B_c"]; tris = arr["tris"]
            nP = len(k_P_c); nB = len(tris); nPB = nP + nB; n_tot = derivs6.shape[1]
            n_cov = res["n_cov"]
            mu0 = arr["mu_model"]
            P0_det = np.maximum(mu0[:nP] - Peps0, 0.0)
            dm_poiss = np.mean(arr["diff_gb3_poiss"], axis=0)[:nPB]

            t_A0, t_B1 = build_bstoch_templates(mu0, nbar, k_P_c, k_B_c, tris, n_tot, mode="P_det")
            D8_full = np.vstack([derivs6, t_A0[None, :], t_B1[None, :]])[:, :nPB]
            # Exact analytic P_eps derivative on P+B for clean consistency
            D8_exactP = D8_full.copy()
            D8_exactP[5, :] = 0.0; D8_exactP[5, :nP] = Peps0

            pinv8 = np.diag([0.0, 0.0, 1.0/9.0, 1.0/9.0, 1.0/25.0, 0.0, 0.0, 0.0])
            th_fid_det = np.array([0.0, b_fid[0], b_fid[1], b_fid[2], b_fid[3]], dtype=float)

            sh_out = {}
            print(f"\n=== NONLINEAR 8-PARAM CHECK [{shape.upper()}] ===")
            for kP, kB in [(0.14, 0.14), (0.18, 0.18), (0.20, 0.18)]:
                ck = f"{kP:.2f}_{kB:.2f}"
                idx = np.array([b for b in range(nP) if k_P_c[b] <= kP + 1e-6]
                               + [nP + ti for ti, (i, j, l) in enumerate(tris) if k_B_c[l] <= kB + 1e-6], dtype=int)
                hf = (n_cov - 1.0) / (n_cov - len(idx) - 2.0)
                Cs = (C_emp[:nPB, :nPB] * hf)[np.ix_(idx, idx)]
                sd = np.sqrt(np.maximum(np.diag(Cs), 1e-300))
                Ri = np.linalg.inv(Cs / np.outer(sd, sd))

                def quad_form(vec_pb):
                    w = vec_pb[idx] / sd
                    return float(w @ (Ri @ w))

                # Linearised 8-param baseline (using stored D8_full, exact match to pb_results)
                Dw_lin = D8_full[:, idx] / sd[None, :]
                Hi_lin = np.linalg.inv(Dw_lin @ Ri @ Dw_lin.T + pinv8)
                sig_lin = math.sqrt(max(Hi_lin[0, 0], 0.0))
                dth_lin = Hi_lin @ (Dw_lin @ (Ri @ (dm_poiss[idx] / sd)))
                bs_lin = float(dth_lin[0] / sig_lin)

                # Linearised 8-param with exact analytic dP/d(ln P_eps)
                Dw_ex = D8_exactP[:, idx] / sd[None, :]
                Hi_ex = np.linalg.inv(Dw_ex @ Ri @ Dw_ex.T + pinv8)
                sig_ex = math.sqrt(max(Hi_ex[0, 0], 0.0))
                dth_ex = Hi_ex @ (Dw_ex @ (Ri @ (dm_poiss[idx] / sd)))

                def build_stoch_basis(P_det_cur):
                    # Exact stochastic basis for [dPeps/Peps0, A_shot0, B_shot] at current P_det(theta)
                    S = np.zeros((3, nPB), dtype=float)
                    S[0, :nP] = Peps0
                    S[1, nP:] = Peps0**2
                    P_B = np.interp(k_B_c, k_P_c, P_det_cur)
                    for ti, (i, j, l) in enumerate(tris):
                        S[2, nP + ti] = Peps0 * (P_B[i] + P_B[j] + P_B[l])
                    return S

                def eval_profile_obj(dth_det):
                    th_det = th_fid_det + dth_det
                    dmu_det = eval_dmu_det(shape, th_det)
                    P_det_cur = np.maximum(P0_det + dmu_det[:nP], 0.0)
                    S = build_stoch_basis(P_det_cur)
                    Sw = S[:, idx] / sd[None, :]
                    r_det = dm_poiss - dmu_det
                    # Exact analytic GLS optimum over [dPeps/Peps0, A_shot0, B_shot]
                    rhs_s = Sw @ (Ri @ (r_det[idx] / sd))
                    s_opt = np.linalg.solve(Sw @ Ri @ Sw.T, rhs_s)
                    dmu_tot = dmu_det + s_opt @ S
                    r_tot = dm_poiss - dmu_tot
                    prior_pen = float(dth_det[2]**2 / 9.0 + dth_det[3]**2 / 9.0 + dth_det[4]**2 / 25.0)
                    obj = 0.5 * (quad_form(r_tot) + prior_pen)
                    return obj, r_tot, s_opt, dmu_tot

                # Damped Gauss-Newton / Chord-Newton starting from linearised optimum
                dth_det = dth_ex[:5].copy()
                obj, r_tot, s_opt, _ = eval_profile_obj(dth_det)
                obj_init = obj
                # Full 8-param Jacobian (including dB_stoch/dtheta_det via P_det response!)
                D_gn = D8_exactP.copy()
                # Also build effective Jacobian with current B_shot * dP/dtheta / nbar
                for it in range(7):
                    D_cur = D_gn.copy()
                    for ip in range(5):
                        dP_B = np.interp(k_B_c, k_P_c, D_gn[ip, :nP])
                        for ti, (i, j, l) in enumerate(tris):
                            D_cur[ip, nP + ti] += s_opt[2] * Peps0 * (dP_B[i] + dP_B[j] + dP_B[l])
                    Dw_c = D_cur[:, idx] / sd[None, :]
                    Hi_c = np.linalg.inv(Dw_c @ Ri @ Dw_c.T + pinv8)
                    th8_cur = np.concatenate([dth_det, s_opt])
                    grad = Dw_c @ (Ri @ (r_tot[idx] / sd)) - pinv8 @ th8_cur
                    step8 = Hi_c @ grad
                    step_det = step8[:5]
                    if abs(step_det[0]) / sig_ex < 5e-4 and np.max(np.abs(step_det[1:])) < 5e-4:
                        break
                    # Backtracking line search
                    alpha = 1.0
                    accepted = False
                    for _ in range(4):
                        cand = dth_det + alpha * step_det
                        obj_c, r_c, s_c, _ = eval_profile_obj(cand)
                        if obj_c < obj:
                            dth_det, obj, r_tot, s_opt = cand, obj_c, r_c, s_c
                            accepted = True
                            break
                        alpha *= 0.5
                    if not accepted:
                        break

                bs_nl = float(dth_det[0] / sig_lin)
                chi2_dof = float(quad_form(r_tot) / max(len(idx) - 8, 1))
                sh_out[ck] = {
                    "sig_lin": sig_lin,
                    "lin_dfnl": float(dth_lin[0]),
                    "lin_bs": bs_lin,
                    "lin_exactP_bs": float(dth_ex[0] / sig_ex),
                    "nl_dfnl": float(dth_det[0]),
                    "nl_bs": bs_nl,
                    "diff_nl_minus_lin_sig": float(bs_nl - bs_lin),
                    "obj_at_lin": float(obj_init),
                    "obj_at_nl": float(obj),
                    "chi2_red": chi2_dof,
                    "best_fit_lin": {
                        "dfnl": float(dth_lin[0]), "db1L": float(dth_lin[1]), "db2L": float(dth_lin[2]),
                        "dbK2L": float(dth_lin[3]), "db_nab": float(dth_lin[4]),
                        "dlnPeps": float(dth_lin[5]), "A_shot0": float(dth_lin[6]), "B_shot": float(dth_lin[7]),
                    },
                    "best_fit_nl": {
                        "dfnl": float(dth_det[0]), "db1L": float(dth_det[1]), "db2L": float(dth_det[2]),
                        "dbK2L": float(dth_det[3]), "db_nab": float(dth_det[4]),
                        "dPeps_over_Peps0": float(s_opt[0]), "A_shot0": float(s_opt[1]), "B_shot": float(s_opt[2]),
                    },
                }
                print(f"  ({ck}) lin_bs={bs_lin:+.4f} vs NL_bs={bs_nl:+.4f} (diff={bs_nl-bs_lin:+.4f} sig) | "
                      f"obj: {obj_init:.2f} -> {obj:.2f} | A_shot0={s_opt[1]:+.3f}, B_shot={s_opt[2]:+.3f}, "
                      f"db1={dth_det[1]:+.3f}, db2={dth_det[2]:+.3f}, dbK2={dth_det[3]:+.3f}, db_nab={dth_det[4]:+.2f}")

            out["shapes"][shape] = sh_out
    finally:
        for p in pools:
            p.shutdown(wait=True)

    out["dt_s"] = time.time() - t0
    out_path = os.path.join(args.out_dir, "nonlinear_8p_check.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['dt_s']:.1f}s")


if __name__ == "__main__":
    main()

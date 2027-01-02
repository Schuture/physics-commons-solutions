#!/usr/bin/env python3
"""
Independent asymptotic limiting-trend and dense-grid verification for PC-007482:
1. Checks the large-C_el limiting trend and dense sampled-grid behavior of the one-constant
   Flory mean-shear elastic closure E-Flory (shear) on PEO (PEO[::3], full PEO n=215, and
   each individual PEO concentration 25, 50, 100, 200 wppm), PAAm (n=285), and All 500 points.
   Method:
     (a) Exact leading large-C_el asymptotic expansion as C_el -> infinity:
         Because lam(y^+) = max(1, Wi_loc/0.5) vanishes outside y_cs^+ = (2*Wi_w - 1)/kappa,
         near y_cs^+ we have lam^(5/2) - 1 = (5/2)*kappa*(y_cs^+ - y^+)/(1 + kappa*y_cs^+) + O(dy^2),
         yielding y_cs^+ - y_el^+(C_el) = A_i / C_el + O(C_el^-2) with
           A_i = 2 * Wi_{w,i} * (1 + kappa * y_{cs,i}^+) * k^+(y_{cs,i}^+) / (5 * 0.422 * kappa * (c/c*)_i) > 0,
         and therefore
           MSE(C_el) = MSE(inf) + S_inf / C_el + O(C_el^-2),
           S_inf = (2/N) * sum_i (DR_{i,obs} - DR_i(inf)) * B_i,   B_i = (dDR_i / dy_el^+)|_{y_cs} * A_i > 0.
         We verify |S_inf(anal) - 10^7*(MSE(10^7) - MSE(inf))| / |S_inf(anal)| < 0.001 on every subset.
         S_inf > 0 verifies that the leading asymptotic expansion approaches MSE(inf) from above;
         S_inf < 0 verifies that it approaches from below (consistent with a lower sampled finite value).
     (b) Dense sampled-grid monotonicity check across 17 points C_el in [1, 10^7] at tight pipe
         tolerance (1e-11), verifying MSE(C_{k+1}) < MSE(C_k) and MSE(C_k) > MSE(inf) at every
         sampled point on PEO[::3] and full PEO (note: this verifies the sampled grid and leading
         limiting trend rather than supplying formal between-sample and asymptotic-remainder bounds).
2. Computes sweep-clustered bootstrap 95% confidence intervals (5,000 resamples of the
   50 independent GPC-matched pipe sweeps: 20 PEO + 30 PAAm) for the primary Test (ii) table comparisons.

Usage:
  OMP_NUM_THREADS=1 python3 verify_no_peo_optimum.py
"""
import json
import os
import time
import numpy as np

from part2_dr_magnitude import (
    KAPPA_K, KAPPA_V, Y_N, ZIMM_PREF,
    f_fanning_pk, newtonian_dU_dy, integrate_pipe_profile, tke_profile_plus,
    find_y_el_flory_exact, predict_models_at_point,
)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")


def solve_pipe_tight(Re_target, model_dU_builder, n_quad=400, tol=1e-11):
    f_pk = float(f_fanning_pk(Re_target))
    rt_pk = 0.5 * Re_target * np.sqrt(f_pk / 2.0)
    lo, hi = max(40.0, 0.25 * rt_pk), 1.25 * rt_pk
    while integrate_pipe_profile(lo, model_dU_builder(lo), n_quad=n_quad)[0] > Re_target and lo > 25.0:
        lo *= 0.6
    while integrate_pipe_profile(hi, model_dU_builder(hi), n_quad=n_quad)[0] < Re_target:
        hi *= 1.5
    for _ in range(54):
        mid = 0.5 * (lo + hi)
        Re_m, f_m, Ub_m = integrate_pipe_profile(mid, model_dU_builder(mid), n_quad=n_quad)
        if abs(Re_m - Re_target) / Re_target < tol:
            return mid, f_m, Ub_m
        if Re_m < Re_target:
            lo = mid
        else:
            hi = mid
    mid = 0.5 * (lo + hi)
    _, f_m, Ub_m = integrate_pipe_profile(mid, model_dU_builder(mid), n_quad=n_quad)
    return mid, f_m, Ub_m


def make_builder_from_yel_fn(rt_to_yel):
    def builder(rt):
        y_el = rt_to_yel(rt)

        def dU(y):
            S_N = newtonian_dU_dy(y, rt)
            if y_el <= Y_N + 1e-6:
                return S_N
            S_V = np.minimum(np.maximum(1.0 - y / rt, 0.0), 1.0 / (KAPPA_V * np.maximum(y, 1.0)))
            w_in = 0.5 * (1.0 + np.tanh((y - Y_N) / 0.5)) * 0.5 * (1.0 - np.tanh((y - y_el) / max(0.05 * y_el, 0.5)))
            return (1.0 - w_in) * S_N + w_in * np.maximum(S_N, S_V)

        return dU

    return builder


def sweep_bootstrap_rmse_diff(pts, key_a, key_b, n_boot=5000, seed=42):
    """Clustered bootstrap (resampling independent sweeps with replacement) for RMSE(a) - RMSE(b)."""
    rng = np.random.default_rng(seed)
    by_sw = {}
    for p in pts:
        by_sw.setdefault(p["sweep_id"], []).append(p)
    sw_list = list(by_sw.values())
    n_sw = len(sw_list)
    ns = np.array([len(sw) for sw in sw_list], dtype=float)
    sum_a = np.array([sum((p[key_a] - p["DR_obs"]) ** 2 for p in sw) for sw in sw_list])
    sum_b = np.array([sum((p[key_b] - p["DR_obs"]) ** 2 for p in sw) for sw in sw_list])
    rm_a = float(np.sqrt(sum_a.sum() / ns.sum()))
    rm_b = float(np.sqrt(sum_b.sum() / ns.sum()))
    diff_pt = rm_a - rm_b
    diffs = np.empty(n_boot)
    for b in range(n_boot):
        idx = rng.integers(0, n_sw, size=n_sw)
        tot_n = ns[idx].sum()
        diffs[b] = np.sqrt(sum_a[idx].sum() / tot_n) - np.sqrt(sum_b[idx].sum() / tot_n)
    return dict(
        n_sweeps=n_sw,
        rmse_a=round(rm_a, 2),
        rmse_b=round(rm_b, 2),
        diff_pct_pts=round(diff_pt, 2),
        ci95=[round(float(np.percentile(diffs, 2.5)), 2), round(float(np.percentile(diffs, 97.5)), 2)],
        p_diff_ge_0=round(float(np.mean(diffs >= 0.0)), 4),
    )


def main():
    t0 = time.time()
    npz = np.load(os.path.join(DATA_DIR, "viedra_compiled.npz"))
    with open(os.path.join(DATA_DIR, "viedra_compiled_meta.json")) as f:
        meta = json.load(f)

    all_pts = []
    for m in meta["sweeps"]:
        if not m["gpc_in_range"]:
            continue
        k = m["key"]
        T_c = m["T_c"]
        nu_s = (2.414e-5 * 10.0 ** (247.8 / (T_c + 273.15 - 140.0))) / 998.0
        for Re_i, dr_i in zip(npz[f"{k}_Re_sol"], npz[f"{k}_DR_sol"]):
            Re_f = float(Re_i)
            _, fN_tight, _ = solve_pipe_tight(Re_f, lambda rt: (lambda y: newtonian_dU_dy(y, rt)), n_quad=400)
            pr = predict_models_at_point(
                Re_f, m["tau_Z_w_ms"] * 1e-3, m["c_over_cstar"], m["L_max"], nu_s,
                n_quad=400, c_el_scale=600.0, c_el_all500=1500.0,
            )
            all_pts.append(dict(
                sweep_id=m["sweep_id"], polymer=m["polymer"], c_wppm=int(m["c_wppm"]),
                cc=m["c_over_cstar"], Re=Re_f, tau_s=m["tau_Z_w_ms"] * 1e-3,
                L_max=m["L_max"], nu_s=nu_s, DR_obs=float(dr_i), fN_tight=fN_tight, **pr,
            ))

    def eval_tight(pts, c_val):
        dr = np.empty(len(pts))
        rts = np.empty(len(pts))
        for i, p in enumerate(pts):
            def get_y(rt, p=p, cv=c_val):
                u_tau = 2.0 * rt * p["nu_s"] / 0.026
                wi_w = p["tau_s"] * (u_tau**2) / p["nu_s"]
                return find_y_el_flory_exact(rt, wi_w, p["cc"], p["L_max"], c_scale=cv, strain_def="shear")

            rt_m, fm, _ = solve_pipe_tight(p["Re"], make_builder_from_yel_fn(get_y), n_quad=400)
            dr[i] = (1.0 - fm / p["fN_tight"]) * 100.0
            rts[i] = rt_m
        return dr, rts

    # 1. Leading 1/C_el asymptotic trend check
    dr_inf, rt_inf = eval_tight(all_pts, np.inf)
    dr_1e6, _ = eval_tight(all_pts, 1e6)
    dr_1e7, _ = eval_tight(all_pts, 1e7)

    B_anal = np.zeros(len(all_pts))
    for i, p in enumerate(all_pts):
        rt0 = rt_inf[i]
        u_tau = 2.0 * rt0 * p["nu_s"] / 0.026
        wi_w = p["tau_s"] * (u_tau**2) / p["nu_s"]
        y_cs = (2.0 * wi_w - 1.0) / KAPPA_K
        if y_cs <= Y_N or y_cs >= rt0:
            continue
        A_i = (2.0 * wi_w * (1.0 + KAPPA_K * y_cs) * float(tke_profile_plus(y_cs))) / (5.0 * ZIMM_PREF * KAPPA_K * p["cc"])
        eps = 1e-4 * y_cs

        def get_y_pert(rt, p=p, ep=eps):
            ut = 2.0 * rt * p["nu_s"] / 0.026
            ww = p["tau_s"] * (ut**2) / p["nu_s"]
            yc = (2.0 * ww - 1.0) / KAPPA_K
            return min(max(Y_N, yc - ep), rt)

        _, fm_p, _ = solve_pipe_tight(p["Re"], make_builder_from_yel_fn(get_y_pert), n_quad=400)
        dr_p = (1.0 - fm_p / p["fN_tight"]) * 100.0
        B_anal[i] = ((dr_inf[i] - dr_p) / eps) * A_i

    B_1e7 = 1e7 * (dr_inf - dr_1e7)
    active = B_anal > 1e-6
    max_B_rel_err = float(np.max(np.abs(B_anal[active] - B_1e7[active]) / B_anal[active]))

    dr_obs = np.array([p["DR_obs"] for p in all_pts])
    peo_idx = np.array([i for i, p in enumerate(all_pts) if p["polymer"] == "PEO"])
    paam_idx = np.array([i for i, p in enumerate(all_pts) if p["polymer"] == "PAAm"])

    groups = [
        ("PEO_sub3", "PEO[::3] (n=72)", peo_idx[::3]),
        ("PEO_all", "PEO All (n=215)", peo_idx),
        ("PEO_25wppm", "PEO 25 wppm (n=33)", np.array([i for i in peo_idx if all_pts[i]["c_wppm"] == 25])),
        ("PEO_50wppm", "PEO 50 wppm (n=78)", np.array([i for i in peo_idx if all_pts[i]["c_wppm"] == 50])),
        ("PEO_100wppm", "PEO 100 wppm (n=38)", np.array([i for i in peo_idx if all_pts[i]["c_wppm"] == 100])),
        ("PEO_200wppm", "PEO 200 wppm (n=66)", np.array([i for i in peo_idx if all_pts[i]["c_wppm"] == 200])),
        ("PAAm_all", "PAAm All (n=285)", paam_idx),
        ("All_500", "All 500 (n=500)", np.arange(len(all_pts))),
    ]

    asymptotic_table = []
    for key, label, idx in groups:
        mse_inf = float(np.mean((dr_inf[idx] - dr_obs[idx]) ** 2))
        mse_6 = float(np.mean((dr_1e6[idx] - dr_obs[idx]) ** 2))
        mse_7 = float(np.mean((dr_1e7[idx] - dr_obs[idx]) ** 2))
        S_anal = float(2.0 * np.mean((dr_obs[idx] - dr_inf[idx]) * B_anal[idx]))
        d6 = 1e6 * (mse_6 - mse_inf)
        d7 = 1e7 * (mse_7 - mse_inf)
        rel_err = abs(S_anal - d7) / max(abs(S_anal), 1e-9)
        asymptotic_table.append(dict(
            key=key, label=label, n=int(len(idx)),
            rmse_inf=round(float(np.sqrt(mse_inf)), 4),
            mse_inf=round(mse_inf, 4),
            S_inf_analytical=round(S_anal, 2),
            scaled_diff_1e6=round(d6, 2),
            scaled_diff_1e7=round(d7, 2),
            rel_err_1e7=round(rel_err, 5),
            approach="leading_asymptote_from_above" if S_anal > 0 else "leading_asymptote_from_below",
        ))

    # 2. Dense strict-monotonicity check across C_el in [1, 10^7] on PEO (n=215) & PEO[::3] (n=72)
    peo_pts = [all_pts[i] for i in peo_idx]
    peo_obs = dr_obs[peo_idx]
    peo_mse_inf = float(np.mean((dr_inf[peo_idx] - peo_obs) ** 2))
    peo_sub3_mse_inf = float(np.mean((dr_inf[peo_idx[::3]] - dr_obs[peo_idx[::3]]) ** 2))

    dense_grid = [1, 3, 10, 30, 80, 150, 300, 600, 1000, 1500, 3000, 10000, 30000, 100000, 300000, 1000000, 10000000]
    mono_rows = []
    for cv in dense_grid:
        dr_p, _ = eval_tight(peo_pts, float(cv))
        mse_p = float(np.mean((dr_p - peo_obs) ** 2))
        mse_s3 = float(np.mean((dr_p[::3] - peo_obs[::3]) ** 2))
        mono_rows.append(dict(
            C_el=cv,
            peo_mse=round(mse_p, 5),
            peo_rmse=round(float(np.sqrt(mse_p)), 4),
            peo_sub3_mse=round(mse_s3, 5),
            peo_sub3_rmse=round(float(np.sqrt(mse_s3)), 4),
        ))

    peo_strictly_decreasing = all(mono_rows[k + 1]["peo_mse"] < mono_rows[k]["peo_mse"] for k in range(len(mono_rows) - 1))
    peo_sub3_strictly_decreasing = all(mono_rows[k + 1]["peo_sub3_mse"] < mono_rows[k]["peo_sub3_mse"] for k in range(len(mono_rows) - 1))
    peo_above_inf = all(r["peo_mse"] > peo_mse_inf for r in mono_rows)
    peo_sub3_above_inf = all(r["peo_sub3_mse"] > peo_sub3_mse_inf for r in mono_rows)

    # 3. Sweep-clustered bootstrap 95% CIs (5,000 resamples across the 50 independent GPC-matched sweeps)
    paam_pts = [all_pts[i] for i in paam_idx]
    bootstrap_comparisons = []
    for grp, pts, ka, kb, lbl in [
        ("All 500", all_pts, "DR_E_opt", "DR_LPB_turb", "E-Opt(600) - LPB-Turb"),
        ("All 500", all_pts, "DR_E_opt_all500", "DR_LPB_turb", "E-Opt(1500) - LPB-Turb"),
        ("All 500", all_pts, "DR_E_flory_inf", "DR_LPB_turb", "E-Flory(inf) - LPB-Turb"),
        ("PAAm", paam_pts, "DR_E_opt", "DR_LPB_turb", "E-Opt(600) - LPB-Turb"),
        ("PEO", peo_pts, "DR_E_flory_inf", "DR_E_opt", "E-Flory(inf) - E-Opt(600)"),
        ("All 500", all_pts, "DR_E_flory", "DR_Lumley", "E-Flory(sh) - Lumley"),
        ("All 500", all_pts, "DR_E_flory_kolm", "DR_Lumley", "E-Flory(K) - Lumley"),
        ("All 500", all_pts, "DR_E_fenep_kolm", "DR_Lumley", "E-FENE(K) - Lumley"),
        ("All 500", all_pts, "DR_LPB_turb", "DR_Lumley", "LPB-Turb - Lumley"),
    ]:
        row = sweep_bootstrap_rmse_diff(pts, ka, kb, n_boot=5000, seed=42)
        row["subset"] = grp
        row["comparison"] = lbl
        bootstrap_comparisons.append(row)

    # Formal verification assertions
    verif_assertions = {
        "max_pointwise_B_rel_err_lt_1e-3": max_B_rel_err < 1e-3,
        "all_subset_S_inf_rel_err_lt_1e-3": all(r["rel_err_1e7"] < 1e-3 for r in asymptotic_table),
        "all_peo_subsets_S_inf_positive": all(
            r["S_inf_analytical"] > 0 for r in asymptotic_table if r["key"].startswith("PEO")
        ),
        "paam_and_all500_S_inf_negative": all(
            r["S_inf_analytical"] < 0 for r in asymptotic_table if r["key"] in ("PAAm_all", "All_500")
        ),
        "peo_strictly_decreasing_1_to_1e7": peo_strictly_decreasing and peo_above_inf,
        "peo_sub3_strictly_decreasing_1_to_1e7": peo_sub3_strictly_decreasing and peo_sub3_above_inf,
    }
    assert all(verif_assertions.values()), f"Verification assertion failed: {verif_assertions}"

    cert = dict(
        description="Independent leading-asymptote (1/C_el) and dense sampled-grid monotonicity verification for E-Flory (shear) on PEO, PAAm, and All 500 (reporting the sampled-grid trend and leading asymptotic approach rather than formal between-sample or asymptotic-remainder bounds), plus sweep-clustered bootstrap 95% CIs for primary Test (ii) model comparisons.",
        pipe_bisection_tol=1e-11,
        n_quad=400,
        n_active_points=int(active.sum()),
        max_pointwise_B_rel_err=round(max_B_rel_err, 6),
        asymptotic_S_inf_trend=asymptotic_table,
        dense_monotonicity_check_peo=mono_rows,
        sweep_clustered_bootstrap_95ci=bootstrap_comparisons,
        assertions=verif_assertions,
        runtime_seconds=round(time.time() - t0, 2),
    )

    out_path = os.path.join(SCRIPT_DIR, "peo_no_optimum_certificate.json")
    with open(out_path, "w") as f:
        json.dump(cert, f, indent=2)

    print("=== PEO LARGE-C_el LIMITING-TREND VERIFICATION & SWEEP-CLUSTERED BOOTSTRAP ===")
    print(f"Active pts = {cert['n_active_points']} | max |B_anal - B_1e7|/B_anal = {max_B_rel_err:.6f}")
    for r in asymptotic_table:
        print(f"  {r['label']:22s} | MSE(inf)={r['mse_inf']:8.4f} | S_inf={r['S_inf_analytical']:+11.2f} | 1e7*dMSE={r['scaled_diff_1e7']:+11.2f} | rel={r['rel_err_1e7']:.5f} | {r['approach']}")
    print(f"Dense monotonicity [1..1e7]: PEO={peo_strictly_decreasing and peo_above_inf}, PEO[::3]={peo_sub3_strictly_decreasing and peo_sub3_above_inf}")
    print("\n--- Sweep-Clustered Bootstrap 95% CIs (5,000 resamples) ---")
    for b in bootstrap_comparisons:
        print(f"  {b['subset']:8s} | {b['comparison']:25s}: {b['diff_pct_pts']:+6.2f}% pts  95% CI {b['ci95']}  (P>=0: {b['p_diff_ge_0']:.4f})")
    print(f"\nALL VERIFICATION ASSERTIONS PASSED. Wrote {out_path} in {cert['runtime_seconds']} s.")


if __name__ == "__main__":
    main()

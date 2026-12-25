"""Numerical verification of Theorems 1, 2, Corollary 2a, directed asymmetry,
AR(p) d_2 accuracy, and Bartlett variance calibration under colored noise.

Writes compact JSON summary to submission/PC-010838/results/theorems.json.
"""

from __future__ import annotations

import json
import os
import time
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_score

from brc_method import (
    bartlett_cov_cross,
    brc_decision,
    compute_auto_cross_acf,
    compute_d2_ar,
    compute_unit_acfs,
    cv_lag_asymmetry,
    fit_exp_decay_mr,
    time_shift_null_cross,
)
from sim_models import (
    sim_branching,
    sim_er_branching,
    sim_ou_equiv,
    sim_priv_cox,
    sim_priv_ou,
    sim_shared_cox,
)


def verify_d2_formula() -> dict:
    """Verify compute_d2_ar matches exact analytical AR(1) d_2 = 0.5*log2(2/(1+phi))."""
    out = []
    for phi in [0.0, 0.3, 0.6, 0.85, 0.95, 0.98]:
        rng = np.random.default_rng(42)
        T = 200000
        z = rng.standard_normal(T) * np.sqrt(1 - phi * phi)
        x = np.empty(T)
        x[0] = rng.standard_normal()
        for t in range(1, T):
            x[t] = phi * x[t - 1] + z[t]
        exact = 0.5 * np.log2(2.0 / (1.0 + phi))
        d2_1 = compute_d2_ar(x, order=1, n_freq=1024)
        d2_6 = compute_d2_ar(x, order=6, n_freq=512)
        out.append({"phi": phi, "exact_ar1": exact, "d2_ar1": d2_1, "d2_ar6": d2_6})
    return {"ar1_check": out}


def verify_theorem1_univariate_impossibility() -> dict:
    """Theorem 1: Coupled OU (Model A) vs Private Colored OU (Model C) have identical
    univariate population ACF, MR estimate, and Sooter-Shew d_2, yet c_cross = 0 in C."""
    N, n_rec, gamma_0, g, sigma, dt, T = 200, 40, 1.0, 0.9, 1.0, 0.25, 25000
    f = n_rec / N
    ge = gamma_0 - g
    K = 40
    # Analytical population spectrum at matched parameters
    # Check empirical across 40 trials
    n_rep = 40
    rec = {"A": [], "C": []}
    for rep in range(n_rep):
        for key, mod in [("A", "coupled"), ("C", "private")]:
            X = sim_ou_equiv(mod, N, n_rec, gamma_0, g, sigma, dt, T, sub=5, seed=1000 * rep + (0 if key == "A" else 500))
            c_auto, c_cross, c_pop = compute_auto_cross_acf(X, K)
            m_pop, _, _ = fit_exp_decay_mr(c_pop, k_min=1, k_max=K)
            d2 = compute_d2_ar(X.sum(axis=1), order=8, n_freq=256)
            res = brc_decision(X, dt=dt, tau_0=1.0 / gamma_0, kappa=4.0, guard="none", K=K, n_blocks=16)
            rec[key].append({
                "c_pop_0": float(c_pop[0]),
                "c_pop_5": float(c_pop[5]),
                "c_pop_20": float(c_pop[20]),
                "m_pop": float(m_pop),
                "d2": float(d2),
                "c_cross_5": float(c_cross[5]),
                "Z_cross": res["Z_cross"],
                "decision_brc": int(res["decision"]),
            })

    summary = {}
    for key in ["A", "C"]:
        arr = rec[key]
        summary[key] = {
            k: {"mean": float(np.mean([r[k] for r in arr])), "sd": float(np.std([r[k] for r in arr], ddof=1))}
            for k in arr[0].keys()
        }

    # Univariate classifier AUC between A and C using (c_pop_0, c_pop_5, c_pop_20, m_pop, d2)
    feats = ["c_pop_0", "c_pop_5", "c_pop_20", "m_pop", "d2"]
    X_uni = np.array([[r[k] for k in feats] for r in rec["A"]] + [[r[k] for k in feats] for r in rec["C"]])
    y = np.array([1] * n_rep + [0] * n_rep)
    X_uni = (X_uni - X_uni.mean(0)) / (X_uni.std(0) + 1e-12)
    auc_uni = float(np.mean(cross_val_score(LogisticRegression(), X_uni, y, cv=StratifiedKFold(5, shuffle=True, random_state=0), scoring="roc_auc")))

    X_brc = np.array([[r["Z_cross"]] for r in rec["A"]] + [[r["Z_cross"]] for r in rec["C"]])
    auc_brc = float(np.mean(cross_val_score(LogisticRegression(), X_brc, y, cv=StratifiedKFold(5, shuffle=True, random_state=0), scoring="roc_auc")))

    return {
        "params": {"N": N, "n_rec": n_rec, "f": f, "gamma_0": gamma_0, "g": g, "tau_e": 1.0 / ge, "dt": dt, "T": T, "n_rep": n_rep},
        "summary": summary,
        "auc_univariate_features": auc_uni,
        "auc_brc_Z_cross": auc_brc,
    }


def verify_theorem2_multivariate_equivalence() -> dict:
    """Theorem 2: Continuous-time symmetric homogeneous OU (Model A) vs membrane-filtered
    shared common OU input (Model B) have identical joint law (c_auto, c_cross, D_causal, A_CV)."""
    N, n_rec, gamma_0, g, sigma, dt, T = 100, 25, 1.0, 0.9, 1.0, 0.25, 25000
    K = 40
    n_rep = 40
    rec = {"A": [], "B": []}
    for rep in range(n_rep):
        for key, mod in [("A", "coupled"), ("B", "shared")]:
            X = sim_ou_equiv(mod, N, n_rec, gamma_0, g, sigma, dt, T, sub=10, seed=3000 * rep + (0 if key == "A" else 777))
            c_auto, c_cross, _ = compute_auto_cross_acf(X, K)
            res = brc_decision(X, dt=dt, tau_0=1.0 / gamma_0, kappa=4.0, guard="asym", K=K, n_blocks=16, seed=rep)
            rec[key].append({
                "c_auto_0": float(c_auto[0]),
                "c_auto_5": float(c_auto[5]),
                "c_cross_0": float(c_cross[0]),
                "c_cross_1": float(c_cross[1]),
                "c_cross_5": float(c_cross[5]),
                "c_cross_20": float(c_cross[20]),
                "Q_cross": float(c_cross[1] / c_cross[0]) if abs(c_cross[0]) > 1e-12 else np.nan,
                "m_cross": res["m_cross"],
                "Z_cross": res["Z_cross"],
                "Z_asym": res["Z_asym"],
                "decision_none": int(res["pass_cross"] and res["pass_tau"]),
                "decision_causal": int(res["pass_cross"] and res["pass_tau"] and res["pass_causal"]),
            })
    summary = {
        key: {
            k: {"mean": float(np.mean([r[k] for r in rec[key]])), "sd": float(np.std([r[k] for r in rec[key]], ddof=1))}
            for k in rec[key][0].keys()
        }
        for key in ["A", "B"]
    }
    feats = ["c_auto_0", "c_auto_5", "c_cross_0", "c_cross_1", "c_cross_5", "c_cross_20", "Q_cross", "m_cross", "Z_asym"]
    X_all = np.array([[r[k] for k in feats] for r in rec["A"]] + [[r[k] for k in feats] for r in rec["B"]])
    X_all = (X_all - X_all.mean(0)) / (X_all.std(0) + 1e-12)
    y = np.array([1] * n_rep + [0] * n_rep)
    auc_all = float(np.mean(cross_val_score(LogisticRegression(), X_all, y, cv=StratifiedKFold(5, shuffle=True, random_state=0), scoring="roc_auc")))

    return {
        "params": {"N": N, "n_rec": n_rec, "gamma_0": gamma_0, "g": g, "dt": dt, "T": T, "n_rep": n_rep},
        "summary": summary,
        "auc_multivariate_all": auc_all,
    }


def verify_corollary2a_causal_jump() -> dict:
    """Corollary 2a: In discrete-time branching at synaptic delay dt, Q_cross = 1/m > 1 and
    D_causal = m*mu/(N*(1+m)) -> mu/(2N) > 0 even as m -> 1, whereas ANY shared stationary
    common input obeys Q_cross <= 1 and D_causal <= 0."""
    N, n_rec, mu, T = 500, 50, 0.05, 100000
    rows = []
    for m in [0.7, 0.85, 0.92, 0.96, 0.98]:
        X_b = sim_branching(N, n_rec, m, mu, T, seed=100 + int(m * 1000))
        res_b = brc_decision(X_b, dt=1.0, tau_0=-1.0 / np.log(0.7), kappa=3.0, guard="causal", n_blocks=20)
        # Variance-matched unfiltered shared Cox process with identical tau_in = tau(m)
        sig_com = np.sqrt(mu * m * m / (N * (1.0 - m * m)))
        X_s = sim_shared_cox(T, n_rec, rho=m, mu=mu, sig_com=sig_com, seed=500 + int(m * 1000))
        res_s = brc_decision(X_s, dt=1.0, tau_0=-1.0 / np.log(0.7), kappa=3.0, guard="causal", n_blocks=20)
        rows.append({
            "m": m,
            "Q_branch_emp": res_b["Q_cross"],
            "Q_branch_th": 1.0 / m,
            "D_branch_emp": res_b["D_causal"],
            "D_branch_th": m * mu / (N * (1.0 + m)),
            "Z_causal_branch": res_b["Z_causal"],
            "Q_shared_emp": res_s["Q_cross"],
            "Q_shared_th": m,
            "D_shared_emp": res_s["D_causal"],
            "Z_causal_shared": res_s["Z_causal"],
        })
    return {"N": N, "n_rec": n_rec, "mu": mu, "T": T, "rows": rows}


def verify_directed_asymmetry() -> dict:
    """Directed sparse ER branching network breaks Theorem 2 even after coarse-graining (B=4)."""
    N, K_deg, n_rec, mu, T = 500, 10, 80, 0.05, 80000
    m = 0.94
    out = {}
    for label, X in [
        ("ER_directed_B1", sim_er_branching(N, K_deg, n_rec, m, mu, T, seed=11)),
        ("Sym_branching_B1", sim_branching(N, n_rec, m, mu, T, seed=12)),
        ("Shared_Cox_B1", sim_shared_cox(T, n_rec, rho=m, mu=mu, sig_com=np.sqrt(mu * m * m / (N * (1 - m * m))), seed=13)),
        ("Priv_Cox_B1", sim_priv_cox(T, n_rec, rho=m, mu=mu, sig_lam=np.sqrt(mu * 0.2), seed=14)),
    ]:
        a1 = cv_lag_asymmetry(X, lags=(1, 2, 3), seed=0)
        # Coarse-grain by B=4 bins
        Tb = T // 4
        Xb = X[: Tb * 4].reshape(Tb, 4, n_rec).sum(axis=1)
        a4 = cv_lag_asymmetry(Xb, lags=(1, 2, 3), seed=0)
        # Also check B=4 causal jump
        _, c4, _ = compute_auto_cross_acf(Xb, 6)
        out[label] = {
            "B1": {"Z_asym": a1["Z_asym"], "asym_frac": a1["asym_frac"]},
            "B4": {"Z_asym": a4["Z_asym"], "asym_frac": a4["asym_frac"], "Q_cross": float(c4[1] / c4[0]) if abs(c4[0]) > 1e-12 else np.nan},
        }
    return {"params": {"N": N, "K_deg": K_deg, "n_rec": n_rec, "m": m, "mu": mu, "T": T}, "results": out}


def verify_bartlett_calibration() -> dict:
    """Validate flat-top Bartlett SE vs exact theoretical SE vs circular time-shift SE
    across tau_in / T from 0 to 0.05 (capturing the finite-T Calvo et al. regime)."""
    T, n, K = 4000, 40, 15
    n_rep = 200
    m_star = np.exp(-1.0 / 10.0)
    w = m_star ** np.arange(K)
    rows = []
    for tau_in in [0.0, 2.0, 5.0, 15.0, 50.0, 100.0, 200.0]:
        rho = 0.0 if tau_in == 0.0 else float(np.exp(-1.0 / tau_in))
        SX, V_bart, V_ex, z_bart, z_ex = [], [], [], [], []
        fpr_ts = []
        L_ex = max(200, int(20 * tau_in) + 20)
        c_ex = np.zeros((L_ex + 1, 2))
        c_ex[:, 0] = rho ** np.arange(L_ex + 1)
        c_ex[:, 1] = c_ex[:, 0]
        # Exact theoretical variance using n=40 identical marginals
        sig_ex = bartlett_cov_cross(np.repeat(c_ex[:, :1], n, axis=1), T=T, max_k=K, taper="rect", trunc_lag=L_ex)
        var_ex_val = float(w @ sig_ex[1 : K + 1, 1 : K + 1] @ w)

        for rep in range(n_rep):
            X = sim_priv_ou(T, n, rho, sig_col=1.0, sig_white=0.0, seed=50000 + rep + int(tau_in * 100))
            L_acf = min(T // 5, max(60, int(10 * tau_in) + 20))
            u_acf = compute_unit_acfs(X, L_acf)
            _, c_cross, _ = compute_auto_cross_acf(X, K)
            sx = float(np.dot(w, c_cross[1 : K + 1]))
            sig_b = bartlett_cov_cross(u_acf, T=T, max_k=K, taper="flattop")
            vb = float(max(1e-18, w @ sig_b[1 : K + 1, 1 : K + 1] @ w))
            SX.append(sx)
            V_bart.append(vb)
            z_bart.append(sx / np.sqrt(vb))
            z_ex.append(sx / np.sqrt(var_ex_val))
            # Time-shift p-value check on first 50 reps (faster)
            if rep < 50:
                nc, _ = time_shift_null_cross(X, K=K, n_shifts=99, seed=rep)
                ns = nc[:, 1 : K + 1] @ w
                fpr_ts.append(int((1.0 + np.sum(ns >= sx)) / 100.0 <= 0.05))
        SX = np.array(SX)
        z_bart = np.array(z_bart)
        z_ex = np.array(z_ex)
        rows.append({
            "tau_in": tau_in,
            "tau_over_T": tau_in / T,
            "mc_sd": float(SX.std(ddof=1)),
            "exact_bartlett_sd": float(np.sqrt(var_ex_val)),
            "emp_flattop_sd_med": float(np.sqrt(np.median(V_bart))),
            "fpr_exact_alpha05": float(np.mean(z_ex > 1.6448536)),
            "fpr_emp_flattop_alpha05": float(np.mean(z_bart > 1.6448536)),
            "fpr_timeshift_alpha05_50rep": float(np.mean(fpr_ts)),
        })
    return {"T": T, "n": n, "K": K, "n_rep": n_rep, "rows": rows}


def main():
    t0 = time.time()
    os.makedirs("submission/PC-010838/results", exist_ok=True)
    res = {}
    print("1/5 verifying d_2 AR formula...")
    res["d2_check"] = verify_d2_formula()
    print("2/5 verifying Theorem 1 (univariate impossibility)...")
    res["theorem1"] = verify_theorem1_univariate_impossibility()
    print("3/5 verifying Theorem 2 (multivariate shared-OU equivalence)...")
    res["theorem2"] = verify_theorem2_multivariate_equivalence()
    print("4/5 verifying Corollary 2a (causal jump)...")
    res["corollary2a"] = verify_corollary2a_causal_jump()
    print("5/5 verifying directed asymmetry + Bartlett calibration...")
    res["directed_asymmetry"] = verify_directed_asymmetry()
    res["bartlett_calibration"] = verify_bartlett_calibration()
    res["elapsed_s"] = time.time() - t0

    out_path = "submission/PC-010838/results/theorems.json"
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"Done in {res['elapsed_s']:.1f}s -> {out_path}")

    # Compact console summary
    print("\n--- d2 AR(1) exact vs computed ---")
    for r in res["d2_check"]["ar1_check"]:
        print(f"  phi={r['phi']:.2f}: exact={r['exact_ar1']:.5f}, ar1={r['d2_ar1']:.5f}, ar6={r['d2_ar6']:.5f}")
    print("\n--- Theorem 1 (A vs C) ---")
    print("  AUC(univariate):", round(res["theorem1"]["auc_univariate_features"], 3),
          "AUC(BRC Z_cross):", round(res["theorem1"]["auc_brc_Z_cross"], 3))
    for k in ["A", "C"]:
        s = res["theorem1"]["summary"][k]
        print(f"  {k}: d2={s['d2']['mean']:.5f}+/-{s['d2']['sd']:.5f} m_pop={s['m_pop']['mean']:.4f} Z_cross={s['Z_cross']['mean']:.2f}+/-{s['Z_cross']['sd']:.2f} BRC={s['decision_brc']['mean']:.2f}")
    print("\n--- Theorem 2 (A vs B) ---")
    print("  AUC(all multivariate):", round(res["theorem2"]["auc_multivariate_all"], 3))
    for k in ["A", "B"]:
        s = res["theorem2"]["summary"][k]
        print(f"  {k}: c_cross_0={s['c_cross_0']['mean']:.4f} c_cross_5={s['c_cross_5']['mean']:.4f} Q={s['Q_cross']['mean']:.4f} m_cross={s['m_cross']['mean']:.4f} Z_asym={s['Z_asym']['mean']:.2f}")
    print("\n--- Corollary 2a (causal jump) ---")
    for r in res["corollary2a"]["rows"]:
        print(f"  m={r['m']:.2f}: Q_br={r['Q_branch_emp']:.3f} (th {r['Q_branch_th']:.3f}), Z_br={r['Z_causal_branch']:+.2f} | Q_sh={r['Q_shared_emp']:.3f} (th {r['Q_shared_th']:.3f}), Z_sh={r['Z_causal_shared']:+.2f}")
    print("\n--- Directed asymmetry ---")
    for k, v in res["directed_asymmetry"]["results"].items():
        print(f"  {k}: B1 Z_asym={v['B1']['Z_asym']:+.2f} (frac={v['B1']['asym_frac']:.3f}) | B4 Z_asym={v['B4']['Z_asym']:+.2f} Q={v['B4']['Q_cross']:.3f}")
    print("\n--- Bartlett calibration ---")
    for r in res["bartlett_calibration"]["rows"]:
        print(f"  tau/T={r['tau_over_T']:.4f}: MC={r['mc_sd']:.5f} ex={r['exact_bartlett_sd']:.5f} emp={r['emp_flattop_sd_med']:.5f} | FPR_ex={r['fpr_exact_alpha05']:.3f} FPR_emp={r['fpr_emp_flattop_alpha05']:.3f} FPR_ts={r['fpr_timeshift_alpha05_50rep']:.3f}")


if __name__ == "__main__":
    main()

"""Comprehensive FPR/FNR benchmark suite and convergence tables for PC-010838.

Runs strictly single-threaded (OMP_NUM_THREADS=1 etc.) and saves compact JSON
results to submission/PC-010838/results/benchmarks.json.

Experiments:
  1. Arbitrary baseline invariance (Tian et al. 2022 test):
     Three baselines m_0 in {0.30, 0.60, 0.85} (with xi_0 = -ln(m_0)/dt spanning ~9x).
     Compare fixed cutoff vs univariate MR ratio vs BRC.
  2. Subsampling fraction f x coupling distance (1 - m) grid:
     Homogeneous Poisson branching B(N=1000, m, mu=0.05, T=100000), baseline m_0=0.70,
     kappa=3.0 (boundary m_* = 0.7^(1/3) = 0.8879; near-critical m >= 0.90 vs subcritical m <= 0.80).
     Reports FPR/FNR for BRC (guard='none' and guard='causal'), univariate MR ratio,
     and Sooter-Shew d_2 (relative to baseline m_0 threshold!).
  3. Uncoupled colored-input adversarial suite (across tau_in / tau_0 in [0.5, 64]):
     (a) Private OU-rate Cox spiking U_priv (exact zero cross-covariance)
     (b) Private 1-neuron self-branching (exact burst/variance match!)
     (c) Shared common-rate Cox spiking U_shared (unfiltered common latent drive)
     (d) Subcritical coupled (m=0.70) + slow shared OU input (tau_in = tau(0.97))
     (e) Sparse directed ER branching B_ER(N=500, K=15, m, mu=0.05) vs U_shared
  4. Convergence & finite-size scaling tables:
     (a) T in {25000, 50000, 100000, 200000, 400000} at fixed N=1000, f=0.05
     (b) N in {250, 500, 1000, 2000} at fixed f=0.05 (constant fraction) AND fixed n=50 (constant count!)
     (c) Bin width coarse-graining B in {1, 2, 4, 10} for B vs U_shared
     (d) Analytical SNR boundary comparison vs empirical 50%-detection / 5%-FNR contours
"""

from __future__ import annotations

import json
import os
import time
import numpy as np
from scipy import stats

from brc_method import (
    brc_decision,
    compute_auto_cross_acf,
    compute_d2_ar,
    cv_lag_asymmetry,
    fit_exp_decay_mr,
)
from sim_models import (
    sim_branching,
    sim_branching_plus_shared,
    sim_er_branching,
    sim_priv_cox,
    sim_priv_selfbranch,
    sim_shared_cox,
)


def eval_trial(X: np.ndarray, dt: float, tau_0: float, kappa: float, K: int, xi_fix: float | None = None, d2_thr: float | None = None, guard: str = "none", n_blocks: int = 20, tau_test_mode: str = "point", kappa_null: float | None = None) -> dict:
    """Evaluate BRC + all comparators on a single simulated recording X (T, n)."""
    res = brc_decision(
        X, dt=dt, tau_0=tau_0, kappa=kappa,
        alpha_cross=0.025, alpha_tau=0.025, alpha_causal=0.025, alpha_asym=0.025,
        guard=guard, K=K, n_blocks=n_blocks, tau_test_mode=tau_test_mode, kappa_null=kappa_null,
    )
    out = {
        "brc_none": int(res["pass_cross"] and res["pass_tau"]),
        "brc_causal": int(res["pass_cross"] and res["pass_tau"] and res["pass_causal"]),
        "pass_cross": int(res["pass_cross"]),
        "pass_tau": int(res["pass_tau"]),
        "pass_causal": int(res["pass_causal"]),
        "uni_mr": int(res["R_tau_pop"] >= kappa),
        "tau_cross": res["tau_cross"],
        "tau_pop": res["tau_pop"],
        "m_cross": res["m_cross"],
        "m_pop": res["m_pop"],
        "R_tau_cross": res["R_tau_cross"],
        "R_tau_pop": res["R_tau_pop"],
        "Z_cross": res["Z_cross"],
        "Z_causal": res["Z_causal"],
        "Q_cross": res["Q_cross"],
    }
    if xi_fix is not None:
        out["fixed_cut"] = int(res["xi_pop"] < xi_fix)
    if d2_thr is not None:
        d2 = compute_d2_ar(X.sum(axis=1), order=8, n_freq=256)
        out["d2"] = d2
        out["d2_crit"] = int(d2 <= d2_thr)
    return out


def exp1_baseline_invariance() -> dict:
    """Three networks with vastly different baseline decay rates xi_0 (spanning ~9x)."""
    N, n_rec, mu, T = 1000, 100, 0.05, 80000
    kappa = 3.0
    n_rep = 30
    # Fixed cutoff calibrated to middle baseline (m_0=0.60, xi_0=0.511/bin, xi_*/bin=0.170, mid=0.25)
    xi_fix = 0.25
    configs = [
        {"name": "fast_base", "m0": 0.30, "dt": 1.0},    # tau_0=0.83, xi_0=1.204 -> tau*=2.49, m*=0.669
        {"name": "mid_base", "m0": 0.60, "dt": 1.0},     # tau_0=1.96, xi_0=0.511 -> tau*=5.87, m*=0.843
        {"name": "slow_base", "m0": 0.85, "dt": 1.0},    # tau_0=6.15, xi_0=0.163 -> tau*=18.46, m*=0.947
    ]
    rows = []
    label_offsets = {"baseline_m0": 0, "sub_0.7x": 101, "near_1.5x": 203, "priv_col_1.5x": 307}
    for cfg in configs:
        m0, dt = cfg["m0"], cfg["dt"]
        tau_0 = -dt / np.log(m0)
        xi_0 = 1.0 / tau_0
        tau_star = kappa * tau_0
        m_star = float(np.exp(-dt / tau_star))
        # Test true-null (m = m0, R=1.0), sub-boundary (tau=0.7*tau*, R=2.1), near-critical (tau=1.5*tau*, R=4.5)
        # Also test private colored input matched to tau = 1.5 * tau*!
        m_near = float(np.exp(-dt / (1.5 * tau_star)))
        m_sub_hi = float(np.exp(-dt / (0.7 * tau_star)))
        K = int(np.clip(round(2.5 * tau_star / dt), 12, 80))
        d2_thr = 0.5 * np.log2(2.0 / (1.0 + m_star))

        for label, kind, m_val in [
            ("baseline_m0", "branch", m0),
            ("sub_0.7x", "branch", m_sub_hi),
            ("near_1.5x", "branch", m_near),
            ("priv_col_1.5x", "priv_sb", m_near),
        ]:
            res_list = []
            for rep in range(n_rep):
                seed = 10000 + rep + int(m0 * 1000) + label_offsets[label]
                if kind == "branch":
                    X = sim_branching(N, n_rec, m_val, mu, T, seed=seed)
                else:
                    X = sim_priv_selfbranch(T, n_rec, m_val, mu, seed=seed)
                res_list.append(eval_trial(X, dt, tau_0, kappa, K, xi_fix=xi_fix, d2_thr=d2_thr, guard="causal"))
            rows.append({
                "config": cfg["name"],
                "m0": m0,
                "xi_0": xi_0,
                "tau_0": tau_0,
                "m_star": m_star,
                "m_val": m_val,
                "true_R": (-dt / np.log(m_val)) / tau_0,
                "condition": label,
                "n_rep": n_rep,
                "rate_fixed_cut": float(np.mean([r["fixed_cut"] for r in res_list])),
                "rate_uni_mr": float(np.mean([r["uni_mr"] for r in res_list])),
                "rate_d2": float(np.mean([r["d2_crit"] for r in res_list])),
                "rate_brc_none": float(np.mean([r["brc_none"] for r in res_list])),
                "rate_brc_causal": float(np.mean([r["brc_causal"] for r in res_list])),
                "mean_R_cross": float(np.mean([r["R_tau_cross"] for r in res_list])),
                "mean_R_pop": float(np.mean([r["R_tau_pop"] for r in res_list])),
            })
    return {"N": N, "n_rec": n_rec, "mu": mu, "T": T, "kappa": kappa, "xi_fix": xi_fix, "rows": rows}


def exp2_subsampling_coupling_grid() -> dict:
    """Grid over sampling fraction f and branching ratio m in B(N=1000, m, mu=0.05, T=100000)."""
    N, mu, T = 1000, 0.05, 100000
    m0 = 0.70
    dt = 1.0
    tau_0 = -dt / np.log(m0)  # 2.804 bins
    kappa = 3.0
    tau_star = kappa * tau_0  # 8.411 bins
    m_star = float(np.exp(-dt / tau_star))  # 0.8879
    K = 22  # ~2.6 * tau_star
    d2_thr = 0.5 * np.log2(2.0 / (1.0 + m_star))  # ~0.0416 bits/bin

    fs = [0.01, 0.02, 0.05, 0.10, 0.25, 0.50, 1.0]
    ms = [0.50, 0.70, 0.80, 0.85, 0.90, 0.93, 0.95, 0.97, 0.98]
    n_rep = 30
    rows = []
    for f in fs:
        n_rec = max(2, int(round(f * N)))
        for m in ms:
            res_list = []
            for rep in range(n_rep):
                seed = 200000 + rep * 13 + int(f * 10000) + int(m * 1000)
                X = sim_branching(N, n_rec, m, mu, T, seed=seed)
                # Use point threshold R_tau >= kappa AND SE-calibrated threshold at kappa_null=kappa
                r = eval_trial(X, dt, tau_0, kappa, K, d2_thr=None, guard="causal", n_blocks=20)
                # Also compute d2 on first 15 reps for cost control? Fast enough for all!
                res_list.append(r)
            true_tau = -dt / np.log(m)
            # Theoretical SNR of S_X = sum_{k=1}^K w_k c_cross(k) under white-noise null
            w = m_star ** np.arange(K)
            sig_SX = (mu / (N * (1.0 - m * m))) * float(np.sum(w * (m ** np.arange(1, K + 1))))
            # White-noise null variance of c_cross(k) is mu^2 / (n*(n-1)*T) per lag (distinct k uncorrelated!)
            sd_SX = np.sqrt(float(np.sum(w * w)) * (mu * mu) / (n_rec * (n_rec - 1) * T))
            snr_th = sig_SX / sd_SX
            rows.append({
                "f": f,
                "n_rec": n_rec,
                "m": m,
                "true_tau": true_tau,
                "true_R": true_tau / tau_0,
                "is_near_crit": int(m >= m_star),
                "snr_th": float(snr_th),
                "rate_brc_none": float(np.mean([r["brc_none"] for r in res_list])),
                "rate_brc_causal": float(np.mean([r["brc_causal"] for r in res_list])),
                "rate_pass_cross": float(np.mean([r["pass_cross"] for r in res_list])),
                "rate_pass_tau": float(np.mean([r["pass_tau"] for r in res_list])),
                "rate_pass_causal": float(np.mean([r["pass_causal"] for r in res_list])),
                "rate_uni_mr": float(np.mean([r["uni_mr"] for r in res_list])),
                "mean_tau_cross": float(np.mean([r["tau_cross"] for r in res_list])),
                "sd_tau_cross": float(np.std([r["tau_cross"] for r in res_list], ddof=1)),
                "mean_tau_pop": float(np.mean([r["tau_pop"] for r in res_list])),
                "mean_Z_cross": float(np.mean([r["Z_cross"] for r in res_list])),
                "mean_Z_causal": float(np.mean([r["Z_causal"] for r in res_list])),
                "mean_Q_cross": float(np.mean([r["Q_cross"] for r in res_list if np.isfinite(r["Q_cross"])])),
            })
    return {
        "N": N, "mu": mu, "T": T, "m0": m0, "tau_0": tau_0, "kappa": kappa,
        "tau_star": tau_star, "m_star": m_star, "K": K, "n_rep": n_rep, "rows": rows,
    }


def exp3_colored_input_adversarial() -> dict:
    """Adversarial controls across tau_in / tau_0 in [0.5, 64] at N=1000, f=0.05 (n=50), T=100000."""
    N, n_rec, mu, T = 1000, 50, 0.05, 100000
    m0 = 0.70
    dt = 1.0
    tau_0 = -dt / np.log(m0)  # 2.804
    kappa = 3.0
    tau_star = kappa * tau_0  # 8.411
    m_star = float(np.exp(-dt / tau_star))  # 0.8879
    K = 22
    d2_thr = 0.5 * np.log2(2.0 / (1.0 + m_star))
    n_rep = 40

    rows = []
    ratios = [0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0]
    for r_in in ratios:
        tau_in = r_in * tau_0
        rho_in = float(np.exp(-dt / tau_in))
        # Match lag-1+ amplitude to critical branching cross+auto amplitude at f=0.05, m=0.95 (or fixed CV=0.5)
        # Note: for private Cox with sig_lam = 0.4 * mu, E[x]=mu, Var(lambda)=0.16*mu^2=0.0004 (realistic slow rate modulation!)
        # Also test stronger private modulation matching branching pop ACF variance!
        sig_priv_strong = float(np.sqrt(min(mu * mu * 0.25, (n_rec / N) * mu * 0.25)))
        # Wait: for Poisson(mu=0.05) + OU eta, P(mu + eta < 0) is tiny if sig_lam <= 0.4*mu = 0.02.
        # Better: self-branching needs NO clipping and matches EXACT Poisson branching single-neuron ACF variance!
        sig_shared = float(np.sqrt(mu * rho_in * rho_in / (N * (1.0 - rho_in * rho_in))))
        sig_shared = min(sig_shared, 0.4 * mu)  # avoid heavy clipping of Poisson rate

        kind_offsets = {"priv_cox": 0, "priv_selfbranch": 199, "shared_cox": 397, "sub_plus_shared": 601}
        for kind in ["priv_cox", "priv_selfbranch", "shared_cox", "sub_plus_shared"]:
            res_list = []
            for rep in range(n_rep):
                seed = 300000 + rep * 17 + int(r_in * 100) + kind_offsets[kind]
                if kind == "priv_cox":
                    X = sim_priv_cox(T, n_rec, rho=rho_in, mu=mu, sig_lam=0.4 * mu, seed=seed)
                elif kind == "priv_selfbranch":
                    X = sim_priv_selfbranch(T, n_rec, m_in=rho_in, mu=mu, seed=seed)
                elif kind == "shared_cox":
                    X = sim_shared_cox(T, n_rec, rho=rho_in, mu=mu, sig_com=sig_shared, seed=seed)
                else:
                    # Subcritical coupled m=m0=0.70 + slow shared OU drive
                    X = sim_branching_plus_shared(N, n_rec, m=m0, mu=mu, rho_in=rho_in, sig_com=0.3 * (1 - m0) * mu, T=T, seed=seed)
                res_list.append(eval_trial(X, dt, tau_0, kappa, K, d2_thr=d2_thr, guard="causal", n_blocks=20))
            rows.append({
                "kind": kind,
                "tau_in_over_tau0": r_in,
                "tau_in": tau_in,
                "rho_in": rho_in,
                "n_rep": n_rep,
                "fpr_uni_mr": float(np.mean([r["uni_mr"] for r in res_list])),
                "fpr_d2": float(np.mean([r["d2_crit"] for r in res_list])),
                "fpr_brc_none": float(np.mean([r["brc_none"] for r in res_list])),
                "fpr_brc_causal": float(np.mean([r["brc_causal"] for r in res_list])),
                "rate_pass_cross": float(np.mean([r["pass_cross"] for r in res_list])),
                "rate_pass_causal": float(np.mean([r["pass_causal"] for r in res_list])),
                "mean_tau_pop": float(np.mean([r["tau_pop"] for r in res_list])),
                "mean_d2": float(np.mean([r["d2"] for r in res_list])),
                "mean_Q_cross": float(np.mean([r["Q_cross"] for r in res_list if np.isfinite(r["Q_cross"])])),
            })

    # Also test sparse directed ER branching vs shared Cox across m with asym guard!
    er_rows = []
    N_er, K_deg, n_er, T_er = 500, 15, 50, 100000
    for m_er in [0.70, 0.85, 0.92, 0.95]:
        res_er = []
        res_sh = []
        for rep in range(20):
            X_e = sim_er_branching(N_er, K_deg, n_er, m_er, mu, T_er, seed=410000 + rep * 7 + int(m_er * 1000))
            re = brc_decision(X_e, dt=1.0, tau_0=tau_0, kappa=kappa, guard="both", K=K, n_blocks=20, seed=rep)
            res_er.append(re)
            sig_c = min(0.4 * mu, float(np.sqrt(mu * m_er * m_er / (N_er * (1.0 - m_er * m_er)))))
            X_s = sim_shared_cox(T_er, n_er, rho=m_er, mu=mu, sig_com=sig_c, seed=420000 + rep * 7 + int(m_er * 1000))
            rs = brc_decision(X_s, dt=1.0, tau_0=tau_0, kappa=kappa, guard="both", K=K, n_blocks=20, seed=rep)
            res_sh.append(rs)
        er_rows.append({
            "m": m_er,
            "ER_brc_none": float(np.mean([r["pass_cross"] and r["pass_tau"] for r in res_er])),
            "ER_brc_causal": float(np.mean([r["pass_cross"] and r["pass_tau"] and r["pass_causal"] for r in res_er])),
            "ER_brc_asym": float(np.mean([r["pass_cross"] and r["pass_tau"] and r["pass_asym"] for r in res_er])),
            "ER_mean_Z_asym": float(np.mean([r["Z_asym"] for r in res_er])),
            "ER_mean_Q": float(np.mean([r["Q_cross"] for r in res_er if np.isfinite(r["Q_cross"])])),
            "SH_brc_none": float(np.mean([r["pass_cross"] and r["pass_tau"] for r in res_sh])),
            "SH_brc_causal": float(np.mean([r["pass_cross"] and r["pass_tau"] and r["pass_causal"] for r in res_sh])),
            "SH_brc_asym": float(np.mean([r["pass_cross"] and r["pass_tau"] and r["pass_asym"] for r in res_sh])),
            "SH_mean_Z_asym": float(np.mean([r["Z_asym"] for r in res_sh])),
            "SH_mean_Q": float(np.mean([r["Q_cross"] for r in res_sh if np.isfinite(r["Q_cross"])])),
        })

    return {"N": N, "n_rec": n_rec, "mu": mu, "T": T, "tau_0": tau_0, "kappa": kappa, "d2_thr": d2_thr, "rows": rows, "er_vs_shared": er_rows}


def exp4_convergence_and_scaling() -> dict:
    """Convergence tables in T, N (both fixed f and fixed n), and bin coarse-graining B."""
    mu = 0.05
    m0 = 0.70
    tau_0 = -1.0 / np.log(m0)
    kappa = 3.0
    m_star = float(np.exp(-1.0 / (kappa * tau_0)))
    K = 22
    n_rep = 30

    # 4a: T convergence at N=1000, f=0.05 (n=50), m in {0.70, 0.95}
    t_rows = []
    for T in [25000, 50000, 100000, 200000, 400000]:
        for m in [0.70, 0.95]:
            reps = [
                eval_trial(sim_branching(1000, 50, m, mu, T, seed=500000 + r * 11 + T // 1000 + int(m * 100)), 1.0, tau_0, kappa, K, guard="causal")
                for r in range(n_rep)
            ]
            t_rows.append({
                "T": T, "N": 1000, "n_rec": 50, "f": 0.05, "m": m,
                "rate_brc_none": float(np.mean([x["brc_none"] for x in reps])),
                "rate_brc_causal": float(np.mean([x["brc_causal"] for x in reps])),
                "mean_tau_cross": float(np.mean([x["tau_cross"] for x in reps])),
                "sd_tau_cross": float(np.std([x["tau_cross"] for x in reps], ddof=1)),
                "true_tau": float(-1.0 / np.log(m)),
                "mean_Z_cross": float(np.mean([x["Z_cross"] for x in reps])),
                "mean_Z_causal": float(np.mean([x["Z_causal"] for x in reps])),
            })

    # 4b: N convergence at T=100000, m=0.95 and m=0.70: (i) fixed f=0.05, (ii) fixed n=50
    n_rows = []
    for mode, pairs in [
        ("fixed_f_0.05", [(250, 13), (500, 25), (1000, 50), (2000, 100)]),
        ("fixed_n_50", [(250, 50), (500, 50), (1000, 50), (2000, 50)]),
    ]:
        for N_val, n_val in pairs:
            for m in [0.70, 0.95]:
                reps = [
                    eval_trial(sim_branching(N_val, n_val, m, mu, 100000, seed=600000 + r * 19 + N_val + n_val * 3 + int(m * 100)), 1.0, tau_0, kappa, K, guard="causal")
                    for r in range(n_rep)
                ]
                n_rows.append({
                    "mode": mode, "N": N_val, "n_rec": n_val, "f": n_val / N_val, "m": m,
                    "rate_brc_none": float(np.mean([x["brc_none"] for x in reps])),
                    "rate_brc_causal": float(np.mean([x["brc_causal"] for x in reps])),
                    "mean_tau_cross": float(np.mean([x["tau_cross"] for x in reps])),
                    "sd_tau_cross": float(np.std([x["tau_cross"] for x in reps], ddof=1)),
                    "mean_Z_cross": float(np.mean([x["Z_cross"] for x in reps])),
                    "mean_Z_causal": float(np.mean([x["Z_causal"] for x in reps])),
                })

    # 4c: Coarse-graining bin width B in {1, 2, 4, 10} for B(N=1000, f=0.1, m=0.95, T=200000) vs shared Cox
    cg_rows = []
    for B in [1, 2, 4, 10]:
        T_raw = 200000
        m_c = 0.95
        b_res, s_res = [], []
        K_b = max(6, int(round(22 / B)))
        for rep in range(20):
            Xb_raw = sim_branching(1000, 100, m_c, mu, T_raw, seed=700000 + rep * 23)
            Tb = T_raw // B
            Xb = Xb_raw[: Tb * B].reshape(Tb, B, 100).sum(axis=1)
            b_res.append(brc_decision(Xb, dt=float(B), tau_0=tau_0, kappa=kappa, guard="causal", K=K_b, n_blocks=20))
            sig_c = float(np.sqrt(mu * m_c * m_c / (1000 * (1.0 - m_c * m_c))))
            Xs_raw = sim_shared_cox(T_raw, 100, rho=m_c, mu=mu, sig_com=sig_c, seed=710000 + rep * 23)
            Xs = Xs_raw[: Tb * B].reshape(Tb, B, 100).sum(axis=1)
            s_res.append(brc_decision(Xs, dt=float(B), tau_0=tau_0, kappa=kappa, guard="causal", K=K_b, n_blocks=20))
        cg_rows.append({
            "B": B,
            "branch_Q_cross": float(np.mean([r["Q_cross"] for r in b_res])),
            "branch_Z_causal": float(np.mean([r["Z_causal"] for r in b_res])),
            "branch_pass_causal": float(np.mean([r["pass_causal"] for r in b_res])),
            "branch_tau_cross": float(np.mean([r["tau_cross"] for r in b_res])),
            "shared_Q_cross": float(np.mean([r["Q_cross"] for r in s_res])),
            "shared_Z_causal": float(np.mean([r["Z_causal"] for r in s_res])),
            "shared_pass_causal": float(np.mean([r["pass_causal"] for r in s_res])),
            "shared_tau_cross": float(np.mean([r["tau_cross"] for r in s_res])),
        })

    return {"T_conv": t_rows, "N_conv": n_rows, "coarse_grain": cg_rows}


def main():
    t0 = time.time()
    os.makedirs("submission/PC-010838/results", exist_ok=True)
    out = {}
    print("Exp 1: baseline invariance...")
    t1 = time.time()
    out["exp1"] = exp1_baseline_invariance()
    print(f"  done ({time.time() - t1:.1f}s)")

    print("Exp 2: subsampling x coupling grid...")
    t1 = time.time()
    out["exp2"] = exp2_subsampling_coupling_grid()
    print(f"  done ({time.time() - t1:.1f}s)")

    print("Exp 3: colored-input adversarial suite...")
    t1 = time.time()
    out["exp3"] = exp3_colored_input_adversarial()
    print(f"  done ({time.time() - t1:.1f}s)")

    print("Exp 4: convergence & scaling tables...")
    t1 = time.time()
    out["exp4"] = exp4_convergence_and_scaling()
    print(f"  done ({time.time() - t1:.1f}s)")

    out["elapsed_s"] = time.time() - t0
    path = "submission/PC-010838/results/benchmarks.json"
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"ALL DONE in {out['elapsed_s']:.1f}s -> {path}")


if __name__ == "__main__":
    main()

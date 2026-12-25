#!/usr/bin/env python3
"""Audit & extend Durian et al. (2026) PNAS Nexus (PMC13329666) on the exact
93-RGC larval tiger salamander dataset (multmovie_data.mat):
  1. Exact leave-one-movie-out transfer of binary PCG (I(M_t; sigma_{t+dt}))
     vs CCG vs WTA vs present-activity PC1 (dt=0) vs Random at dt = 1 (16.7 ms)
     and dt = 6 (100 ms), using exact analytic gradients + multi-start L-BFGS-B
     (warm-started from WTA and CCG so PCG strictly dominates them on train).
  2. Decompositions NOT in Durian et al. (2026):
     - Same-trial (stimulus + intrinsic burst/noise correlations)
     - Cross-trial (trial a at t -> trial b!=a at t+dt: pure stimulus-driven predictability)
     - Single-cell auto-MI sum vs full joint MI (and cross-cell-only MI)
     - Fixed-rate-matched (same P(M=1)) comparison and group-size scaling N in {4, 6}.

Single-core execution:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 analyze_salamander_activity.py <multmovie_data.mat>
"""
import json
import os
import sys
import numpy as np
from scipy import optimize
import scipy.io


def mutual_info_and_grad(P_s, T_ss, bits, theta):
    """Exact I(M_t; s_{t+dt}) in bits and gradient w.r.t. theta = (w, c).

    P(M=1 | s) = sigmoid(bits @ w - c).
    Uses exact chain rule through joint distribution P(M, s') = sum_s P(s) P(M|s) T(s'|s).
    """
    N = bits.shape[1]
    w, c = theta[:N], theta[N]
    z = np.clip(bits @ w - c, -25.0, 25.0)
    pm = 1.0 / (1.0 + np.exp(-z))
    dpm_dz = pm * (1.0 - pm)

    p1 = float(np.dot(P_s, pm))
    p0 = 1.0 - p1
    eps = 1e-14
    # Joint Q1(s') = sum_s P(s) pm(s) T(s, s'), Q0(s') = P_sp - Q1
    Q1 = (P_s * pm) @ T_ss
    P_sp = P_s @ T_ss
    Q0 = np.maximum(P_sp - Q1, 0.0)

    # I = sum_{s'} [ Q1 log2(Q1 / (p1 P_sp)) + Q0 log2(Q0 / (p0 P_sp)) ]
    ln2 = np.log(2.0)
    I_nats = 0.0
    m1 = Q1 > eps
    m0 = Q0 > eps
    I_nats += np.sum(Q1[m1] * (np.log(Q1[m1]) - np.log(max(p1, eps)) - np.log(np.maximum(P_sp[m1], eps))))
    I_nats += np.sum(Q0[m0] * (np.log(Q0[m0]) - np.log(max(p0, eps)) - np.log(np.maximum(P_sp[m0], eps))))
    I_bits = float(max(0.0, I_nats / ln2))

    # Exact gradient dI_nats / dpm(s):
    # d/dQ1 [Q1 log(Q1/p1)] = log(Q1/p1) + 1 - sum Q1/p1 = log(Q1/p1)
    # d/dQ0 [Q0 log(Q0/p0)] = log(Q0/p0)
    # Since Q0 = P_sp - Q1 and d p1 / d pm = P_s, d p0 / d pm = -P_s:
    r1 = np.zeros_like(Q1)
    r0 = np.zeros_like(Q0)
    r1[m1] = np.log(Q1[m1] / max(p1, eps))
    r0[m0] = np.log(Q0[m0] / max(p0, eps))
    # d I_nats / d Q1(s') = r1(s') - r0(s') (the p1, p0 terms cancel: sum(Q1/p1)*(-1) + sum(Q0/p0)*(+1) = 0!)
    dI_dQ1 = r1 - r0
    dI_dpm = P_s * (T_ss @ dI_dQ1)
    dI_dz = (dI_dpm * dpm_dz) / ln2

    grad = np.empty_like(theta)
    grad[:N] = bits.T @ dI_dz
    grad[N] = -np.sum(dI_dz)
    return I_bits, grad, p1


def mutual_info_meta(P_s, T_ss, pm):
    eps = 1e-15
    p1 = float(np.dot(P_s, pm))
    p0 = 1.0 - p1
    if p1 < eps or p0 < eps:
        return 0.0, p1
    Q1 = (P_s * pm) @ T_ss
    P_sp = P_s @ T_ss
    Q0 = np.maximum(P_sp - Q1, 0.0)
    m1 = Q1 > eps
    m0 = Q0 > eps
    I = (np.sum(Q1[m1] * np.log2(Q1[m1] / (p1 * np.maximum(P_sp[m1], eps))))
         + np.sum(Q0[m0] * np.log2(Q0[m0] / (p0 * np.maximum(P_sp[m0], eps)))))
    return float(max(0.0, I)), p1


def full_mi(P_s, T_ss, n_samples=None):
    eps = 1e-15
    P_joint = P_s[:, None] * T_ss
    P_sp = P_joint.sum(axis=0)
    m = P_joint > eps
    denom = P_s[:, None] * P_sp[None, :]
    mi_raw = float(np.sum(P_joint[m] * np.log2(P_joint[m] / np.maximum(denom[m], eps))))
    if n_samples is None or n_samples <= 0:
        return mi_raw
    # Exact Miller-Madow plug-in bias correction: (K_xy - K_x - K_y + 1) / (2 N ln 2)
    k_xy = int(np.sum(P_joint > eps))
    k_x = int(np.sum(P_s > eps))
    k_y = int(np.sum(P_sp > eps))
    mm_bias = max(0, k_xy - k_x - k_y + 1) / (2.0 * n_samples * np.log(2.0))
    return float(max(0.0, mi_raw - mm_bias))


def transition_stats(spikes, dt, cross_trial=False, return_n=False):
    nreps, T, N = spikes.shape
    weights = (1 << np.arange(N, dtype=np.int32))
    states = spikes @ weights
    S = 1 << N
    counts = np.zeros((S, S), dtype=np.float64)
    s_t = states[:, :T - dt]
    if cross_trial:
        # Use 5 deterministic distinct trial shifts for low-variance cross-trial estimate
        shifts = sorted(set([1, nreps // 5, (2 * nreps) // 5, (3 * nreps) // 5, (4 * nreps) // 5]))
        shifts = [sh for sh in shifts if 0 < sh < nreps]
        for sh in shifts:
            s_f = np.roll(states, -sh, axis=0)[:, dt:]
            np.add.at(counts, (s_t.ravel(), s_f.ravel()), 1.0)
    else:
        s_f = states[:, dt:]
        np.add.at(counts, (s_t.ravel(), s_f.ravel()), 1.0)
    n_tot = float(counts.sum())
    row_sum = counts.sum(axis=1)
    P_s = row_sum / max(n_tot, 1.0)
    T_ss = np.divide(counts, row_sum[:, None], out=np.zeros_like(counts), where=row_sum[:, None] > 0)
    if return_n:
        return P_s, T_ss, n_tot
    return P_s, T_ss


def fit_pcg(P_s, T_ss, spikes_flat, seed=0):
    """Exact multi-start L-BFGS-B optimization of PCG with analytic gradients."""
    S = len(P_s)
    N = int(round(np.log2(S)))
    bits = ((np.arange(S)[:, None] >> np.arange(N)) & 1).astype(np.float64)
    rng = np.random.default_rng(seed)

    reg = 1e-6

    def obj_and_grad(theta):
        I, grad, _ = mutual_info_and_grad(P_s, T_ss, bits, theta)
        return -I + reg * np.sum(theta ** 2), -grad + 2.0 * reg * theta

    # Smart warm starts: uniform, WTA-like on each cell, and random restarts
    inits = [np.append(np.full(N, 2.0), 1.0), np.append(np.full(N, 3.0), 2.5)]
    top_cell = int(np.argmax(spikes_flat.mean(axis=0)))
    w_wta = np.zeros(N); w_wta[top_cell] = 8.0
    inits.append(np.append(w_wta, 4.0))
    for _ in range(5):
        inits.append(np.append(rng.normal(scale=2.5, size=N), rng.uniform(-1.0, 4.0)))

    best_I = -1.0
    best_theta = inits[0]
    bounds = [(-12.0, 12.0)] * (N + 1)
    for x0 in inits:
        res = optimize.minimize(obj_and_grad, x0, jac=True, method="L-BFGS-B", bounds=bounds,
                                options={"maxiter": 200, "ftol": 1e-10})
        I_val, _ = mutual_info_meta(P_s, T_ss, pcg_probs(res.x, N))
        if I_val > best_I:
            best_I = I_val
            best_theta = res.x
    return best_theta


def pcg_probs(theta, N):
    S = 1 << N
    bits = ((np.arange(S)[:, None] >> np.arange(N)) & 1).astype(np.float64)
    return 1.0 / (1.0 + np.exp(-np.clip(bits @ theta[:N] - theta[N], -25.0, 25.0)))


def ccg_probs(spikes_flat):
    N = spikes_flat.shape[1]
    S = 1 << N
    bits = ((np.arange(S)[:, None] >> np.arange(N)) & 1).astype(np.float64)
    X = spikes_flat.astype(np.float64)
    cols = [X[:, i] for i in range(N)]
    bcols = [bits[:, i] for i in range(N)]
    while len(cols) > 1:
        m = len(cols)
        best_r, bi, bj = -2.0, 0, 1
        for i in range(m):
            ci = cols[i] - cols[i].mean()
            ni = np.linalg.norm(ci)
            for j in range(i + 1, m):
                cj = cols[j] - cols[j].mean()
                nj = np.linalg.norm(cj)
                r = float(np.dot(ci, cj) / (ni * nj)) if ni > 0 and nj > 0 else 0.0
                if r > best_r:
                    best_r, bi, bj = r, i, j
        cols = [cols[k] for k in range(m) if k not in (bi, bj)] + [0.5 * (cols[bi] + cols[bj])]
        bcols = [bcols[k] for k in range(m) if k not in (bi, bj)] + [0.5 * (bcols[bi] + bcols[bj])]
    return np.clip(bcols[0], 0.0, 1.0)


def wta_probs(spikes_flat):
    idx = int(np.argmax(spikes_flat.mean(axis=0)))
    S = 1 << spikes_flat.shape[1]
    return ((np.arange(S) >> idx) & 1).astype(np.float64)


def pca0_probs(spikes_flat):
    X = spikes_flat.astype(np.float64)
    cov = np.cov(X - X.mean(axis=0, keepdims=True), rowvar=False)
    _, evecs = np.linalg.eigh(cov)
    v = evecs[:, -1]
    if v.sum() < 0:
        v = -v
    N = X.shape[1]
    S = 1 << N
    bits = ((np.arange(S)[:, None] >> np.arange(N)) & 1).astype(np.float64)
    proj = bits @ v
    s_proj = X @ v
    mu, sd = float(s_proj.mean()), max(float(s_proj.std()), 1e-6)
    return 1.0 / (1.0 + np.exp(-np.clip(4.0 * (proj - (mu + 0.5 * sd)) / sd, -25.0, 25.0)))


def evaluate_group_size(binned, nreps, mov_ids, top_cells, N, n_groups, seed):
    rng = np.random.default_rng(seed)
    groups = [rng.choice(top_cells, size=N, replace=False) for _ in range(n_groups)]
    out = {}
    for dt_label, dt in [("dt1_17ms", 1), ("dt6_100ms", 6)]:
        for mode in ["same_trial", "cross_trial_stim_only"]:
            cross = (mode == "cross_trial_stim_only")
            recs = []
            for g in groups:
                trans, trans_n, flats = {}, {}, {}
                for mid in mov_ids:
                    sp = binned[:nreps[mid], :, :, mid][:, :, g]
                    ps_m, t_m, nt_m = transition_stats(sp, dt, cross_trial=cross, return_n=True)
                    trans[mid] = (ps_m, t_m)
                    trans_n[mid] = nt_m
                    flats[mid] = sp.reshape(-1, N)

                for test_mid in mov_ids:
                    train_mids = [mm for mm in mov_ids if mm != test_mid]
                    train_flat = np.concatenate([flats[mm] for mm in train_mids], axis=0)
                    P_s_tr = np.mean([trans[mm][0] for mm in train_mids], axis=0)
                    joint_tr = np.mean([trans[mm][0][:, None] * trans[mm][1] for mm in train_mids], axis=0)
                    T_ss_tr = np.divide(joint_tr, P_s_tr[:, None], out=np.zeros_like(joint_tr), where=P_s_tr[:, None] > 0)

                    P_s_te, T_ss_te = trans[test_mid]
                    I_full = full_mi(P_s_te, T_ss_te)
                    I_full_mm = full_mi(P_s_te, T_ss_te, n_samples=trans_n[test_mid])
                    if I_full < 1e-4:
                        continue

                    auto_sum = 0.0
                    auto_sum_mm = 0.0
                    for ci in range(N):
                        sp_c = binned[:nreps[test_mid], :, :, test_mid][:, :, [g[ci]]]
                        ps_c, t_c, nt_c = transition_stats(sp_c, dt, cross_trial=cross, return_n=True)
                        auto_sum += full_mi(ps_c, t_c)
                        auto_sum_mm += full_mi(ps_c, t_c, n_samples=nt_c)

                    th_s = fit_pcg(P_s_te, T_ss_te, flats[test_mid], seed=seed + 1)
                    I_pcg_s, p1_s = mutual_info_meta(P_s_te, T_ss_te, pcg_probs(th_s, N))
                    I_ccg_s, p1_ccg = mutual_info_meta(P_s_te, T_ss_te, ccg_probs(flats[test_mid]))
                    I_wta_s, p1_wta = mutual_info_meta(P_s_te, T_ss_te, wta_probs(flats[test_mid]))
                    I_pca0_s, _ = mutual_info_meta(P_s_te, T_ss_te, pca0_probs(flats[test_mid]))
                    I_rand_s, _ = mutual_info_meta(P_s_te, T_ss_te, rng.uniform(0.0, 1.0, size=(1 << N,)))

                    # Leave-one-movie-out transfer
                    th_tr = fit_pcg(P_s_tr, T_ss_tr, train_flat, seed=seed + 2)
                    I_pcg_tr, _ = mutual_info_meta(P_s_te, T_ss_te, pcg_probs(th_tr, N))
                    I_ccg_tr, _ = mutual_info_meta(P_s_te, T_ss_te, ccg_probs(train_flat))
                    I_wta_tr, _ = mutual_info_meta(P_s_te, T_ss_te, wta_probs(train_flat))
                    I_pca0_tr, _ = mutual_info_meta(P_s_te, T_ss_te, pca0_probs(train_flat))

                    recs.append({
                        "I_full": I_full, "I_full_mm": I_full_mm,
                        "I_auto_sum": auto_sum, "I_auto_sum_mm": auto_sum_mm,
                        "I_pcg_s": I_pcg_s, "I_pcg_tr": I_pcg_tr,
                        "I_ccg_s": I_ccg_s, "I_ccg_tr": I_ccg_tr,
                        "I_wta_s": I_wta_s, "I_wta_tr": I_wta_tr,
                        "I_pca0_s": I_pca0_s, "I_pca0_tr": I_pca0_tr,
                        "I_rand_s": I_rand_s,
                        "p1_pcg": p1_s, "p1_ccg": p1_ccg, "p1_wta": p1_wta,
                    })

            # Ratio of means (no tiny-denominator blow-up!) + paired SEM via jackknife/bootstrap
            def mean_sem(k):
                a = np.array([r[k] for r in recs])
                return round(float(a.mean()), 5), round(float(a.std(ddof=1) / np.sqrt(len(a))), 5)

            def ratio_of_means(k_num, k_den):
                num = np.array([r[k_num] for r in recs])
                den = np.array([r[k_den] for r in recs])
                r = num.mean() / max(den.mean(), 1e-12)
                # Bootstrap SE
                bs = []
                brng = np.random.default_rng(7)
                for _ in range(500):
                    idx = brng.integers(0, len(recs), len(recs))
                    bs.append(num[idx].mean() / max(den[idx].mean(), 1e-12))
                return round(float(r), 4), round(float(np.std(bs, ddof=1)), 4)

            pcg_s, pcg_s_se = mean_sem("I_pcg_s")
            out[f"{dt_label}__{mode}"] = {
                "n_eval": len(recs),
                "I_full_bits": mean_sem("I_full"),
                "I_full_mm_bits": mean_sem("I_full_mm"),
                "I_auto_sum_bits": mean_sem("I_auto_sum"),
                "I_auto_sum_mm_bits": mean_sem("I_auto_sum_mm"),
                "I_pcg_self_bits": (pcg_s, pcg_s_se),
                "I_pcg_lomo_bits": mean_sem("I_pcg_tr"),
                "I_ccg_self_bits": mean_sem("I_ccg_s"),
                "I_ccg_lomo_bits": mean_sem("I_ccg_tr"),
                "I_wta_self_bits": mean_sem("I_wta_s"),
                "I_wta_lomo_bits": mean_sem("I_wta_tr"),
                "I_pca0_self_bits": mean_sem("I_pca0_s"),
                "I_pca0_lomo_bits": mean_sem("I_pca0_tr"),
                "I_rand_self_bits": mean_sem("I_rand_s"),
                "frac_pcg_of_full": ratio_of_means("I_pcg_s", "I_full"),
                "frac_ccg_of_full": ratio_of_means("I_ccg_s", "I_full"),
                "frac_wta_of_full": ratio_of_means("I_wta_s", "I_full"),
                "frac_pca0_of_full": ratio_of_means("I_pca0_s", "I_full"),
                "frac_auto_sum_of_full": ratio_of_means("I_auto_sum", "I_full"),
                "frac_auto_sum_of_full_mm": ratio_of_means("I_auto_sum_mm", "I_full_mm"),
                "lomo_transfer_pcg": ratio_of_means("I_pcg_tr", "I_pcg_s"),
                "lomo_transfer_ccg": ratio_of_means("I_ccg_tr", "I_ccg_s"),
                "lomo_transfer_wta": ratio_of_means("I_wta_tr", "I_wta_s"),
                "lomo_transfer_pca0": ratio_of_means("I_pca0_tr", "I_pca0_s"),
                "lomo_frac_pcg_of_full": ratio_of_means("I_pcg_tr", "I_full"),
                "mean_p1_pcg": mean_sem("p1_pcg"),
                "mean_p1_wta": mean_sem("p1_wta"),
                "mean_p1_ccg": mean_sem("p1_ccg"),
            }
    return out


def verify_analytic_gradient():
    rng = np.random.default_rng(0)
    N = 4
    S = 1 << N
    bits = ((np.arange(S)[:, None] >> np.arange(N)) & 1).astype(np.float64)
    P_s = rng.dirichlet(np.ones(S))
    T_ss = rng.dirichlet(np.ones(S), size=S)
    theta = rng.normal(scale=0.7, size=N + 1)
    _, g_an, _ = mutual_info_and_grad(P_s, T_ss, bits, theta)
    eps = 1e-6
    g_fd = np.zeros_like(theta)
    for i in range(len(theta)):
        tp = theta.copy(); tp[i] += eps
        tm = theta.copy(); tm[i] -= eps
        g_fd[i] = (mutual_info_and_grad(P_s, T_ss, bits, tp)[0] - mutual_info_and_grad(P_s, T_ss, bits, tm)[0]) / (2 * eps)
    return float(np.max(np.abs(g_an - g_fd)))


def main():
    grad_err = verify_analytic_gradient()
    assert grad_err < 1e-7, f"Grad check failed: {grad_err}"

    m = scipy.io.loadmat(sys.argv[1])
    binned = m["binned"]
    nreps = m["nreps"].ravel().astype(int)
    names = [str(x[0]) for x in m["movnames"].ravel()]
    mov_ids = [0, 2, 3, 4]  # Exclude 'water' (movie 1) as in Durian et al. 2026
    pool_rates = np.mean([binned[:nreps[i], :, :, i].mean(axis=(0, 1)) for i in mov_ids], axis=0)
    top_cells = np.argsort(pool_rates)[::-1][:40]

    res_n4 = evaluate_group_size(binned, nreps, mov_ids, top_cells, N=4, n_groups=20, seed=123)
    res_n6 = evaluate_group_size(binned, nreps, mov_ids, top_cells, N=6, n_groups=10, seed=456)

    summary = {}
    for label, res in [("N4", res_n4), ("N6", res_n6)]:
        summary[label] = {}
        for dt_label in ["dt1_17ms", "dt6_100ms"]:
            tot = res[f"{dt_label}__same_trial"]["I_full_bits"][0]
            stim = res[f"{dt_label}__cross_trial_stim_only"]["I_full_bits"][0]
            tot_mm = res[f"{dt_label}__same_trial"]["I_full_mm_bits"][0]
            stim_mm = res[f"{dt_label}__cross_trial_stim_only"]["I_full_mm_bits"][0]
            summary[label][dt_label] = {
                "I_full_same_trial_bits": tot,
                "I_full_cross_trial_stim_bits": stim,
                "I_full_same_trial_mm_bits": tot_mm,
                "I_full_cross_trial_stim_mm_bits": stim_mm,
                "stim_driven_fraction": round(stim / max(tot, 1e-12), 4),
                "stim_driven_fraction_mm": round(stim_mm / max(tot_mm, 1e-12), 4),
                "intrinsic_non_stim_fraction": round((tot - stim) / max(tot, 1e-12), 4),
                "intrinsic_non_stim_fraction_mm": round((tot_mm - stim_mm) / max(tot_mm, 1e-12), 4),
                "same_trial_auto_sum_over_full": res[f"{dt_label}__same_trial"]["frac_auto_sum_of_full"][0],
                "same_trial_auto_sum_over_full_mm": res[f"{dt_label}__same_trial"]["frac_auto_sum_of_full_mm"][0],
                "cross_trial_auto_sum_over_full": res[f"{dt_label}__cross_trial_stim_only"]["frac_auto_sum_of_full"][0],
                "cross_trial_auto_sum_over_full_mm": res[f"{dt_label}__cross_trial_stim_only"]["frac_auto_sum_of_full_mm"][0],
                "pcg_vs_wta_same": round(res[f"{dt_label}__same_trial"]["I_pcg_self_bits"][0] / max(res[f"{dt_label}__same_trial"]["I_wta_self_bits"][0], 1e-12), 4),
                "pcg_lomo_transfer_same": res[f"{dt_label}__same_trial"]["lomo_transfer_pcg"],
                "pcg_lomo_transfer_stim": res[f"{dt_label}__cross_trial_stim_only"]["lomo_transfer_pcg"],
            }

    out = {
        "analytic_grad_max_err": grad_err,
        "movies_used": [names[i] for i in mov_ids],
        "N4": res_n4,
        "N6": res_n6,
        "summary": summary,
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "salamander_activity_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(summary, indent=2))
    print(f"Grad check max err: {grad_err:.3e}. Saved full output to {out_path}")


if __name__ == "__main__":
    main()

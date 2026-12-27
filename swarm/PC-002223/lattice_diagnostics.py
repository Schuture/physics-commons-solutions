"""Reconstruct the lattice cutoff test from individual launch records.

The archive contains two arrays per parameter setting. A path row stores
(launch, c, a) in time order. Reference rows store (launch, c, sum(stride),
sum(stride * a)) from all observations used by the original C++ estimator.
The legacy shell histograms keep a < 300. The legacy loop uses all a, but
the reference mean is initialized to zero above c_B.
"""
import math
import numpy as np


def fit_hc1(X, y):
    """OLS with one row per configuration. Does not model serial dependence."""
    n, k = X.shape
    b, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    if rank != k or n <= k:
        raise ValueError("regression design must have full column rank with n > k")
    r = y - X @ b
    left = np.linalg.solve(X.T @ X, X.T)
    se = np.sqrt(n / (n - k) * np.sum((left * r) ** 2, axis=1))
    return b, se


def fit_binomial_logit_hc1(X, to_b, trials):
    """Binomial logistic MLE via IRLS with configuration-level HC1 sandwich SE."""
    n, k = X.shape
    b = np.zeros(k, dtype=float)
    for _ in range(50):
        eta = np.clip(X @ b, -30.0, 30.0)
        p = 1.0 / (1.0 + np.exp(-eta))
        w = trials * p * (1.0 - p)
        H = X.T @ (w[:, None] * X)
        grad = X.T @ (to_b - trials * p)
        step = np.linalg.solve(H, grad)
        b = b + step
        if float(np.max(np.abs(step))) < 1e-12:
            break
    else:
        raise RuntimeError("binomial logistic IRLS did not converge")
    eta = np.clip(X @ b, -30.0, 30.0)
    p = 1.0 / (1.0 + np.exp(-eta))
    w = trials * p * (1.0 - p)
    H_inv = np.linalg.inv(X.T @ (w[:, None] * X))
    score = (to_b - trials * p)[:, None] * X
    V = (n / (n - k)) * (H_inv @ (score.T @ score) @ H_inv)
    se = np.sqrt(np.diag(V))
    dispersion = float(np.sum((to_b - trials * p) ** 2 / np.maximum(w, 1e-12)) / (n - k))
    return b, se, dispersion


def contrast(fits, coefficient):
    """Difference of fitted slopes, using the independent-fit approximation."""
    low = fits["R0_nonwetting"]
    high = fits["R1_wet_fast_rot"]
    d = high[coefficient] - low[coefficient]
    se0, se1 = low[coefficient + "_se"], high[coefficient + "_se"]
    se = math.hypot(se0, se1)
    return {"R1_minus_R0": d, "se_if_independent": se,
            "z_if_independent": d / se,
            "minimum_se_given_marginal_errors": abs(se0 - se1),
            "normal_95_if_independent": [d - 1.96 * se, d + 1.96 * se]}


def flags(row):
    """Only the two numerical comparisons in the submitted table."""
    return {"shell_gt_0.5": row["mean_da_tpe"] > 0.5,
            "abs_loop_gt_0.5": abs(row["L_dyn"]) > 0.5}


def path_diagnostics(meta, reference, paths, seed=2223, n_boot=4000):
    n, B = int(meta["n_paths"]), int(meta["cB"])
    # The original loop used successful launches from the first 40 IDs.
    split = 40
    if not (n > split and 0 < B < 80):
        raise ValueError("expected the production design")
    data = reference.reshape(n, B + 1, 4)
    np.testing.assert_equal(data[:, :, 0], np.tile(np.arange(n)[:, None], (1, B + 1)))
    np.testing.assert_equal(data[:, :, 1], np.tile(np.arange(B + 1), (n, 1)))
    ref_w, ref_sum = data[:, :, 2], data[:, :, 3]
    ip, c, a = paths.T
    last = np.r_[ip[1:] != ip[:-1], True]
    if np.any(c[last] < B) or np.any(c[~last] >= B):
        raise ValueError("path endpoint does not agree with product definition")
    success = np.bincount(ip[last], minlength=n)
    if success.max() != 1 or success.sum() != int(meta["n_done"]):
        raise ValueError("completion count mismatch")

    # Counts and sums for the original shell proxy (including departure frame).
    use = (c < B) & (a < 300)
    tp_count = np.zeros((n, B))
    tp_sum = np.zeros((n, B))
    np.add.at(tp_count, (ip[use], c[use]), 1)
    np.add.at(tp_sum, (ip[use], c[use]), a[use])

    # For a path p, the midpoint sum is offset[p] - sum_c coef[p,c]*ref_mean[c].
    # This allows recomputing the reference within each bootstrap sample.
    i = np.flatnonzero((~last[:-1]) & (c[:-1] < 80) & (c[1:] < 80))
    half_step = (c[i + 1] - c[i]) / (2.0 * B)
    offset = np.bincount(ip[i], weights=half_step * (a[i] + a[i + 1]), minlength=n)
    coef = np.zeros((n, B + 1))
    for j in (i, i + 1):
        keep = c[j] <= B
        np.add.at(coef, (ip[j[keep]], c[j[keep]]), half_step[keep])

    # Resample whole launches within the two original index groups. This
    # preserves censoring in the resampled records as well as the overlap
    # of the reference with the paths. Row zero is the actual estimate.
    rng = np.random.default_rng(seed)
    counts = np.column_stack([rng.multinomial(m, np.ones(m) / m, size=n_boot)
                              for m in (split, n - split)])
    W = np.vstack((np.ones(n), counts))
    weights = W @ ref_w
    if np.any(weights <= 0):
        raise ValueError("unpopulated reference slice in resampling")
    ref_mean = (W @ ref_sum) / weights
    freq = W @ tp_count
    excess = ((W @ tp_sum) - freq * ref_mean[:, :B]).sum(axis=1) / freq.sum(axis=1)

    def loop(k):
        w = W[:, :k]
        return (w @ offset[:k] - ((w @ coef[:k]) * ref_mean).sum(axis=1)) / (w @ success[:k])

    original_loop = loop(split)
    full_loop = loop(n)
    np.testing.assert_allclose([excess[0], original_loop[0]],
                               [meta["mean_da_tpe"], meta["L_dyn"]], rtol=6e-6)
    n_loop = int(success[:split].sum())
    if "n_loop" in meta and n_loop != int(meta["n_loop"]):
        raise ValueError("loop sample size mismatch")

    # Endpoint check at the original denominator. Drop only the final
    # jump if it passes beyond B, where the reference was set to zero.
    edges = (ip[i] < split) & (c[i] <= B) & (c[i + 1] <= B)
    left = i[edges]
    midterm = (a[left] + a[left+1] - ref_mean[0, c[left]] - ref_mean[0, c[left+1]])
    without_overshoot = float(np.dot(midterm, half_step[edges]) / n_loop)

    def summary(samples):
        return {"estimate": float(samples[0]),
                "bootstrap_se": float(np.std(samples[1:], ddof=1)),
                "bootstrap_percentile_95": np.quantile(samples[1:], [0.025, 0.975]).tolist()}

    return {"bootstrap_replicates": n_boot, "seed": seed, "n_loop": n_loop,
            "n_path_frames_c_lt_B": int(np.sum(c < B)),
            "n_path_frames_dropped_a_ge_300": int(np.sum((a >= 300) & (c < B))),
            "n_loop_overshooting_B": int(np.sum(last & (ip < split) & (c > B))),
            "mean_da_tpe": summary(excess), "L_dyn": summary(original_loop),
            "L_dyn_all_successes": summary(full_loop),
            "L_dyn_without_overshoot_jumps": without_overshoot, **flags(meta)}


def sensitivity(rows):
    vals = [flags(row) for row in rows]
    return {"n_settings": len(vals),
            "shell_gt_0.5": sum(v["shell_gt_0.5"] for v in vals),
            "abs_loop_gt_0.5": sum(v["abs_loop_gt_0.5"] for v in vals),
            "both": sum(all(v.values()) for v in vals)}


def cutoff_audit(lat, fits, archive):
    results = {}
    with np.load(archive, allow_pickle=False) as raw:
        for name, record in lat["production_4regimes"].items():
            results[name] = path_diagnostics(record["meta"], raw[name + "_reference"],
                                             raw[name + "_paths"])
    return {
        "description": "The original cutoffs fail to separate the intended settings.",
        "slope_contrast": contrast(fits, "ols_dq_da"),
        "slope_contrast_categorical_c": contrast(fits, "categorical_c_dq_da"),
        "slope_contrast_logit": contrast(fits, "logit_dq_da"),
        "slope_contrast_overlap_a_le_25": contrast(fits, "overlap_a_le_25_dq_da"),
        "production": results,
        "size": {name: sensitivity(rows) for name, rows in lat["finite_size_scaling"].items()},
        "neighbor_cutoffs": {
            name: sensitivity([pair[name] for pair in lat["op_sensitivity"].values()])
            for name in ("R0", "R1")},
    }

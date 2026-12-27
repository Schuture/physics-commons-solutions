#!/usr/bin/env python3
"""Independent numerical checks for PC-002223. Run with the archived data.

Uses neither the lattice analysis functions nor the CTMC generator. Rebuilds
finite-chain conductances in symmetric form, replays the historical rule,
and computes lattice statistics directly from the saved path and shot files.
"""
import json
import math
import os
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy import sparse
from scipy.linalg import eigvalsh_tridiagonal
from scipy.sparse.linalg import splu


def recompute_chain(p, boundary, full_slice, dc=1.0, b_bare_only=False):
    """Assemble a symmetric conductance Laplacian directly, without rate matrices."""
    nc = int(round(p["c_max"] / dc)) + 1
    na = int(round(p["a_max"] / dc)) + 1
    shape = (nc, na)
    ci, ai = np.indices(shape, dtype=float)
    c, a = ci * dc, ai * dc
    n = c + a
    if p.get("xi") is None:
        F = (-(p["mu_AS"] + p["mu_CA"]) * c
             + p["sig_CS"] * np.cbrt(36 * math.pi * c**2)
             + p.get("lam_a", 0.0) * a)
    else:
        # The supplied fitted lengths and tensions use units v0^(1/3) and kBT/v0^(2/3).
        R = np.cbrt(3 * n / (4 * math.pi))
        r = np.cbrt(3 * c / (4 * math.pi))
        spread = p["sig_CS"] - p["sig_AS"] - p["sig_CA"]
        F = -p["mu_AS"] * n - p["mu_CA"] * c + 4 * math.pi * (
            p["sig_AS"] * R**2 + p["sig_CA"] * r**2
            + (c > 0) * spread * R**2 * np.exp(-(R - r) / p["xi"])) + p.get("lam_a", 0.0) * a
    ids = np.arange(F.size).reshape(shape)
    F_shift = F - F.min()
    Z = np.exp(-F_shift).sum()
    pi = np.exp(-F_shift) / Z
    inv_dc2 = 1.0 / (dc * dc)
    cat_alpha = p.get("cat_alpha", 0.0)
    cat_a0 = p.get("cat_a0", 5.0)
    edges = []
    if p.get("D_a", 0) > 0:
        u, v = ids[:, :-1].ravel(), ids[:, 1:].ravel()
        n_mid = n.ravel()[u] + 0.5 * dc
        M = p["D_a"] * inv_dc2 * ((1.0 + n_mid)**(2 / 3) if p.get("size_scaled_D") else 1.0)
        edges.append((u, v, M * np.exp(-0.5 * (F_shift.ravel()[u] + F_shift.ravel()[v])) / Z, np.zeros_like(u)))
    if p.get("D_dir", 0) > 0:
        u, v = ids[:-1, :].ravel(), ids[1:, :].ravel()
        c_mid = c.ravel()[u] + 0.5 * dc
        au = a.ravel()[u]
        cat = (1.0 + cat_alpha * (au / (au + cat_a0))) if cat_alpha > 0 else 1.0
        M = p["D_dir"] * cat * inv_dc2 * ((1.0 + c_mid)**(2 / 3) if p.get("size_scaled_D") else 1.0)
        edges.append((u, v, M * np.exp(-0.5 * (F_shift.ravel()[u] + F_shift.ravel()[v])) / Z, np.ones_like(u)))
    if p.get("D_ord", 0) > 0:
        u, v = ids[:-1, 1:].ravel(), ids[1:, :-1].ravel()
        c_mid = c.ravel()[u] + 0.5 * dc
        a_mid = a.ravel()[u] - 0.5 * dc
        cat = (1.0 + cat_alpha * (a_mid / (a_mid + cat_a0))) if cat_alpha > 0 else 1.0
        M = p["D_ord"] * cat * inv_dc2 * ((1.0 + c_mid)**(2 / 3) if p.get("size_scaled_D") else 1.0)
        edges.append((u, v, M * np.exp(-0.5 * (F_shift.ravel()[u] + F_shift.ravel()[v])) / Z, np.full_like(u, 2)))
    u, v, w, kind = [np.concatenate(parts) for parts in zip(*edges)]
    T = sparse.csr_matrix((w, (u, v)), shape=(F.size, F.size))
    T = T + T.T
    total = np.asarray(T.sum(axis=1)).ravel()
    K = sparse.diags(total) - T
    i_B = int(round(boundary / dc))
    A = (ci.ravel() == 0) if full_slice else (ids.ravel() == 0)
    B = ((ci.ravel() >= i_B) & (ai.ravel() == 0)) if b_bare_only else (ci.ravel() >= i_B)
    I = ~(A | B)
    # Symmetric diagonal scaling for the very different time scales at 18 mol/kg.
    H = sparse.diags(1.0 / np.sqrt(total[I]))
    solver = splu((H @ K[I][:, I] @ H).tocsc(), permc_spec="MMD_AT_PLUS_A")
    def solve(b):
        return H @ solver.solve(H @ b)

    q = np.zeros(F.size)
    q[B] = 1
    q[I] = solve((T @ q)[I])
    raw_violation = max(0.0, -q.min(), q.max() - 1.0)
    q = np.clip(q, 0, 1)
    dq = q[v] - q[u]
    J = np.sum(w * dq**2)
    denom = np.dot(pi.ravel(), 1 - q)
    ic = ci.ravel().astype(int)
    steps = ic[v] - ic[u]
    C = np.bincount(ic[u], weights=w * steps)[:i_B]
    J1 = 1 / np.sum(1 / C)
    direct = (ai.ravel()[u] == 0) & (ai.ravel()[v] == 0) & (steps == 1)
    cbare = np.bincount(ic[u[direct]], weights=w[direct])[:i_B]
    E = (J1 / pi[0].sum()) * pi[0, 0] * np.sum(1 / cbare)
    # Exit-weighted moments obtained from the same conductance factorization.
    factors = pi.ravel()[I]
    entry = np.asarray(T[A][:, I].sum(axis=0)).ravel()
    v1 = solve(factors * q[I])
    v2 = solve(2 * factors * v1)
    v3 = solve(3 * factors * v2)
    success_flux = entry @ q[I]
    m1 = entry @ v1 / success_flux
    m2 = entry @ v2 / success_flux
    m3 = entry @ v3 / success_flux
    var_t = m2 - m1**2
    cv = np.sqrt(var_t) / m1
    skew = (m3 - 3 * m1 * m2 + 2 * m1**3) / (var_t ** 1.5)

    star = int(np.argmin(pi.sum(axis=1)[:i_B]))
    if star == 0:
        star = max(1, i_B // 2)
    eq = pi / pi.sum(axis=1, keepdims=True)
    eq_a = (eq * a).sum(axis=1)
    flag = ic[v] <= star
    residual = (a - eq_a[:, None]).ravel()
    integrand = steps * dc * w * dq * (residual[v] + residual[u]) / 2
    loop = integrand[flag].sum() / (J * star * dc)
    Q = q.reshape(shape)
    rho = pi * Q * (1 - Q)
    pre = rho[:star + 1]
    da = (pre * residual.reshape(shape)[:star + 1]).sum() / pre.sum()
    dc_g, ds_g = np.gradient(Q, dc)
    mag = np.hypot(dc_g, ds_g)
    use = (Q >= 0.05) & (Q <= 0.95) & (mag > 1e-14)
    use[[0, -1], :] = False
    use[:, -1] = False
    eta = np.sum(rho[use] * abs(ds_g[use])) / np.sum(rho[use] * mag[use]) if np.any(use) else 0.0
    reactive = rho / np.maximum(rho.sum(axis=1, keepdims=True), 1e-300)
    keep = (reactive > 1e-30) & (eq > 1e-30)
    kl = np.sum(rho[keep] * np.log(reactive[keep] / eq[keep])) / rho.sum()
    cdf_star = np.cumsum(eq[star])
    j10 = int(np.searchsorted(cdf_star, 0.10))
    j90 = int(np.searchsorted(cdf_star, 0.90))
    G_q_eq = float(Q[star, j90] - Q[star, j10])
    star_cut = (ic[u] < star) & (ic[v] >= star)
    f_int = float(np.sum((w * dq)[star_cut & (kind == 2)]))
    f_dir = float(np.sum((w * dq)[star_cut & (kind == 1)]))
    r_seq = f_int / (f_int + f_dir) if (f_int + f_dir) > 0 else 0.0
    c_ts = float(np.sum(rho * c) / rho.sum())
    a_ts = float(np.sum(rho * a) / rho.sum())
    f_min_c = F.min(axis=1)
    f_eff = f_min_c - np.log(np.exp(-(F - f_min_c[:, None])).sum(axis=1))
    f_eff = f_eff - f_eff[0]
    f_bare = F[:, 0] - F[0, 0]
    rho_c = rho.sum(axis=1)
    a_tpe_c = np.where(rho_c > 0, (rho * a).sum(axis=1) / np.maximum(rho_c, 1e-300), eq_a)
    return dict(A=J/J1, k_AB=J/denom, L_dyn=loop, eta_q=eta, E_th=E, da_TPE=da,
                mean_kl_tpe=kl, tpt_cv=cv, tpt_mean=m1, tpt_skew=skew, G_q_eq=G_q_eq, R_seq=r_seq,
                c_TS=c_ts, a_TS=a_ts,
                curves=dict(F_eff=f_eff[:i_B + 1], F_bare=f_bare[:i_B + 1],
                            a_eq=eq_a[:i_B + 1], a_tpe=a_tpe_c[:i_B + 1]),
                q_c0_a0=float(Q[0, 0]), q_c0_a10=float(Q[0, min(10, na - 1)]), q_c0_amax=float(Q[0, -1]),
                q_cstar_a0=float(Q[star, 0]), q_cstar_a10=float(Q[star, min(10, na - 1)]),
                q_cstar_amax=float(Q[star, -1]),
                F_rel=F - F[0, 0], Q_grid=Q,
                q_outside=raw_violation,
                input_flux_relative_error=abs(success_flux / J - 1),
                p_edge_amax=eq[star, -1])

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def close(x, y, rtol=1e-9, atol=1e-12):
    np.testing.assert_allclose(x, y, rtol=rtol, atol=atol, equal_nan=False)


def shooting_check(name, r):
    records = np.genfromtxt(DATA / f"committor_{name}.csv", delimiter=",", names=True)
    require(len(records) == r["n_cfg"] == 48, "number of configurations")
    require(np.all(records["undec"] == 0), "unresolved shots")
    close(records["toA"] + records["toB"], 80)
    c, a = records["c0"], records["a0"]
    pairs = np.unique(np.column_stack((c, a)), axis=0)
    require(len(pairs) == r["distinct_c0_a0_pairs"], "distinct shooting coordinates")
    close([c.min(), c.max()], r["c0_range"])
    close([a.min(), a.max()], r["a0_range"])
    require(np.all((c > 0) & (c < 25)), "starting configuration already in a boundary set")
    q = records["toB"] / 80
    close(q, records["q_hat"])
    # Partial out the core controls with a projection. The HC1 variance
    # of the remaining coefficient is n/(n-k) * sum(r_a^2 e^2) / sum(r_a^2)^2.
    answer = []
    for key, z in [("ols", np.column_stack((np.ones_like(c), c))),
                   ("categorical_c", (c[:, None] == np.unique(c)).astype(float))]:
        project = np.eye(len(q)) - z @ np.linalg.pinv(z)
        ar = project @ a
        qr = project @ q
        b = (ar @ qr) / (ar @ ar)
        residual = qr - ar * b
        se = (np.linalg.norm(ar * residual) / (ar @ ar)
              * math.sqrt(len(q) / (len(q) - z.shape[1] - 1)))
        close([b, se], [r[key + "_dq_da"], r[key + "_dq_da_se"]])
        answer.append((b, se))
    # Independent check of binomial logistic regression (IRLS), window lag-1 residual
    # autocorrelations, and overlap a0 <= 25.
    X = np.column_stack((np.ones_like(c), c, a))
    b_ols = np.linalg.lstsq(X, q, rcond=None)[0]
    res_ols = q - X @ b_ols
    a_tgt = records["a_tgt"].astype(int)
    ac1_chk = {}
    for tgt in np.unique(a_tgt):
        rw = res_ols[a_tgt == tgt]
        if len(rw) > 2 and np.std(rw[:-1]) > 0 and np.std(rw[1:]) > 0:
            ac1_chk[str(int(tgt))] = float(np.corrcoef(rw[:-1], rw[1:])[0, 1])
    require(set(ac1_chk) == set(r["window_lag1_residual_autocorr"]), "lag-1 autocorr window keys")
    for k_ac, v_ac in ac1_chk.items():
        close(v_ac, r["window_lag1_residual_autocorr"][k_ac])
    trials = records["toA"] + records["toB"]
    to_b = records["toB"]
    bl = np.zeros(3)
    for _ in range(50):
        p = 1.0 / (1.0 + np.exp(-np.clip(X @ bl, -30.0, 30.0)))
        w = trials * p * (1.0 - p)
        step = np.linalg.solve(X.T @ (w[:, None] * X), X.T @ (to_b - trials * p))
        bl += step
        if np.max(np.abs(step)) < 1e-12:
            break
    p = 1.0 / (1.0 + np.exp(-np.clip(X @ bl, -30.0, 30.0)))
    w = trials * p * (1.0 - p)
    Hinv = np.linalg.inv(X.T @ (w[:, None] * X))
    sc = (to_b - trials * p)[:, None] * X
    se_l = np.sqrt(np.diag((len(q) / (len(q) - 3)) * Hinv @ (sc.T @ sc) @ Hinv))
    disp = float(np.sum((to_b - trials * p)**2 / np.maximum(w, 1e-12)) / (len(q) - 3))
    close([bl[2], se_l[2], disp],
          [r["logit_dq_da"], r["logit_dq_da_se"], r["logit_pearson_dispersion"]])
    answer.append((float(bl[2]), float(se_l[2])))
    ov = a <= 25
    require(int(ov.sum()) == r["overlap_a_le_25_n"], "overlap count")
    if "overlap_a_le_25_dq_da" in r:
        Xo = X[ov]
        bo = np.linalg.lstsq(Xo, q[ov], rcond=None)[0]
        ro = q[ov] - Xo @ bo
        lo_m = np.linalg.solve(Xo.T @ Xo, Xo.T)
        seo = np.sqrt(len(ro) / (len(ro) - 3) * np.sum((lo_m * ro)**2, axis=1))
        close([bo[2], seo[2]], [r["overlap_a_le_25_dq_da"], r["overlap_a_le_25_dq_da_se"]])
        answer.append((float(bo[2]), float(seo[2])))
    else:
        answer.append((float("nan"), float("nan")))
    return answer, pairs


def check_lattice(lat, analysis, summary):
    require("bulk_note" not in lat, "uncomputed bulk metadata")
    audit = analysis["cutoff_audit"]
    settings = ["R0_nonwetting", "R1_wet_fast_rot", "R2_wet_slow_rot", "R3_ripening"]
    slopes, coordinates = [], []
    with np.load(DATA / "lattice_paths.npz") as raw:
        for index, name in enumerate(settings):
            table = lat["production_4regimes"][name]
            meta = table["meta"]
            path_info = audit["production"][name]
            ref = raw[name + "_reference"]
            p, c, a = raw[name + "_paths"].T
            B = int(meta["cB"])
            ref_sum = np.bincount(ref[:, 1], weights=ref[:, 3], minlength=80)
            ref_w = np.bincount(ref[:, 1], weights=ref[:, 2], minlength=80)
            eq = ref_sum / np.maximum(ref_w, 1)
            # Direct frame average, independent of the grouped calculation.
            take = (a < 300) & (c < B)
            excess = np.mean(a[take] - eq[c[take]])
            close(excess, path_info["mean_da_tpe"]["estimate"])
            close(excess, meta["mean_da_tpe"], rtol=6e-6)
            require(int(((c < B) & ~take).sum()) == path_info["n_path_frames_dropped_a_ge_300"],
                    "frame truncation count")
            kl_sum = 0.0
            for row in table["profile"]:
                j = row["c"]
                close(eq[j], row["eq_a"], rtol=6e-6)
                close(ref_w[j], row["eq_w"])
                frame = (c == j) & (a < 300)
                close(frame.sum(), row["tpe_n"])
                if frame.any():
                    close(a[frame].mean(), row["tpe_a"], rtol=6e-6)
                if j < B:
                    kl_sum += row["tpe_n"] * row["kl_c"]
            # The per-slice KL values are summary statistics in the C++ output.
            # Reconstruct their weighting, allowing six-digit serialization.
            close(kl_sum / take.sum(), meta["mean_kl_tpe"], rtol=1e-5)

            require(c.max() < 80, "loop endpoint outside reporting array")
            starts = np.r_[0, np.flatnonzero(np.diff(p)) + 1]
            ends = np.r_[starts[1:], len(c)]
            require(np.array_equal(starts, np.flatnonzero(c == 0)), "final exits from reactant")
            require(np.array_equal(ends - 1, np.flatnonzero(c >= B)), "first hits of product")
            integrals, pruned = [], []
            for lo, hi in zip(starts, ends):
                centered = a[lo:hi] - eq[c[lo:hi]]
                avg = (centered[1:] + centered[:-1]) / 2
                contributions = np.diff(c[lo:hi]) * avg / B
                integrals.append(contributions.sum())
                pruned.append(contributions[c[lo+1:hi] <= B].sum())
            first = p[starts] < 40
            loop = np.mean(np.asarray(integrals)[first])
            require(first.sum() == path_info["n_loop"], "loop denominator")
            require(len(starts) == meta["n_done"], "path count")
            close(loop, meta["L_dyn"], rtol=6e-6)
            close(loop, path_info["L_dyn"]["estimate"])
            close(np.mean(integrals), path_info["L_dyn_all_successes"]["estimate"])
            close(np.mean(np.asarray(pruned)[first]), path_info["L_dyn_without_overshoot_jumps"])
            close(meta["n_loop"], path_info["n_loop"])
            close(round(np.mean(integrals), 2), summary["loop_all_successes_in_setting_order"][index])
            if index == 0:
                reported = summary["R0_bootstrap_percentile_95"]
                close([round(v, 2) for v in path_info["mean_da_tpe"]["bootstrap_percentile_95"]],
                      reported["shell_excess"])
                close([round(v, 2) for v in path_info["L_dyn"]["bootstrap_percentile_95"]],
                      reported["loop_area"])
                # Verify R0 slice and loop-jump decomposition (§6.2).
                take_pos = (a < 300) & (c > 0) & (c < B)
                close(float(np.mean(a[take_pos] - eq[c[take_pos]])), 0.9075, rtol=1e-3)
                first_steps, interiors, overshoots = [], [], []
                for lo, hi in zip(starts[first], ends[first]):
                    cc_s, aa_s = c[lo:hi], a[lo:hi]
                    cent_s = aa_s - eq[cc_s]
                    terms = np.diff(cc_s) * 0.5 * (cent_s[1:] + cent_s[:-1]) / B
                    first_steps.append(terms[0])
                    ov_m = cc_s[1:] > B
                    overshoots.append(terms[ov_m].sum())
                    mid_m = np.ones(len(terms), dtype=bool)
                    mid_m[0] = False
                    mid_m[ov_m] = False
                    interiors.append(terms[mid_m].sum())
                close([np.mean(first_steps), np.mean(interiors), np.mean(overshoots)],
                      [0.2701, 1.2348, 0.3184], rtol=2e-3)
                close(np.mean(first_steps) + np.mean(interiors) + np.mean(overshoots), loop)
                # Verify R0 median per-path loop and reactive-frame share in stopped-path eq (§6.2).
                int_arr = np.asarray(integrals)
                close(float(np.median(int_arr)), 1.91, rtol=1e-2)
                close(float(np.mean(int_arr > 0.5)), 60 / 84, rtol=1e-6)
                tpe_w = np.bincount(c[take_pos], minlength=B) * (4096 // 16)
                close([tpe_w[10] / ref_w[10], tpe_w[24] / ref_w[24]], [0.238, 0.970], rtol=5e-3)
                nr_w = ref_w[1:B] - tpe_w[1:B]
                tpe_sum = np.bincount(c[take_pos], weights=a[take_pos], minlength=B) * (4096 // 16)
                eq_nr = np.r_[eq[0], (ref_sum[1:B] - tpe_sum[1:B]) / nr_w]
                close(float(np.mean(a[take_pos] - eq_nr[c[take_pos]])), 1.492, rtol=1e-3)
            require(excess > 0.5 and loop > 0.5, "one of the cutoff comparisons changed")
            close(round(excess, 2), summary["shell_excess_in_setting_order"][index])
            close(round(loop, 2), summary["loop_area_in_setting_order"][index])
            fit, pairs = shooting_check(name, analysis["committor_controlled"][name])
            slopes.append(fit)
            coordinates.append(pairs)
            print(f"  {name:18s} excess={excess:8.5f} loop={loop:8.5f} "
                  f"all={np.mean(integrals):8.5f}  b_a={slopes[-1][0][0]:.7f}")

    matched = [row for row in coordinates[0] if np.any(np.all(row == coordinates[1], axis=1))]
    close(matched, audit["R0_R1_shared_c0_a0_pairs"])
    require(summary["observed_pairs_R0_R1"] ==
            {"R0": len(coordinates[0]), "R1": len(coordinates[1]), "shared": len(matched)},
            "shooting coordinate counts in result.json")
    print(f"  R0 and R1 share {len(matched)} distinct shooting coordinates "
          f"out of {len(coordinates[0])} and {len(coordinates[1])}.")
    for j, key in enumerate(("slope_contrast", "slope_contrast_categorical_c",
                             "slope_contrast_logit", "slope_contrast_overlap_a_le_25")):
        d = slopes[1][j][0] - slopes[0][j][0]
        se = math.hypot(slopes[0][j][1], slopes[1][j][1])
        close([d, se, d/se], [audit[key][col] for col in
                             ("R1_minus_R0", "se_if_independent", "z_if_independent")])
        close([d - 1.96 * se, d + 1.96 * se], audit[key]["normal_95_if_independent"])
        close(abs(slopes[0][j][1] - slopes[1][j][1]), audit[key]["minimum_se_given_marginal_errors"])
        if j == 0:
            close([round(d, 6), round(se, 6), round(d / se, 2)],
                  [summary["slope_R1_minus_R0"],
                   summary["slope_difference_se_if_independent"],
                   summary["slope_R1_minus_R0_z_if_independent"]])
        print(f"  {key}: difference={d:.7f}, working SE={se:.7f}, ratio={d/se:.3f}")
    sizes = lat["finite_size_scaling"][settings[0]]
    checks = [x["R0"] for x in lat["op_sensitivity"].values()]
    sizes1 = lat["finite_size_scaling"][settings[1]]
    checks1 = [x["R1"] for x in lat["op_sensitivity"].values()]
    summaries = [x for rows in lat["finite_size_scaling"].values() for x in rows]
    summaries.extend(x for pair in lat["op_sensitivity"].values() for x in pair.values())
    summaries.extend(x for rows in lat["supersaturation_sweep"].values() for x in rows)
    for x in summaries:
        # The first-40 rule includes every success in the shorter runs.
        # Every saved success has at least a preceding and a product frame.
        require(x["n_loop"] <= min(40, x["n_done"]), "sensitivity loop count")
        if x["n_paths"] <= 40:
            require(x["n_loop"] == x["n_done"], "sample of all successful launches")
    for group, expected in [(sizes, (4, 4)), (checks, (3, 5)), (sizes1, (4, 4)), (checks1, (5, 5))]:
        counts = sum(r["mean_da_tpe"] > 0.5 for r in group), sum(abs(r["L_dyn"]) > 0.5 for r in group)
        require(counts == expected, "size or neighbor sensitivity comparison")
    # Also verify committor_shooting bin summaries, matched_c7_10, and ss_slopes.
    for name in settings:
        rec_csv = np.genfromtxt(DATA / f"committor_{name}.csv", delimiter=",", names=True)
        q_csv = rec_csv["toB"] / (rec_csv["toA"] + rec_csv["toB"])
        bins = lat["committor_shooting"][name]["bins"]
        for b in bins:
            m = rec_csv["a_tgt"] == b["a_tgt"]
            qm = rec_csv["toB"][m].sum() / (rec_csv["toA"][m].sum() + rec_csv["toB"][m].sum())
            close([b["c0_mean"], b["a0_mean"], b["q_mean"]],
                  [rec_csv["c0"][m].mean(), rec_csv["a0"][m].mean(), qm])
        close(lat["committor_shooting"][name]["G_q"], bins[-1]["q_mean"] - bins[0]["q_mean"])
        sel = (rec_csv["c0"] >= 7) & (rec_csv["c0"] <= 10)
        med = np.median(rec_csv["a0"][sel])
        mc = analysis["committor_controlled"][name]["matched_c7_10"]
        close(mc["delta_q"], q_csv[sel & (rec_csv["a0"] > med)].mean() - q_csv[sel & (rec_csv["a0"] <= med)].mean())
    for key in ("R0", "R1"):
        srows = lat["supersaturation_sweep"][key]
        mu = np.array([r["mu"] for r in srows])
        logs = np.log([r["J_rate"] for r in srows])
        cnts = np.array([r["n_done"] for r in srows])
        use = cnts >= 10
        x, y, w = mu[use], logs[use], cnts[use]
        dx, dy = x - np.average(x, weights=w), y - np.average(y, weights=w)
        den = np.sum(w * dx**2)
        sl = analysis["ss_slopes"][key]
        close([sl["slope_n10"], sl["slope_n10_se"], sl["slope_all"]],
              [np.sum(w * dx * dy) / den, 1.0 / math.sqrt(den), np.polyfit(mu, logs, 1)[0]])


def compare_calculation(row, computed, *, stiff=False):
    # At m=18 very large rate ratios make the unscaled backward solves
    # more sensitive. Verify all four trigger inequalities independently.
    for name in ("A", "eta_q", "L_dyn", "mean_kl_tpe", "da_TPE", "k_AB",
                 "E_th", "R_seq", "p_edge_amax", "tpt_cv"):
        # Some rates and edge masses are much smaller than 1e-9. A fixed
        # absolute tolerance would make those comparisons uninformative.
        close(row[name], computed[name], rtol=0.002 if stiff else 2e-6, atol=0.0)
    require(computed["q_outside"] < 1e-7, "unphysical committor")
    require(computed["input_flux_relative_error"] < 1e-7, "entrance flux check")
    return abs(row["A"] - computed["A"]), abs(row["L_dyn"] - computed["L_dyn"])


def check_nacl(me, summary):
    """Check both physical signs, the finite-grid profile and literal labels."""
    diffs = []
    kBT = 1.380649e-23 * 298.15
    v = 0.024e-27
    # Rebuild the dimensionless inputs from the two rows printed in §7.1.
    cases = [(15, 3.03, -0.63, 60.05, -3.2, 50.0, 0.079),
             (18, 5.90, 3.50, 98.40, 103.0, 167.0, 0.420)]
    for m, mu_cs, dmu, sig_cs, sigma, sig_ca, xi_nm in cases:
        d = me["nacl_mapping"][f"m{m}_molkg"]
        units = d["inputs"]
        close([units[k] for k in ("T_K", "v0_nm3_per_ion", "dmu_CS_kJ_mol_ion",
               "dmu_AS_kJ_mol_ion", "sig_CS_mJ_m2", "sig_AS_mJ_m2", "sig_CA_mJ_m2", "xi_nm")],
              [298.15, 0.024, mu_cs, dmu, sig_cs, sigma, sig_ca, xi_nm])
        params = d["params_matched"]
        length = np.cbrt(v)
        close([params[k] for k in ("sig_CS", "sig_AS", "sig_CA")],
              np.array([sig_cs, sigma, sig_ca]) * 0.001 * length**2 / kBT)
        close(params["xi"], xi_nm * 1e-9 / length)
        close([params["mu_AS"], params["mu_CA"]],
              np.array([dmu, mu_cs - dmu]) / (8.314462618e-3 * 298.15))
        require(params["size_scaled_D"] and d["A_set"] == "origin" and
                (params["c_max"], params["a_max"], d["c_B"]) == (55, 80, 48), "NaCl grid")
        u = dmu * 1e3 / 6.02214076e23 / kBT
        b = sigma * 1e-3 * (36 * math.pi * v**2)**(1/3) / kBT
        close([u, b, (2*b/(3*u))**3], [d["mu_AS"], d["c0_coefficient_b"], d["c0_stationary_a"]])
        require(d["bulk_amorphous_unstable"] == (m == 15), "driving-force sign")
        if m == 15:
            r = (3 * v * 33 / (4 * math.pi))**(1/3)
            xi = 0.079e-9
            threshold = xi / (1 - 2*xi/r) * (abs(u)*kBT/v + 2*sigma*1e-3/r)
            close(1e3 * threshold, d["S_crit_mJ_m2_at_Nstar"])
            close(60.05 - sigma - 50, d["spread_mJ_m2"])
        require(d["class"] == "R2_dynamic_2step", "matched original label")
        sens = d["mobility_sensitivity"]
        require(set(sens) == {"fast_shell", "matched", "slow_shell"}, "mobility scenarios")
        for key, da, direct in [("fast_shell", 10, 0.2), ("matched", 1, 0.2), ("slow_shell", 0.2, 0.05)]:
            close([sens[key][k] for k in ("D_a", "D_ord", "D_dir", "a_max")], [da, 1, direct, 80])
        require(all(row["class"] == d["class"] for row in sens.values()), "original mobility labels")
        close(sens["matched"]["A"], d["master_eq_matched"]["adiabaticity_A"])
        close(sens["matched"]["L_dyn"], d["master_eq_matched"]["L_dyn"])
        scan = d["matched_cutoff_scan"]
        require([row["a_max"] for row in scan] == [80, 120, 140, 160], "cutoff list")
        require(all(scan[0][k] == v for k, v in sens["matched"].items()), "matched grid values")
        labels = {key: row["class"][:2] for key, row in sens.items()}
        require(labels == summary["original_grid_labels"][f"m{m}_molkg"], "result.json labels")
        if m == 18:
            by_wall = {str(row["a_max"]): row["class"][:2] for row in scan}
            require(by_wall == summary["m18_matched_cutoff_labels"], "result.json cutoff labels")
        for row in list(sens.values()) + scan[1:]:
            amax = row["a_max"]
            p = dict(d["params_matched"], a_max=amax, D_a=row["D_a"],
                     D_ord=row["D_ord"], D_dir=row["D_dir"])
            corr = recompute_chain(p, d["c_B"], full_slice=False)
            diffs.append(compare_calculation(row, corr, stiff=(m == 18)))
            # On these profiles the original R3 check reduces to a single
            # peak followed by descent to the right endpoint (if any).
            a = np.arange(amax + 1)
            F0 = -u*a + b*a**(2/3)
            peak = int(F0.argmax())
            drop = F0.max() - F0[-1]
            if m == 18:
                require(np.all(np.diff(F0, n=2) < 0), "concavity of m=18 slice")
                require(peak == min(107, amax), "integer peak index")
            else:
                require(np.all(np.diff(F0, n=2) > 0) and F0.argmin() == 1, "m=15 small dip")
            if "c0_peak_to_end" in row:
                close(row["c0_peak_to_end"], drop)
                close(row["c0_grid_argmax"], peak)
            r3 = u > 0 and 2 <= peak <= amax-3 and F0[peak] >= 0.5 and drop >= 0.5
            candidate = row["legacy_basin_candidate"]
            require(row["R3_test"] == r3 and not row["has_amorphous_basin"],
                    "legacy versus interior test")
            if r3:
                require(candidate["at_wall"] and candidate["minimum"] == amax, "wall location")
                close(candidate["drop"], drop)
            else:
                require(candidate is None, "unexpected basin")
            fired = []
            if corr["A"] < .85:
                fired.append("A < 0.85")
            if corr["eta_q"] > .2:
                fired.append("eta_q > 0.20")
            if abs(corr["L_dyn"]) > .5:
                fired.append("abs(L_dyn) > 0.5")
            if corr["mean_kl_tpe"] > .15:
                fired.append("mean_kl_tpe > 0.15")
            require(row["R2_conditions_met"] == fired and fired, "R2 rule triggers")
            require(row["class"] == ("R3_ripening" if r3 else "R2_dynamic_2step"), "label replay")
        require(sens["fast_shell"]["R2_conditions_met"] == ["abs(L_dyn) > 0.5"], "fast trigger")
        sens_sl = d["mobility_sensitivity_slice"]
        require(set(sens_sl) == {"fast_shell", "matched", "slow_shell"}, "slice mobility scenarios")
        for key, row_sl in sens_sl.items():
            p = dict(d["params_matched"], D_a=row_sl["D_a"], D_ord=row_sl["D_ord"], D_dir=row_sl["D_dir"])
            corr_sl = recompute_chain(p, d["c_B"], full_slice=True)
            diffs.append(compare_calculation(row_sl, corr_sl, stiff=(m == 18)))
            require(row_sl["class"] == sens[key]["class"] == "R2_dynamic_2step", "slice NaCl label")
            require(row_sl["R2_conditions_met"] == sens[key]["R2_conditions_met"], "slice NaCl triggers")
        print(f"  {m} mol/kg: original fast/matched/slow R2/R2/R2 (same for A=slice), matched scan "
              + ", ".join(f"{r['a_max']} {r['class'][:2]}" for r in scan))
    worst_A, worst_loop = np.max(diffs, axis=0)
    print(f"  Independent solves: max absolute differences in A {worst_A:.3g}, loop {worst_loop:.3g}")


def check_product(example):
    """Independent one-dimensional solution and spectrum for the product control."""
    p = example["params_fast"]
    B = example["c_B"]
    require(example["A_set"] == "slice" and p["D_ord"] == 0 and p["xi"] is None,
            "product process and core-only start")
    c, a = np.arange(p["c_max"] + 1), np.arange(p["a_max"] + 1)
    Fc = -(p["mu_CA"] + p["mu_AS"]) * c + p["sig_CS"] * np.cbrt(36 * math.pi * c**2)
    Fa = p["lam_a"] * a
    pc, pa = np.exp(-Fc), np.exp(-Fa)
    pc /= pc.sum()
    pa /= pa.sum()
    resistance = 1 / (p["D_dir"] * np.sqrt(pc[:B] * pc[1:B+1]))
    J = 1 / resistance.sum()
    q = np.ones_like(pc)
    q[:B] = np.r_[0, J * np.cumsum(resistance)[:-1]]
    rate = J / (pc @ (1 - q))
    reactive = pc * q * (1 - q)
    mean_c = reactive @ c / reactive.sum()
    ratio = 1 + (pa @ a) / mean_c

    def spectrum(F, D):
        # For symmetric prefactors the equilibrium similarity transform
        # of -L has constant off-diagonals -D.
        step = np.diff(F) / 2
        diag = D * (np.r_[np.exp(-step), 0] + np.r_[0, np.exp(step)])
        return eigvalsh_tridiagonal(diag, -D * np.ones_like(step))

    core = spectrum(Fc, p["D_dir"])
    for key, D in [("fast_Da5", p["D_a"]), ("slow_Da002", 0.02)]:
        row = example[key]
        shell = spectrum(Fa, D)
        eigenvalues = np.sort(np.add.outer(core, shell).ravel())
        close([J, rate], [row["J_2D"], row["k_AB"]], atol=0)
        close([ratio, eigenvalues[2]/eigenvalues[1]], [row["n_over_c_TS"], row["eig_ratio"]])
        close([row["eta_q"], row["mean_da_tpe"], row["L_dyn"]], 0, rtol=0, atol=1e-10)
    close([example["fast_Da5"][m] for m in ("tpt_mean", "tpt_cv", "tpt_skew")],
          [example["slow_Da002"][m] for m in ("tpt_mean", "tpt_cv", "tpt_skew")], rtol=1e-9)
    print(f"  Product control: one-dimensional k={rate:.8g}, mean n / mean c={ratio:.4f}")


def check_separable_boundary(me):
    """Verify why A={c=0} is required for a core-only committor in a separable chain."""
    # Analytic 4-state check: c in {0,1}, a in {0,1}, F=0, rates r_c and r_a.
    for rc, ra in ((1.0, 1.0), (1.0, 0.01), (1.0, 100.0)):
        # Interior for A={(0,0)}, B={c=1} is the single state (0,1).
        q01 = rc / (rc + ra)
        L4 = np.array([
            [-(rc + ra), ra, rc, 0.0],
            [ra, -(rc + ra), 0.0, rc],
            [rc, 0.0, -(rc + ra), ra],
            [0.0, rc, ra, -(rc + ra)],
        ])
        q_num = -L4[1, 3] / L4[1, 1]
        close(q_num, q01)
    # Full separable grid R0a_fake_2step_separable: slice A={c=0} vs origin A={(0,0)}.
    sb = me["separable_boundary_check"]
    base = sb["params_base"]
    c_B = sb["c_B"]
    k_ref = sb["slice"][0]["k_AB"]
    for name in ("slice", "origin"):
        for row in sb[name]:
            p = dict(base, D_a=row["D_a"])
            corr = recompute_chain(p, c_B, full_slice=(name == "slice"))
            for key in ("A", "k_AB", "E_th", "tpt_cv", "p_edge_amax"):
                close(row[key], corr[key], rtol=2e-6, atol=0.0)
            for key in ("eta_q", "L_dyn", "da_TPE", "mean_kl_tpe", "G_q_eq",
                        "q_c0_a0", "q_c0_a10", "q_c0_amax",
                        "q_cstar_a0", "q_cstar_a10", "q_cstar_amax"):
                close(row[key], corr[key], rtol=2e-6, atol=1e-10)
            close(row["k_AB"], k_ref, rtol=1e-9, atol=0.0)
            if name == "slice":
                close(row["A"], 1.0)
                close([row["tpt_mean"], row["tpt_cv"]],
                      [sb["slice"][0]["tpt_mean"], sb["slice"][0]["tpt_cv"]], rtol=1e-9)
                close([row["eta_q"], row["G_q_eq"], row["da_TPE"], row["L_dyn"],
                       row["q_c0_a10"], row["q_c0_amax"]], 0.0, rtol=0, atol=1e-10)
                close([row["q_cstar_a10"], row["q_cstar_amax"]], row["q_cstar_a0"], rtol=0, atol=1e-10)
    slow_orig = sb["origin"][-1]
    require(slow_orig["D_a"] == 1e-4 and slow_orig["q_c0_a10"] > 0.5
            and slow_orig["q_cstar_amax"] - slow_orig["q_cstar_a0"] > 0.5
            and slow_orig["eta_q"] > 0.99 and slow_orig["A"] < 0.60,
            "singleton reactant must break core-only committor on separable grid")
    flat = sb["matched_mobility_barrierless"]
    for name in ("slice", "origin"):
        row = flat[name]
        corr = recompute_chain(flat["params"], flat["c_B"], full_slice=(name == "slice"))
        for key in ("A", "k_AB", "E_th", "tpt_cv", "p_edge_amax"):
            close(row[key], corr[key], rtol=2e-6, atol=0.0)
        for key in ("eta_q", "L_dyn", "da_TPE", "mean_kl_tpe", "G_q_eq",
                    "q_c0_a0", "q_c0_a10", "q_c0_amax",
                    "q_cstar_a0", "q_cstar_a10", "q_cstar_amax"):
            close(row[key], corr[key], rtol=2e-6, atol=1e-10)
    close(flat["origin"]["k_AB"], flat["slice"]["k_AB"], rtol=1e-9, atol=0.0)
    require(flat["origin"]["A"] < 0.60 and flat["origin"]["eta_q"] > 0.30 and flat["origin"]["q_c0_a10"] > 0.5,
            "matched-mobility barrierless singleton check")
    # Independent Gillespie trajectory shooting from (0, 10) on the barrierless chain.
    rng = np.random.default_rng(2223)
    r_up, r_dn = math.exp(-0.05), math.exp(0.05)
    n_tr, hits_b = 4000, 0
    for _ in range(n_tr):
        cc, aa = 0, 10
        while not (cc == 0 and aa == 0) and cc < 20:
            rc_p = 1.0 if cc < 24 else 0.0
            rc_m = 1.0 if cc > 0 else 0.0
            ra_p = r_up if aa < 55 else 0.0
            ra_m = r_dn if aa > 0 else 0.0
            u = rng.random() * (rc_p + rc_m + ra_p + ra_m)
            if u < rc_p:
                cc += 1
            elif u < rc_p + rc_m:
                cc -= 1
            elif u < rc_p + rc_m + ra_p:
                aa += 1
            else:
                aa -= 1
        if cc >= 20:
            hits_b += 1
    q_mc = hits_b / n_tr
    se_mc = math.sqrt(q_mc * (1.0 - q_mc) / n_tr)
    require(abs(q_mc - flat["origin"]["q_c0_a10"]) < 4.0 * se_mc, "Gillespie barrierless committor check")
    print(f"  Separable boundary check (R0a, D_a=1e-4): "
          f"slice A={sb['slice'][-1]['A']:.4f}, eta={sb['slice'][-1]['eta_q']:.1e}; "
          f"origin A={slow_orig['A']:.4f}, eta={slow_orig['eta_q']:.4f}, "
          f"q(0,10)={slow_orig['q_c0_a10']:.4f}, q(28,0..55)={slow_orig['q_cstar_a0']:.4f}..{slow_orig['q_cstar_amax']:.4f}")
    print(f"  Matched-mobility barrierless (D_a=D_dir=1): "
          f"origin A={flat['origin']['A']:.4f}, eta={flat['origin']['eta_q']:.4f}, "
          f"q(0,10)={flat['origin']['q_c0_a10']:.4f} (Gillespie {q_mc:.4f} +/- {se_mc:.4f})")
    # Complementary product-boundary check: A={c=0}, B={c>=52, a=0} breaks both q and k_AB.
    r_b02 = recompute_chain(dict(base, D_a=0.02), c_B, full_slice=True, b_bare_only=True)
    r_b1e4 = recompute_chain(dict(base, D_a=1e-4), c_B, full_slice=True, b_bare_only=True)
    close(r_b02["k_AB"] / k_ref, 0.5793, rtol=1e-3)
    close(r_b1e4["k_AB"] / k_ref, 0.1205, rtol=1e-3)
    print(f"  Bare-product boundary check (R0a, A={{c=0}}, B={{c>=52,a=0}}): "
          f"k/k_1D = {r_b02['k_AB']/k_ref:.4f} (D_a=0.02), {r_b1e4['k_AB']/k_ref:.4f} (D_a=1e-4)")


def check_capillarity_monotonicity():
    """Verify the r >= 3*xi necessity/sufficiency identity and 2*xi < r < 3*xi counterexample (§3.1)."""
    def F_of_R(R, r, mu_AS, sig_AS, S, xi, v0=1.0):
        a = 4 * math.pi * (R**3 - r**3) / (3 * v0)
        return -a * mu_AS + 4 * math.pi * R**2 * sig_AS + 4 * math.pi * R**2 * S * np.exp(-(R - r) / xi)

    def g_of_R(R, r, mu_AS, sig_AS, S, xi, v0=1.0):
        return R * abs(mu_AS) / v0 + 2 * sig_AS + S * np.exp(-(R - r) / xi) * (2 - R / xi)

    def gp_of_R(R, r, mu_AS, S, xi, v0=1.0):
        return abs(mu_AS) / v0 + (S / xi) * np.exp(-(R - r) / xi) * (R / xi - 3)

    # Check derivative identities at a representative point.
    r0, R0, mu0, s_as0, S0, xi0, v0 = 1.8, 2.3, -0.3, 0.22, 0.45, 0.48, 1.0
    h = 1e-6
    close((F_of_R(R0 + h, r0, mu0, s_as0, S0, xi0, v0) - F_of_R(R0 - h, r0, mu0, s_as0, S0, xi0, v0)) / (2 * h),
          4 * math.pi * R0 * g_of_R(R0, r0, mu0, s_as0, S0, xi0, v0), rtol=1e-7)
    close((g_of_R(R0 + h, r0, mu0, s_as0, S0, xi0, v0) - g_of_R(R0 - h, r0, mu0, s_as0, S0, xi0, v0)) / (2 * h),
          gp_of_R(R0, r0, mu0, S0, xi0, v0), rtol=1e-7)

    # Counterexample for 2*xi < r < 3*xi: g(r) > 0 yet finite-thickness wetting lowers F.
    xi, sig_AS, S, mu_AS = 0.5, 0.2, 5.0, -0.05
    r = 2.05 * xi
    gr = g_of_R(r, r, mu_AS, sig_AS, S, xi)
    Rs = np.linspace(r, r + 5 * xi, 5001)
    Fs = F_of_R(Rs, r, mu_AS, sig_AS, S, xi)
    drop = float(Fs.min() - Fs[0])
    close(gr, 0.20125, rtol=1e-9)
    require(gr > 0 and drop < -30.0, "2xi < r < 3xi finite-shell counterexample")
    close(drop, -30.4387, rtol=1e-4)
    close(float(Rs[int(np.argmin(Fs))] / xi), 5.543, rtol=1e-3)
    # Discrete-grid check on R1_thermo_adiabatic_2step at c=40: dF/da|_0+ < 0 yet discrete argmin is a=0.
    r40 = (3 * 40 / (4 * math.pi)) ** (1 / 3)
    dF40 = 0.30 + 2 * (0.22 + 0.45) / r40 - 0.45 / 0.48
    close(dF40, -0.005892, rtol=1e-4)
    F40 = np.array([F_of_R((3 * (40 + a) / (4 * math.pi)) ** (1 / 3), r40, -0.30, 0.22, 0.45, 0.48)
                    for a in range(71)])
    require(dF40 < 0 and int(np.argmin(F40)) == 0, "discrete vs continuous wetting check at c=40")
    print(f"  Capillarity check: r=2.05*xi gives g(r)=+{gr:.3f} yet min(F-F0)={drop:.2f} at R={Rs[int(np.argmin(Fs))]/xi:.2f}*xi; R1 c=40 dF/da|_0+={dF40:.4f}, discrete argmin=0")


def check_models(me):
    t1 = me["theorem1"]
    require(t1["dFda_rel_err"] < 1e-6, "surface derivative")
    require(t1["envelope_abs_err"] < 2e-6, "barrier derivative")
    # Independently recompute all Theorem 1 capillarity and envelope quantities (§5.1).
    v0, xi, s_as, s_ca, s_cs = t1["v0"], t1["xi"], t1["sig_AS"], t1["sig_CA"], t1["sig_CS"]
    mu_as, mu_ca = math.log(t1["test_S"]) - t1["mu_CA"], t1["mu_CA"]
    sp_t1 = s_cs - s_as - s_ca
    pref_r = (3.0 * v0 / (4.0 * math.pi)) ** (1.0 / 3.0)
    r30 = pref_r * (t1["test_c"] ** (1.0 / 3.0))
    def _df_t1(cc, aa, mu_a):
        R = pref_r * ((cc + aa) ** (1.0 / 3.0))
        r = pref_r * (cc ** (1.0 / 3.0))
        return -mu_a * (cc + aa) - mu_ca * cc + 4 * math.pi * (
            s_as * R**2 + s_ca * r**2 + (cc > 0) * sp_t1 * R**2 * np.exp(-(R - r) / xi))
    dF_ex = -mu_as + v0 * (2.0 * (s_as + sp_t1) / r30 - sp_t1 / xi)
    dF_fd = (_df_t1(t1["test_c"], t1["test_eps"], mu_as) - _df_t1(t1["test_c"], 0.0, mu_as)) / t1["test_eps"]
    s_crit30 = (xi / (1.0 - 2.0 * xi / r30)) * (abs(mu_as) / v0 + 2.0 * s_as / r30)
    close([dF_ex, s_crit30], [t1["dFda_exact"], t1["S_crit_c30"]])
    close(dF_fd, t1["dFda_num"], rtol=1e-6)
    c_e = np.arange(140, dtype=float)[:, None]
    a_e = np.arange(121, dtype=float)[None, :]
    def _env_peak(lnS):
        F_e = _df_t1(c_e, a_e, lnS - mu_ca)
        m_e = F_e.min(axis=1, keepdims=True)
        w_e = np.exp(-(F_e - m_e))
        fe = m_e[:, 0] - np.log(w_e.sum(axis=1))
        fe -= fe[0]
        am = (w_e * a_e).sum(axis=1) / w_e.sum(axis=1)
        ic = int(np.argmax(fe))
        return float(fe[ic]), float(ic), float(am[ic]), float(am[0])
    lnS0, h_e = math.log(t1["test_S"]), t1["envelope_h"]
    fp_e, _, _, _ = _env_peak(lnS0 + h_e)
    fm_e, _, _, _ = _env_peak(lnS0 - h_e)
    f0_e, c0_e, a0_e, ar_e = _env_peak(lnS0)
    close([-(fp_e - fm_e) / (2.0 * h_e), c0_e + a0_e - ar_e, c0_e, a0_e, ar_e, f0_e],
          [t1["envelope_lhs"], t1["envelope_rhs"], t1["c_star"], t1["a_star"], t1["a_react"], t1["dF_star"]])
    a_big = np.linspace(0.0, 600.0, 6001)
    F_big = _df_t1(1000.0, a_big, mu_as)
    a_opt = float(a_big[int(np.argmin(F_big))])
    dh_opt = pref_r * ((1000.0 + a_opt) ** (1.0 / 3.0) - 1000.0 ** (1.0 / 3.0))
    dh_as = xi * math.log((v0 * sp_t1) / (xi * abs(mu_as)))
    close([dh_opt, dh_as], [t1["dh_opt_c1000"], t1["dh_asymp"]])
    check_capillarity_monotonicity()
    close(me["theorem2_separable"]["k_ratio_slow_over_fast"], 1)
    check_product(me["theorem2_separable"])
    check_separable_boundary(me)
    orthogonal = me["theorem3_orthogonal"]
    require(len(orthogonal) == 6 and all(0 < r["A"] <= 1 + 1e-10 for r in orthogonal.values()),
            "single-coordinate flux comparisons")
    for oname, orec in orthogonal.items():
        op = dict(me["regimes"][oname]["params"], D_ord=0.0)
        ocorr = recompute_chain(op, 52, full_slice=True)
        close(orec["A"], ocorr["A"], rtol=1e-6, atol=1e-10)
    with np.load(DATA / "master_eq_fields.npz", allow_pickle=False) as fields:
        close(fields["R1_thermo_adiabatic_2step_F"], fields["R2a_dynamic_slow_shell_F"])
        # Independently verify all 7 regimes, all 10 archived NPZ field arrays, and all 7 regime_curves.
        for rname, rrec in me["regimes"].items():
            rcorr = recompute_chain(rrec["params"], rrec["c_B"], full_slice=(rrec["A_set"] == "slice"))
            close(rrec["adiabaticity_A"], rcorr["A"], rtol=1e-6, atol=1e-10)
            close(rrec["k_AB"], rcorr["k_AB"], rtol=1e-6, atol=0.0)
            close(rrec["L_dyn"], rcorr["L_dyn"], rtol=1e-5, atol=1e-8)
            close(rrec["mean_da_tpe"], rcorr["da_TPE"], rtol=1e-5, atol=1e-8)
            close(rrec["eta_q"], rcorr["eta_q"], rtol=1e-5, atol=1e-10)
            close(rrec["G_q_eq"], rcorr["G_q_eq"], rtol=1e-5, atol=1e-10)
            close(rrec["mean_kl_tpe"], rcorr["mean_kl_tpe"], rtol=1e-5, atol=1e-10)
            close(rrec["tpt_cv"], rcorr["tpt_cv"], rtol=1e-5, atol=1e-10)
            close(rrec["tpt_skew"], rcorr["tpt_skew"], rtol=1e-5, atol=1e-10)
            close(rrec["E_th"], rcorr["E_th"], rtol=1e-5, atol=0.0)
            close(rrec["R_seq"], rcorr["R_seq"], rtol=1e-5, atol=1e-10)
            close(rrec["c_TS"], rcorr["c_TS"], rtol=1e-5, atol=1e-8)
            close(rrec["a_TS"], rcorr["a_TS"], rtol=1e-5, atol=1e-8)
            rcurve = me["regime_curves"][rname]
            for ck in ("F_eff", "F_bare", "a_eq", "a_tpe"):
                close(rcurve[ck], rcorr["curves"][ck], rtol=1e-5, atol=1e-8)
            if rname + "_F" in fields.files:
                close(fields[rname + "_F"], rcorr["F_rel"].astype(np.float32), rtol=0, atol=1e-6)
                close(fields[rname + "_q"], rcorr["Q_grid"].astype(np.float32), rtol=0, atol=1e-6)
    # Independently verify all 4 convergence grids (including dc=0.5), 27 supersaturation
    # sweep points, 8 polymorph_inversion rows, and R1_thin_shell_check.
    p_r2a = me["regimes"]["R2a_dynamic_slow_shell"]["params"]
    for crow in me["convergence"]:
        cc = recompute_chain(dict(p_r2a, c_max=crow["c_max"], a_max=crow["a_max"]),
                             crow["c_B"], full_slice=False, dc=crow["dc"])
        close([math.log(cc["k_AB"]), cc["A"], cc["eta_q"], cc["da_TPE"], cc["L_dyn"], cc["tpt_cv"]],
              [crow["ln_kAB"], crow["A"], crow["eta_q"], crow["da_TPE"], crow["L_dyn"], crow["tpt_cv"]],
              rtol=1e-6, atol=1e-9)
    for lbl, bkey in [("R0b_nonwetting", "R0b_nonwetting_1step"),
                      ("R1_wetting_adiabatic", "R1_thermo_adiabatic_2step"),
                      ("R2a_wetting_slow_shell", "R2a_dynamic_slow_shell")]:
        pb = me["regimes"][bkey]["params"]
        for srow in me["supersaturation_sweep"][lbl]["rows"]:
            sc = recompute_chain(dict(pb, c_max=65, a_max=85, mu_AS=math.log(srow["S"]) - pb["mu_CA"]),
                                 52, full_slice=False)
            close([math.log(sc["k_AB"]), sc["A"]], [srow["ln_kAB"], srow["A"]], rtol=1e-6, atol=1e-9)
    for prow in me["polymorph_inversion"]:
        mu_as_p = math.log(prow["S"]) - 0.90
        c_p = np.arange(180, dtype=float)[:, None]
        a_p = np.arange(60, dtype=float)[None, :]
        n_p = c_p + a_p
        R_p, r_p = np.cbrt(3 * n_p / (4 * math.pi)), np.cbrt(3 * c_p / (4 * math.pi))
        def _poly(mu_ca_p, sig_ca_p, sig_cs_p):
            sp_p = sig_cs_p - 0.22 - sig_ca_p
            Fp = -mu_as_p * n_p - mu_ca_p * c_p + 4 * math.pi * (
                0.22 * R_p**2 + sig_ca_p * r_p**2 + (c_p > 0) * sp_p * R_p**2 * np.exp(-(R_p - r_p) / 0.45))
            mp = Fp.min(axis=1)
            fe = mp - np.log(np.exp(-(Fp - mp[:, None])).sum(axis=1))
            fe -= fe[0]
            return float(fe.max()), float(Fp[:, 0].max())
        f1, b1 = _poly(0.95, 0.40, 0.88)
        f2, b2 = _poly(0.87, 0.20, 0.98)
        close([f2 - f1, b2 - b1], [prow["dF_II_minus_I"], prow["bare_II_minus_I"]])
    r1_chk = me["R1_thin_shell_check"]
    p1 = me["regimes"]["R1_thermo_adiabatic_2step"]["params"]
    r_r1 = (3 * r1_chk["c_ref"] / (4 * math.pi)) ** (1 / 3)
    sp1 = p1["sig_CS"] - p1["sig_AS"] - p1["sig_CA"]
    close(r1_chk["threshold"], (p1["xi"] / (1 - 2 * p1["xi"] / r_r1)) * (abs(p1["mu_AS"]) + 2 * p1["sig_AS"] / r_r1))
    print("  Verified all 7 regimes, 10 NPZ fields, 4 convergence grids, 27 sweep points, and 8 polymorph rows.")
    base = me["regimes"]["R1_thermo_adiabatic_2step"]
    for name, rows in me["fixed_mobility_control"].items():
        for row in rows:
            p = dict(base["params"], D_a=row["D_a"])
            corr = recompute_chain(p, base["c_B"], full_slice=(name == "slice"))
            compare_calculation(row, corr)
            close(row["J_1D_eff"], rows[0]["J_1D_eff"])
            require(row["A"] <= 1 + 1e-10, "variational flux inequality")
        print(f"  A set {name}, k(60)/k(0.2) = {rows[2]['k_AB']/rows[0]['k_AB']:.6f}")
    # Verify exact Da -> inf adiabatic limit of fixed_mobility_control.slice (§5.2).
    p_inf = dict(base["params"])
    shape_inf = (p_inf["c_max"] + 1, p_inf["a_max"] + 1)
    c_i, a_i = np.indices(shape_inf, dtype=float)
    n_i = c_i + a_i
    R_i, r_i = np.cbrt(3 * n_i / (4 * math.pi)), np.cbrt(3 * c_i / (4 * math.pi))
    sp_i = p_inf["sig_CS"] - p_inf["sig_AS"] - p_inf["sig_CA"]
    F_i = -p_inf["mu_AS"] * n_i - p_inf["mu_CA"] * c_i + 4 * math.pi * (
        p_inf["sig_AS"] * R_i**2 + p_inf["sig_CA"] * r_i**2
        + (c_i > 0) * sp_i * R_i**2 * np.exp(-(R_i - r_i) / p_inf["xi"]))
    pi_i = np.exp(-(F_i - F_i.min()))
    pi_i /= pi_i.sum()
    pc_i = pi_i.sum(axis=1)
    aeq_i = (pi_i * a_i).sum(axis=1) / pc_i
    b_i = base["c_B"]
    star_i = int(np.argmin(pc_i[:b_i]))
    ids_i = np.arange(F_i.size).reshape(shape_inf)
    # Core-changing edges only (direct and internal ordering).
    edges_i = []
    for U, V, D in [(ids_i[:-1, :], ids_i[1:, :], p_inf["D_dir"]),
                    (ids_i[:-1, 1:], ids_i[1:, :-1], p_inf["D_ord"])]:
        u, v = U.ravel(), V.ravel()
        w = D * np.exp(-0.5 * (F_i.ravel()[u] + F_i.ravel()[v]) + F_i.min()) / np.exp(-(F_i - F_i.min())).sum()
        edges_i.append((u, v, w))
    u_i, v_i, w_i = [np.concatenate(parts) for parts in zip(*edges_i)]
    ic_i = c_i.ravel().astype(int)
    C_i = np.bincount(ic_i[u_i], weights=w_i)[:b_i]
    J1_i = 1.0 / np.sum(1.0 / C_i)
    qhat_i = np.ones(shape_inf[0])
    qhat_i[:b_i] = np.r_[0.0, J1_i * np.cumsum(1.0 / C_i)[:-1]]
    k_inf = J1_i / float(np.dot(pc_i, 1.0 - qhat_i))
    res_i = (a_i - aeq_i[:, None]).ravel()
    dq_i = qhat_i[ic_i[v_i]] - qhat_i[ic_i[u_i]]
    L_inf = float(np.sum((w_i * dq_i * 0.5 * (res_i[u_i] + res_i[v_i]))[ic_i[v_i] <= star_i]) / (J1_i * star_i))
    close(L_inf, 0.315498, rtol=1e-4)
    close(1e9 * k_inf, 8.253360, rtol=1e-4)
    close(k_inf / me["fixed_mobility_control"]["slice"][0]["k_AB"], 2.194931, rtol=1e-4)
    print(f"  Adiabatic Da->inf limit (§5.2): L_dyn={L_inf:.6f}, 1e9*k_AB={1e9*k_inf:.6f}, k_inf/k(0.2)={k_inf/me['fixed_mobility_control']['slice'][0]['k_AB']:.4f}")
    for d in me["urea_mapping"].values():
        thermal = 8.314462618e-3 * d["T_K"]
        scale = 2 * d["sigma_prime_kJ_mol"] / (3 * thermal)
        n = (scale / math.log(d["x0"] / d["x_star"]))**3
        close(n, d["N_star_CNT_macroscopic"])
        n25 = (scale / math.log(2.5))**3
        v0 = 60.06e-6 / (1.32 * 6.02214076e23)
        close(d["v0_m3"] / v0, 1)
        close(n25, d["N_star_at_S2p5"])
        close(1e9 * np.cbrt(3 * v0 * n25 / (4 * math.pi)), d["r_star_at_S2p5_nm"])
        # At the spherical maximum 2 gamma v0 / r = kBT ln S.
        gamma = 0.5 * d["r_star_at_S2p5_nm"] * 1e-9 * thermal * 1e3 * math.log(2.5) / (6.02214076e23 * v0)
        close(gamma * 1e3, d["gamma_eff_mJ_m2"])
        # In the same ideal spherical reference, kBT/v0 = 2*gamma/(r*ln S).
        r = d["r_star_at_S2p5_nm"]
        for row in d["wetting_predictions_S2p5"]:
            ratio = (2 * row["xi_nm"] / (r - 2 * row["xi_nm"])
                     * (math.log(row["S_A"] / 2.5) / math.log(2.5) + row["sig_AS_over_gamma"]))
            close(ratio, row["S_crit_over_gamma"], rtol=2e-9)
            require(row["downhill_at_zero"] == (row["spread_over_gamma"] > ratio), "local sign")
        if abs(d["T_K"] - 300.0) < 1e-6:
            xi_maxs = [0.5 * r * (1.0 - 0.25) * math.log(2.5) / math.log(sa) for sa in (3.0, 4.0, 6.0)]
            close(xi_maxs, [0.342137, 0.271137, 0.209780], rtol=1e-4)


def check_loop_example():
    """Countercheck the loop cutoff with the six states of §3.4."""
    L = np.zeros((6, 6))
    pi = np.outer([2, 1, 2], [3, 1]).ravel() / 20
    for i in (0, 2, 4):
        L[i, i+1], L[i+1, i] = 1, 3
    for a, rate in enumerate((1, 27)):
        for end in (a, 4 + a):
            L[2+a, end], L[end, 2+a] = rate, rate / 2
    np.fill_diagonal(L, -L.sum(axis=1))
    weights = pi[:, None] * L
    close(weights, weights.T)
    q = np.array([0., 0., 0., 0., 1., 1.])
    q[2:4] = np.linalg.solve(-L[2:4, 2:4], (L @ q)[2:4])
    close(q[2:4], 0.5)
    J = 0.5 * np.sum(weights * (q[:, None] - q[None, :])**2)
    J1 = 1 / (1 / weights[:2, 2:4].sum() + 1 / weights[2:4, 4:].sum())
    close(J / J1, 1)
    flow = weights[:2, 2:4] * q[2:4]
    avg_current = flow[:, 1].sum() / J
    avg_slice = pi[1] / pi[:2].sum()
    reactive = (pi * q * (1 - q))[2:4]
    close(reactive[1] / reactive.sum(), avg_slice)
    close(avg_current - avg_slice, 0.65)
    # Direct Gillespie reactive-trajectory verification of the 6-state loop and TPE occupation.
    rng = np.random.default_rng(2223)
    exit_r = -np.diag(L)
    P = L.copy()
    np.fill_diagonal(P, 0.0)
    P /= exit_r[:, None]
    cdf = np.cumsum(P, axis=1)
    p_enter_a0 = (pi[0] * L[0, 2]) / (pi[0] * L[0, 2] + pi[1] * L[1, 3])
    loops, t0_tot, t1_tot = [], 0.0, 0.0
    for _ in range(40000):
        a0 = 0 if rng.random() < p_enter_a0 else 1
        s = 2 + a0
        t0 = t1 = 0.0
        while s in (2, 3):
            dt = rng.exponential(1.0 / exit_r[s])
            if s == 2:
                t0 += dt
            else:
                t1 += dt
            s = int(np.searchsorted(cdf[s], rng.random()))
        if s >= 4:
            loops.append(a0 - 0.25)
            t0_tot += t0
            t1_tot += t1
    l_mc = float(np.mean(loops))
    l_se = float(np.std(loops, ddof=1) / math.sqrt(len(loops)))
    require(abs(l_mc - 0.65) < 4.0 * l_se, "Gillespie 6-state loop check")
    require(abs(t1_tot / (t0_tot + t1_tot) - 0.25) < 0.015, "Gillespie 6-state TPE occupation check")
    print(f"  Six states: A={J/J1:.3f}, loop={avg_current-avg_slice:.3f} (Gillespie {l_mc:.4f} +/- {l_se:.4f})")


def check_umbrella(lat):
    """Reconstruct the conditional profiles from the sparse window counts."""
    with np.load(DATA / "umbrella_windows.npz", allow_pickle=False) as archive:
        for name, record in lat["us_wham_c0"].items():
            rows = archive[name]
            # Columns: centers c,a, spring constants kc,ka, observed c,a, count.
            windows, wi = np.unique(rows[:, :4], axis=0, return_inverse=True)
            bins, bi = np.unique(rows[:, 4:6], axis=0, return_inverse=True)
            totals = np.bincount(wi.ravel(), weights=rows[:, -1])
            close(totals, 2500)
            counts = np.bincount(bi.ravel(), weights=rows[:, -1])
            dist = windows[:, None, :2] - bins[None, :, :]
            bias = 0.5 * (dist**2 * windows[:, None, 2:]).sum(axis=2)
            info = record["wham"]
            offsets = np.array(info["window_offsets"])
            # Replay from zero to check the stopping iteration and the old
            # 500-update limit. The gauge is fixed by the first window.
            f = np.zeros(len(windows))
            weights = np.exp(-bias)
            mask = bins[:, 0] == 0
            at_500 = None
            for i in range(1, info["iterations"] + 1):
                norm = (totals[:, None] * np.exp(f[:, None] - bias)).sum(axis=0)
                mass = weights @ (counts / norm)
                next_f = np.log(mass[0] / mass)
                change = np.max(abs(next_f - f))
                f = next_f
                if i == 500:
                    close(change, info["change_at_500_if_reached"])
                    # The original loop computed P before updating f, just
                    # as the present implementation does on the final pass.
                    at_500 = -np.log((counts / norm)[mask])
                    at_500 -= at_500[0]
                if change < info["tolerance"]:
                    break
            require(i == info["iterations"] and change < info["tolerance"], "WHAM iteration count")
            close(change, info["last_change"])
            close(f, offsets)
            probability = counts / ((totals * np.exp(offsets)) @ np.exp(-bias))
            update = -np.log(np.exp(-bias) @ probability)
            residual = abs(update - update[0] - offsets).max()
            require(residual < 1.1 * info["tolerance"] and info["converged"], "WHAM residual")
            a = bins[mask, 1]
            profile = -np.log(probability[mask])
            profile -= profile[0]
            # The archive reports P at the last iteration, before the final update.
            close(record["F_c0_profile"], np.column_stack((a, profile)), rtol=0, atol=2.1e-6)
            if name.startswith("R1"):
                close(counts[mask & (bins[:, 1] == 53)], 1)
            if name.startswith("R3"):
                # Verify sparse window overlap between R3 windows a_tgt=78 and 105 (§6.3).
                m78, m105 = rows[:, 1] == 78, rows[:, 1] == 105
                close([rows[m78 & (rows[:, 4] == 0), 6].sum() / 2500,
                       rows[m105 & (rows[:, 4] == 0), 6].sum() / 2500],
                      [601 / 2500, 614 / 2500])
                s78 = {(int(r[4]), int(r[5])) for r in rows[m78]}
                s105 = {(int(r[4]), int(r[5])) for r in rows[m105]}
                ov = s78 & s105
                require(len(ov) == 4 and all(cc > 0 for cc, _ in ov), "R3 last-window overlap")
                c78 = int(sum(r[6] for r in rows[m78] if (int(r[4]), int(r[5])) in ov))
                c105 = int(sum(r[6] for r in rows[m105] if (int(r[4]), int(r[5])) in ov))
                require((c78, c105) == (13, 12), "R3 last-window shared block counts")
            print(f"  {name} WHAM: {info['iterations']} updates, residual={residual:.3g}")
            if at_500 is not None:
                saved = np.asarray(record["F_c0_profile"])[:, 1]
                change_c0 = np.max(abs(saved - at_500))
                print(f"    max change in shifted c=0 profile from 500 updates: {change_c0:.6f}")


def main():
    lat = json.loads((DATA / "lattice_results.json").read_text())
    analysis = json.loads((DATA / "lattice_analysis.json").read_text())
    me = json.loads((DATA / "master_eq_results.json").read_text())
    result = json.loads((ROOT / "result.json").read_text())
    require(result["verdict"] == "partial" and result["lattice_test"]["outcome"] == "failed",
            "scope of revised result")
    check_lattice(lat, analysis, result["lattice_test"])
    check_nacl(me, result["nacl_mapping"])
    check_models(me)
    check_loop_example()
    check_umbrella(lat)
    print("Revision checks passed. The four-regime lattice test failed as reported.")


if __name__ == "__main__":
    main()

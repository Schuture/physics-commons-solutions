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


def recompute_chain(p, boundary, full_slice):
    """Assemble a symmetric conductance Laplacian directly, without rate matrices."""
    shape = (p["c_max"] + 1, p["a_max"] + 1)
    c, a = np.indices(shape, dtype=float)
    n = c + a
    # The supplied fitted lengths and tensions use units v0^(1/3) and kBT/v0^(2/3).
    R = np.cbrt(3 * n / (4 * math.pi))
    r = np.cbrt(3 * c / (4 * math.pi))
    spread = p["sig_CS"] - p["sig_AS"] - p["sig_CA"]
    F = -p["mu_AS"] * n - p["mu_CA"] * c + 4 * math.pi * (
        p["sig_AS"] * R**2 + p["sig_CA"] * r**2
        + (c > 0) * spread * R**2 * np.exp(-(R - r) / p["xi"]))
    ids = np.arange(F.size).reshape(shape)
    Z = np.exp(-F).sum()
    pi = np.exp(-F) / Z
    edges = []
    for U, V, D, X in [(ids[:, :-1], ids[:, 1:], p["D_a"], n),
                       (ids[:-1, :], ids[1:, :], p["D_dir"], c),
                       (ids[:-1, 1:], ids[1:, :-1], p["D_ord"], c)]:
        u, v = U.ravel(), V.ravel()
        M = D
        if p.get("size_scaled_D"):
            M = M * (1.5 + X.ravel()[u])**(2 / 3)
        weights = M * np.exp(-0.5 * (F.ravel()[u] + F.ravel()[v])) / Z
        edges.append((u, v, weights))
    u, v, w = [np.concatenate(parts) for parts in zip(*edges)]
    T = sparse.csr_matrix((w, (u, v)), shape=(F.size, F.size))
    T = T + T.T
    total = np.asarray(T.sum(axis=1)).ravel()
    K = sparse.diags(total) - T
    A = (c.ravel() == 0) if full_slice else (ids.ravel() == 0)
    B = c.ravel() >= boundary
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
    ic = c.ravel().astype(int)
    steps = ic[v] - ic[u]
    C = np.bincount(ic[u], weights=w * steps)[:boundary]
    J1 = 1 / np.sum(1 / C)
    direct = (a.ravel()[u] == 0) & (a.ravel()[v] == 0) & (steps == 1)
    cbare = np.bincount(ic[u[direct]], weights=w[direct])[:boundary]
    E = (J1 / pi[0].sum()) * pi[0, 0] * np.sum(1 / cbare)
    # Exit-weighted moments obtained from the same conductance factorization.
    factors = pi.ravel()[I]
    entry = np.asarray(T[A][:, I].sum(axis=0)).ravel()
    v1 = solve(factors * q[I])
    v2 = solve(2 * factors * v1)
    success_flux = entry @ q[I]
    m1 = entry @ v1 / success_flux
    m2 = entry @ v2 / success_flux
    cv = np.sqrt(m2 / m1**2 - 1)

    star = int(np.argmin(pi.sum(axis=1)[:boundary]))
    eq = pi / pi.sum(axis=1, keepdims=True)
    eq_a = (eq * a).sum(axis=1)
    flag = ic[v] <= star
    residual = (a - eq_a[:, None]).ravel()
    integrand = steps * w * dq * (residual[v] + residual[u]) / 2
    loop = integrand[flag].sum() / (J * star)
    Q = q.reshape(shape)
    rho = pi * Q * (1 - Q)
    pre = rho[:star + 1]
    da = (pre * residual.reshape(shape)[:star + 1]).sum() / pre.sum()
    dc, ds = np.gradient(Q)
    mag = np.hypot(dc, ds)
    use = (Q >= 0.05) & (Q <= 0.95) & (mag > 1e-14)
    use[[0, -1], :] = False
    use[:, -1] = False
    eta = np.sum(rho[use] * abs(ds[use])) / np.sum(rho[use] * mag[use])
    reactive = rho / np.maximum(rho.sum(axis=1, keepdims=True), 1e-300)
    keep = (reactive > 1e-30) & (eq > 1e-30)
    kl = np.sum(rho[keep] * np.log(reactive[keep] / eq[keep])) / rho.sum()
    return dict(A=J/J1, k_AB=J/denom, L_dyn=loop, eta_q=eta, E_th=E, da_TPE=da,
                mean_kl_tpe=kl, tpt_cv=cv, q_outside=raw_violation,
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
                reported = summary["control_bootstrap_percentile_95"]
                close([round(v, 2) for v in path_info["mean_da_tpe"]["bootstrap_percentile_95"]],
                      reported["shell_excess"])
                close([round(v, 2) for v in path_info["L_dyn"]["bootstrap_percentile_95"]],
                      reported["loop_area"])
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
    for j, key in enumerate(("slope_contrast", "slope_contrast_categorical_c")):
        d = slopes[1][j][0] - slopes[0][j][0]
        se = math.hypot(slopes[0][j][1], slopes[1][j][1])
        close([d, se, d/se], [audit[key][col] for col in
                             ("R1_minus_R0", "se_if_independent", "z_if_independent")])
        close([d - 1.96 * se, d + 1.96 * se], audit[key]["normal_95_if_independent"])
        close(abs(slopes[0][j][1] - slopes[1][j][1]), audit[key]["minimum_se_given_marginal_errors"])
        if j == 0:
            close([round(d, 6), round(se, 6)], [summary["slope_R1_minus_R0"],
                                                summary["slope_difference_se_if_independent"]])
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


def compare_calculation(row, computed, *, stiff=False):
    # At m=18 very large rate ratios make the unscaled backward solves
    # more sensitive. Verify all four trigger inequalities independently.
    for name in ("A", "eta_q", "L_dyn", "mean_kl_tpe", "da_TPE", "k_AB",
                 "E_th", "p_edge_amax", "tpt_cv"):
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
        print(f"  {m} mol/kg: original fast/matched/slow R2/R2/R2, matched scan "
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
    print(f"  Product control: one-dimensional k={rate:.8g}, mean n / mean c={ratio:.4f}")


def check_models(me):
    require(me["theorem1"]["dFda_rel_err"] < 1e-6, "surface derivative")
    require(me["theorem1"]["envelope_abs_err"] < 2e-6, "barrier derivative")
    close(me["theorem2_separable"]["k_ratio_slow_over_fast"], 1)
    check_product(me["theorem2_separable"])
    orthogonal = me["theorem3_orthogonal"]
    require(len(orthogonal) == 6 and all(0 < r["A"] <= 1 + 1e-10 for r in orthogonal.values()),
            "single-coordinate flux comparisons")
    with np.load(DATA / "master_eq_fields.npz", allow_pickle=False) as fields:
        close(fields["R1_thermo_adiabatic_2step_F"], fields["R2a_dynamic_slow_shell_F"])
    base = me["regimes"]["R1_thermo_adiabatic_2step"]
    for name, rows in me["fixed_mobility_control"].items():
        for row in rows:
            p = dict(base["params"], D_a=row["D_a"])
            corr = recompute_chain(p, base["c_B"], full_slice=(name == "slice"))
            compare_calculation(row, corr)
            close(row["J_1D_eff"], rows[0]["J_1D_eff"])
            require(row["A"] <= 1 + 1e-10, "variational flux inequality")
        print(f"  A set {name}, k(60)/k(0.2) = {rows[2]['k_AB']/rows[0]['k_AB']:.6f}")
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
    print(f"  Six states: A={J/J1:.3f}, loop={avg_current-avg_slice:.3f}")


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

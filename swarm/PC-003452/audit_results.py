"""Recheck the reported comparisons from the saved samples, using Python alone.

This checks the arithmetic and the finite grids, independently of NumPy and
the PDE solver. Use run_verification.py for the transport accuracy checks.
"""

import json
from math import erf, exp, fsum, isclose, log, pi, sin, sqrt
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"


def read(name):
    return json.loads((DATA / (name + ".json")).read_text())


def close(actual, expected, tol=1e-11):
    if not isclose(actual, expected, abs_tol=tol, rel_tol=tol):
        raise ValueError(f"Saved {actual} differs from recomputed {expected}")


def compare_reference():
    d = read("eq49_comparison")
    rt = 8.314462618 * 300 / 1000
    close(d["R_J_per_mol_K"], 8.314462618)
    close(d["T_K"], 300.0)
    for key, theta in [("Part_II_precharge", 9.22e-7), ("slab_steady_state", 2.66e22 / 8.46e28)]:
        row = d[key]
        close(row["theta_L"], theta, 1e-16)
        eb = rt * log((1 - theta) / theta)
        close(row["Eb_formula_kJ_mol"], eb)
        close(row["Eb_numerical_kJ_mol"], eb, 1e-7)
        close(row["K_star"], (1 - theta) / theta)
        for energy, trial in zip(
            (30, 35, 40, eb), row["trials_then_stationary_point"], strict=True
        ):
            close(trial["Eb_kJ_mol"], energy)
            k = exp(energy / rt)
            denom = 1 + (k - 1) * theta
            close(trial["theta_T"], k * theta / denom)
            close(
                trial["fraction_of_max_excess_retardation"], 4 * theta * (1 - theta) * k / denom**2
            )
        print(f"Eq. 49 at {key}: {eb:.6f} kJ/mol")
    slab = d["slab_steady_state"]
    close(
        d["difference_kJ_mol"],
        slab["Eb_formula_kJ_mol"] - d["Part_II_precharge"]["Eb_formula_kJ_mol"],
    )
    bare = 4 * slab["L_m"] ** 2 / (pi**2 * slab["D_L"])
    close(slab["tau_bare_seconds"], bare)
    for row in slab["linearised_slab"]:
        k = exp(row["Eb_kJ_mol"] / rt)
        b = 1 + slab["N_T"] / slab["N_L"] * k / (1 + (k - 1) * slab["theta_L"]) ** 2
        close(row["D_L_over_D_eff"], b)
        close(row["tau_tail_seconds"], b * bare)


def window(c, theta_t, capacity, energies, tol):
    """Direct inequalities against both endpoints, on the published grid."""
    passing = []
    for i in range(-1, 400):
        w = 0.0 if i < 0 else 1e-5 * (0.5 / 1e-5) ** (i / 399)
        values = [u + w * capacity * z for u, z in zip(c, theta_t, strict=True)]
        best = min(values)
        if values[0] - best > tol and values[-1] - best > tol:
            passing.append((i, w, energies[values.index(best)]))
    if not passing:
        return (None, None, None, None, 0)
    if passing[-1][0] - passing[0][0] + 1 != len(passing):
        raise ValueError("Passing weights are not consecutive samples")
    return (passing[0][1], passing[-1][1], passing[0][2], passing[-1][2], len(passing))


def affine_check(name, c, theta_t, capacity, energies):
    """Continuous weight intervals for the saved energies at t/tau_D=10."""
    b = [capacity * z for z in theta_t]
    for tol in (1e-4, 1e-3):
        intervals = []
        for j in range(1, len(energies) - 1):
            lo, hi = 0.0, 0.5
            for i in (0, -1):
                slope = b[i] - b[j]
                rhs = tol - (c[i] - c[j])
                if slope > 0:
                    lo = max(lo, rhs / slope)
                elif slope < 0:
                    hi = min(hi, rhs / slope)
                elif rhs >= 0:
                    hi = -1
            if lo < hi:
                intervals.append((lo, hi))
        # For these data the union is one open interval inside (0, 0.5).
        merged = []
        for lo, hi in sorted(intervals):
            if not merged or lo >= merged[-1][1]:
                merged.append([lo, hi])
            else:
                merged[-1][1] = max(merged[-1][1], hi)
        if len(merged) != 1 or not 0 < merged[0][0] < merged[0][1] < 0.5:
            raise ValueError(f"Unexpected union of weight intervals: {merged}")
        lo, hi = merged[0]
        test = [1e-5 * (0.5 / 1e-5) ** (i / 399) for i in range(400)]
        inside = [w for w in test if lo < w < hi]
        sampled = window(c, theta_t, capacity, energies, tol)
        close(inside[0], sampled[0])
        close(inside[-1], sampled[1])
        close(len(inside), sampled[-1])
        print(
            f"{name}, margin={tol:g}: affine ({lo:.7f}, {hi:.7f}), "
            f"{len(inside)} weights from {inside[0]:.7f} to {inside[-1]:.7f}"
        )


def compare_sweeps():
    d = read("phase_diagrams")
    a = d["exp1_benign_buffering"]
    for row in a["fixed_t_mid"]:
        curve = a["curves_snapshot"][f"t_{row['t_over_tauD']}"]
        c = curve["cL_mid"]
        j = c.index(min(c))
        close(row["Eb_opt_kJ"], curve["Eb_kJ"][j])
        close(row["cL_opt"], c[j])
        close(row["cL_Eb0"], c[0])
        close(row["thT_at_opt"], curve["th_mid"][j])
        close(row["cL_Eb100"], c[-1])
        close(row["abs_drop_vs_Eb100"], c[-1] - c[j])
        if row["is_interior"] != (min(c[0], c[-1]) - c[j] > 1e-4):
            raise ValueError("Incorrect interior flag in Experiment 1")
        for idx, name in [(j, "hede_opt"), (0, "hede_Eb0"), (-1, "hede_Eb100")]:
            impurity = 6 * c[idx] * 2.66e22 / 8.46e28
            close(row[name], 0.89 * impurity / (impurity + exp(-30000 / (8.314462618 * 300))))
    b = d["exp2_trap_damage"]
    close(b["margin"], 1e-4)
    close(b["R"], 1e24 / 2.66e22)
    if len(b["grid"]) != len(b["wTs"]) * len(b["t_facs"]):
        raise ValueError("Incomplete weight and time grid")
    for i, row in enumerate(b["boundaries"]):
        c, z = b["cL_mid_by_time"][i], b["th_mid_by_time"][i]
        if row["t_over_tauD"] == 10.0:
            affine_check("Experiment 2", c, z, b["R"], b["Eb_kJ"])
        result = window(c, z, b["R"], b["Eb_kJ"], 1e-4)
        for key, value in zip(
            ("wT_I_to_II", "wT_II_to_III", "Eb_opt_at_w1", "Eb_opt_at_w2"), result[:4], strict=True
        ):
            if value is None and row[key] is None:
                continue
            close(row[key], value)
    for row in b["grid"]:
        i = b["t_facs"].index(row["t_over_tauD"])
        c, z = b["cL_mid_by_time"][i], b["th_mid_by_time"][i]
        v = [a + row["wT"] * b["R"] * q for a, q in zip(c, z, strict=True)]
        close(row["dmg_opt"], min(v))
        close(row["dmg_Eb0"], v[0])
        close(row["dmg_Eb100"], v[-1])
        close(row["Eb_opt_kJ"], b["Eb_kJ"][v.index(min(v))])
        label = "Eb0" if v[0] <= v[-1] else "Eb100"
        if min(v[0], v[-1]) - min(v) > 1e-4:
            label = "interior"
        if label != row["phase"]:
            raise ValueError("Incorrect endpoint classification in Experiment 2")
    for row in d["exp3_kinetics_degas"]["degas_retention"]:
        c = row["cL_back"]
        if row["Eb_kJ"] != list(range(0, 101, 2)) or len(c) != 51:
            raise ValueError("Incomplete degassing sweep")
        close(row["cL_worst"], max(c))
        close(row["cL_worst_Eb_kJ"], row["Eb_kJ"][c.index(max(c))])
        close(row["cL_Eb0"], c[0])
        close(row["cL_Eb100"], c[-1])
    print("Checked the stored mid-plane minima, loss, weight windows and back-face maxima.")


def limiting_solution(d, n, modes):
    """Midpoint of the irreversible sharp-front limit, including after arrival.

    Composite Simpson integration of the deficit at wall arrival against
    the Dirichlet-Neumann sine modes. Here n is even. The finite-rate
    solver never enters this calculation.
    """
    xi = d["xi_Stefan"]
    wall = d["wall_over_tauD"]
    ts = d["times_over_tauD"]
    z = [i / n for i in range(n + 1)]
    shape = [erf(xi * x) / erf(xi) for x in z]
    weights = [1] + [4 if i % 2 else 2 for i in range(1, n)] + [1]
    series = []
    for j in range(modes):
        k = (j + 0.5) * pi
        projection = fsum(w * u * sin(k * x) for w, u, x in zip(weights, shape, z, strict=True))
        series.append((k, 2 * projection * sin(k / 2) / (3 * n)))
    return [
        max(0.0, 1 - erf(0.25 / sqrt(t)) / erf(xi))
        if t <= wall
        else 1 - fsum(b * exp(-k * k * (t - wall)) for k, b in series)
        for t in ts
    ]


def compare_front(d):
    first = limiting_solution(d, 512, 16)
    second = limiting_solution(d, 1024, 32)
    rows = d["runs"][-1]["benign"]
    print("    t/tau_D     Stefan    Eb=100   grid min    Eb")
    for row, x, y in zip(rows, first, second, strict=True):
        close(x, y, 1e-9)
        print(
            f"{row['t_over_tauD']:11.2f}  {y:9.6f}  {row['at_100']:8.6f}  "
            f"{row['best']:9.6f}  {row['best_Eb_kJ_mol']:5.2f}"
        )

    last = d["runs"][-1]["ingress"][-1]
    center = last["back_cell_x_over_L"]
    close(center, 1 - 0.5 / d["runs"][-1]["cells"])
    print(
        f"Last cell center at {center} L, Stefan arrival {d['wall_over_tauD'] * center**2:.6f}, "
        f"half-filled bracket {last['back_cell_half_filled_bracket']}"
    )
    ts = d["times_over_tauD"]
    for run in [d["runs"][-1], *d["wall_refinement"]]:
        curves = {r["Eb_kJ_mol"]: r["cL_mid"] for r in run["ingress"]}
        early, before, after = (ts.index(x) for x in (19.0, 19.3, 19.4))
        early_drop = curves[100][early] - curves[70][early]
        before_drop = curves[100][before] - curves[47][before]
        after_drop = curves[100][after] - curves[47][after]
        bracket = run["ingress"][-1]["back_cell_half_filled_bracket"]
        print(
            f"  step {run['late_step_over_tauD']:g}, last cell half filled in {bracket}: "
            f"C(100)-C(70) at 19 = {early_drop:.8f}, "
            f"C(100)-C(47) at 19.3 and 19.4 = {before_drop:.8f}, {after_drop:.8f}"
        )
        close(bracket[1] - bracket[0], run["late_step_over_tauD"])
        if (early_drop > 0) != (run["late_step_over_tauD"] == 0.025):
            raise ValueError("Unexpected ordering at 19 diffusion times")
        if not before_drop < 0 < after_drop:
            raise ValueError("Failed post-wall comparison")


def compare_controls():
    d = read("slab_checks")
    xi = d["xi_Stefan"]
    close(sqrt(pi) * xi * exp(xi**2) * erf(xi), 2.66e22 / 1e24)
    close(d["wall_over_tauD"], 1 / (4 * xi**2))
    close(d["mid_over_tauD"], 1 / (16 * xi**2))
    print(f"Sharp-front reference at wall: {d['wall_over_tauD']:.6f} tau_D")
    compare_front(d)
    rt = 8.314462618 * d["T_K"] / 1000
    capture = 1e12 * exp(-4.5 / rt)
    close(capture, d["kappa_per_s"])
    seconds = 20.5 * d["tau_D_s"]
    print(f"20.5 tau_D = {seconds:.3f} s at capture rate {capture:.6g}/s")
    for energy in (43.0, 100.0):
        print(f"  Eb={energy:g} kJ/mol, 1/lambda = {exp(energy / rt) / capture:.6g} s")
    experiment = read("phase_diagrams")["exp2_trap_damage"]
    original = experiment["Eb_kJ"]
    idx = experiment["t_facs"].index(10)
    strict_window = window(
        experiment["cL_mid_by_time"][idx],
        experiment["th_mid_by_time"][idx],
        experiment["R"],
        original,
        1e-3,
    )
    if strict_window[4] != 41:
        raise ValueError("Unexpected number of weights passing the larger margin")
    if [(r["cells"], r["late_step_over_tauD"]) for r in d["runs"]] != [
        (200, 0.05),
        (200, 0.025),
        (400, 0.025),
    ]:
        raise ValueError("Missing a mesh or time-step comparison")
    for run in d["runs"]:
        t = d["times_over_tauD"]
        k = t.index(20.5)
        for direction, sign in [("ingress", -1), ("degas", 1)]:
            c = {r["Eb_kJ_mol"]: r["cL_mid"][k] for r in run[direction]}
            print(
                f"  {direction}, N={run['cells']}, step={run['late_step_over_tauD']}: "
                f"C(43)={c[43]:.8g}, C(100)={c[100]:.8g}"
            )
            if not sign * (c[43] - c[100]) > 0:
                raise ValueError("Failed matched comparison")
        rows = run["ingress"]
        energies = [r["Eb_kJ_mol"] for r in rows]
        if len(energies) != 86 or len(set(energies)) != 86 or energies != sorted(energies):
            raise ValueError("Expected 86 distinct energies in increasing order")
        for i, summary in enumerate(run["benign"]):
            y = [r["cL_mid"][i] for r in rows]
            close(summary["t_over_tauD"], t[i])
            close(summary["best"], min(y))
            close(summary["best_Eb_kJ_mol"], energies[y.index(min(y))])
            close(summary["at_0"], y[0])
            close(summary["at_100"], y[-1])
            close(summary["gain_over_100"], y[-1] - min(y))
        ref = energies.index(d["Eb_buf_kJ_mol"])
        print(f"  C(Eq. 49 minimum) at 20.5 = {rows[ref]['cL_mid'][k]:.8f}")
        trial_values = [rows[energies.index(e)]["cL_mid"][k] for e in (30, 35, 40)]
        print("  C at 30, 35 and 40 kJ/mol at 20.5 =", *[f"{v:.6f}" for v in trial_values])
        c = [r["cL_mid"][t.index(10.0)] for r in rows]
        th = [r["theta_T_mid"][t.index(10.0)] for r in rows]
        affine_check(
            f"N={run['cells']}, step={run['late_step_over_tauD']}",
            c,
            th,
            d["N_T"] / d["C_env"],
            energies,
        )
        for example in run["examples_at_10"]:
            values = [
                u + example["wT"] * (d["N_T"] / d["C_env"]) * v for u, v in zip(c, th, strict=True)
            ]
            close(example["best_Eb_kJ_mol"], energies[values.index(min(values))])
            close(example["best"], min(values))
            close(example["at_0"], values[0])
            close(example["at_100"], values[-1])
        common = [energies.index(e) for e in original]
        for w in run["windows_at_10"]:
            recomputed = window(c, th, d["N_T"] / d["C_env"], energies, w["margin"])
            for key, value in zip(
                ("first", "last", "Eb_at_first", "Eb_at_last", "count"), recomputed, strict=True
            ):
                close(w[key], value)
            # Vary only the energy grid while holding the trajectory resolution fixed.
            restricted = window(
                [c[j] for j in common],
                [th[j] for j in common],
                d["N_T"] / d["C_env"],
                original,
                w["margin"],
            )
            for index in (0, 1, 4):  # first and last passing weights and count
                close(restricted[index], recomputed[index])
                if w["margin"] == 1e-3:
                    close(recomputed[index], strict_window[index])
            print(
                f"  68-energy subset at margin {w['margin']:g}: {restricted[4]} weights, "
                f"{restricted[0]:.7f} to {restricted[1]:.7f}"
            )
        print(
            f"N={run['cells']}, step={run['late_step_over_tauD']}: "
            f"best at 20.5 tau_D = {run['benign'][k]['best_Eb_kJ_mol']} kJ/mol"
        )


def compare_closed():
    """Recompute the two examples in §5.4 in units of the fixed inventory."""
    data = read("phase_diagrams")["exp5_closed_theorems"]
    rt = 8.314462618 * 300 / 1000
    h = 4.96e24
    n, m = 8.46e28 / h, 1e25 / h
    v, kv = 5e24 / h, exp(30 / rt)

    def damage(e):
        # Bisection in u=C_L/H for the fixed and the tunable family.
        k = exp(e / rt)
        lo, hi = 0.0, 1.0
        for _ in range(80):
            u = (lo + hi) / 2
            q = m * k * u / (n + (k - 1) * u)
            if u + q + v * kv * u / (n + (kv - 1) * u) < 1.0:
                lo = u
            else:
                hi = u
        return u + 0.5 * q

    row = next(
        r
        for r in data["two_trap_additive"]
        if (r["NV"], r["EbV_kJ"], r["wV"], r["wT"]) == (5e24, 30, 0, 0.5)
    )
    grid = [damage(j / 2) for j in range(201)]
    close(row["Eb_min_kJ"], grid.index(min(grid)) / 2)
    close(row["dmg_min"], min(grid))
    u = (sqrt(v * kv * n) - n) / (kv - 1)
    q = 1 - u - v * kv * u / (n + (kv - 1) * u)
    eb = rt * log(((n - u) / u) * q / (m - q))
    close(row["Eb_anal_stat_kJ"], eb)
    close(damage(eb), u + q / 2)
    print(
        f"Two families at fixed inventory: stationary value {eb:.6f} kJ/mol, "
        f"sample minimum at {row['Eb_min_kJ']} kJ/mol"
    )

    # For the competing thresholds the crossing is at C_T/H = 5/7.
    q = 5 / 7
    u = 1 - q
    eb = rt * log(((n - u) / u) * q / (m - q))
    tests = read("verification_tables")
    close(tests["check8_two_mode_formula_kJ"], eb)
    close(tests["check8_two_mode_num_kJ"], eb, 1e-7)
    print(f"Competing thresholds at fixed inventory: {eb:.6f} kJ/mol")


if __name__ == "__main__":
    compare_reference()
    compare_controls()
    compare_sweeps()
    compare_closed()

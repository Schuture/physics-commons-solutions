#!/usr/bin/env python3
"""Audit the saved numerical data without running either wave solver.

Uses only Python's standard library. Recomputes both-channel sums, the
Schwarzschild Simpson integrals from individual T values, and summary rows.
The flux residuals and precision changes are stored before rounding the
amplitudes. To regenerate them, run verify_pc006921.py, then verify_ode.py.
"""

import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def near(got, expected, rel=2e-12, abs_tol=1e-14):
    require(
        math.isclose(got, expected, rel_tol=rel, abs_tol=abs_tol),
        f"{got} differs from {expected}",
    )


def schwarzschild(data):
    rows = data["mst_checks"]
    require(len(rows) == 16, "MST benchmark count")
    for r in rows:
        near(float(r["T"]) + float(r["R"]), 1)
        require(0 <= float(r["abs_R_plus_T_minus_1"]) < 1e-20, "MST flux residual")
    print(
        f"16 MST benchmarks. Max flux residual "
        f"{max(float(r['abs_R_plus_T_minus_1']) for r in rows):.3g}"
    )
    rows = data["rw_vs_mst"]
    require(len(rows) == 12, "RW vs MST comparison count")
    for r in rows:
        near(r["T_rw"], float(r["T_mst"]), rel=1e-8, abs_tol=0)
        near(abs(r["T_rw"] / float(r["T_mst"]) - 1), r["rel_diff"], abs_tol=1e-15)
    print(f"12 RW/MST comparisons. Max relative difference {max(r['rel_diff'] for r in rows):.4g}")

    modes = {(0, 0): 4, (0, 1): 1 / 9, (-1, 1): 4 / 9, (-2, 2): 4 / 225}
    require(len(data["lowfreq_checks"]) == len(modes), "Schwarzschild low-frequency count")
    for group in data["lowfreq_checks"]:
        c = modes[group["s"], group["l"]]
        near(float(group["c_lo"]), c, rel=1e-11)
        require(
            [float(r["eps"]) for r in group["rows"]] == [0.01, 0.003, 0.001, 0.0001],
            "low-frequency grid",
        )
        for r in group["rows"]:
            expected = 1 + float(r["eps"]) * float(r["NLO_coeff_over_eps"])
            near(float(r["Gamma_over_LO"]), expected, rel=1e-11)

    print("\nSchwarzschild. I(E) is the integral up to E. B(E) bounds the remaining tail.")
    print("s l E | h=0.05 | h=0.025 | I(E) | B(E) | I(E)+B(E)")
    max_refine = 0
    for (s, ell), c in modes.items():
        rec = data["dispersion_schwarzschild"][f"s={s},l={ell}"]
        near(rec["c_lo"], c)
        low = rec["Gamma_1_to_320_step_1_over_160"]
        high = rec["Gamma_324_to_1920_step_4_over_160"]
        require((len(low), len(high)) == (320, 400), "RW grid size")
        T = dict(zip(range(1, 321), low))
        T.update(zip(range(324, 1921, 4), high))
        require(all(0 < t <= 1 + 1e-7 for t in T.values()), "RW flux range")
        n = 2 * ell + 2
        f = {k: 2 * t / (c * (k / 160) ** n) for k, t in T.items()}
        f[0] = 2.0

        def integrate(i, j, d):
            # Sum each two-panel quadratic separately.
            require((j - i) % (2 * d) == 0, "unpaired Simpson panel")
            return (
                math.fsum(f[k] + 4 * f[k + d] + f[k + 2 * d] for k in range(i, j, 2 * d)) * d / 480
            )

        require([r["eps_cut"] for r in rec["table"]] == [2, 4, 8, 12], "cutoffs")
        for row in rec["table"]:
            e = row["eps_cut"]
            trunc = integrate(0, 320, 1) + integrate(320, 160 * e, 4)
            bound = 2 / (c * (n - 1) * e ** (n - 1))
            for key, step in (("I_h100", 16), ("I_h050", 8), ("I_h025", 4)):
                near(row[key], integrate(0, 160 * e, step))
            near(row["I_low_h0125"], integrate(0, 320, 2))
            near(row["I_low_h00625"], integrate(0, 320, 1))
            near(row["I_high_h025"], integrate(320, 160 * e, 4))
            near(row["I_trunc"], trunc)
            near(row["tail_Gamma1"], bound)
            near(row["I_plus_tail"], trunc + bound)
            near(
                row["diff_low_0125_00625"],
                abs(integrate(0, 320, 1) - integrate(0, 320, 2)),
                abs_tol=1e-13,
            )
            print(
                f"{s:2d} {ell} {e:2d} | {row['I_h050']:.8f} | {row['I_h025']:.8f} | "
                f"{trunc:.8f} | {bound:.8g} | {trunc + bound:.8f}"
            )
        print(
            f"  I(2) at h=0.0125: {row['I_low_h0125']:.8f}, "
            f"change to h=0.00625: {row['diff_low_0125_00625']:.3g}"
        )
        # On [2,12] split Gamma = 1 - (1-Gamma). Integrate the power
        # law for Gamma=1 exactly. Only the small residual needs Simpson.
        # Use all signed residuals, including the roundoff above unity.
        low_row, high_row = rec["table"][0], rec["table"][-1]
        unit = low_row["tail_Gamma1"] - high_row["tail_Gamma1"]
        deficit = {k: 2 * (1 - T[k]) / (c * (k / 160) ** n) for k in range(320, 1921, 4)}
        integral_deficit = (
            math.fsum(deficit[k] + 4 * deficit[k + 4] + deficit[k + 8] for k in range(320, 1920, 8))
            / 120
        )
        split = low_row["I_trunc"] + unit - integral_deficit
        excess = high_row["I_trunc"] - split
        # The difference must be exactly the Simpson bias for the unit term
        # up to floating-point arithmetic, independent of the measured T.
        powers = [2 / (c * (2 + i / 40) ** n) for i in range(401)]
        approx_unit = (
            math.fsum(powers[i] + 4 * powers[i + 1] + powers[i + 2] for i in range(0, 400, 2)) / 120
        )
        near(excess, approx_unit - unit, abs_tol=5e-14)
        print(
            f"  I(12) with analytic unit term: {split:.10f}, "
            f"raw minus split: {excess:.4g}, max T-1 above cutoff 2: {max(high) - 1:.3g}"
        )
        require(
            [r["eps"] for r in rec["refinement"]] == [0.00625, 0.025, 0.1, 0.5, 1, 2, 4, 8, 12],
            "RW refinement grid",
        )
        for r in rec["refinement"]:
            rel = abs(r["T_refined"] / T[round(160 * r["eps"])] - 1)
            near(rel, r["rel_change"], abs_tol=1e-15)
            max_refine = max(max_refine, rel)
    print(f"36 RW refinements. Max relative change {max_refine:.4g}")


def kerr(data):
    low = data["check_2411_eq22"]
    require([r["m"] for r in low] == [-2, -1, 0, 1, 2], "Kerr low-frequency modes")
    for r in low:
        near(float(r["T_mst"]) / float(r["T_2411"]), float(r["ratio"]), rel=1e-9)
    print("\nKerr low-frequency ratios in increasing m:", *(r["ratio"] for r in low))
    cases = data["symmetric_positivity_checks"]
    expected = {
        (0, 1, 1, "0.8"),
        (0, 1, 1, "0.95"),
        (-1, 1, 1, "0.8"),
        (-2, 2, 2, "0.8"),
        (-2, 2, 1, "0.8"),
        (-2, 2, 2, "0.95"),
    }
    fractions = [0.2, 0.5, 0.85, 0.99, 1.01, 1.25]
    all_rows, refinements = [], []
    print("\nKerr at epsilon/epsilon_c = 0.50")
    print("s l m chi | T_+ | T_- | sum | min over 6 samples")
    for case in cases:
        key = (case["s"], case["l"], case["m"], case["chi"])
        require(key in expected, "unexpected/duplicate Kerr mode")
        expected.remove(key)
        s, ell, m, q_text = key
        q = float(q_text)
        ec = m * q / (1 + math.sqrt(1 - q * q))
        near(float(case["eps_c"]), ec)
        require([float(r["frac"]) for r in case["rows"]] == fractions, "frequencies")
        minimum = min(float(r["T_sum"]) for r in case["rows"])
        for row in case["rows"]:
            frac = float(row["frac"])
            near(float(row["eps"]), frac * ec)
            p, n = float(row["T_p"]), float(row["T_m"])
            near(p + n, float(row["T_sum"]), rel=5e-12, abs_tol=1e-19)
            require(n > 0 and p * (frac - 1) > 0, "Kerr channel signs")
            require(row["pos"] == (p + n > 0), "sum sign")
            require(0 <= float(row["err_max"]) < 1e-20, "Kerr flux residual")
            if frac in (0.50, 1.25):
                fine = row["refinement"]
                for name in ("err_max", "abs_change_sum", "max_rel_change_T"):
                    require(0 <= float(fine[name]) < 1e-20, f"Kerr refinement {name}")
                refinements.append(fine)
            if frac == 0.5:
                print(f"{s:2d} {ell} {m} {q} | {p:.8g} | {n:.8g} | {p + n:.8g} | {minimum:.6g}")
            all_rows.append(row)
        require(case["all_pos"] == all(t["pos"] for t in case["rows"]), "mode sign")
    require(not expected, "missing Kerr cases")
    print(f"{sum(r['pos'] for r in all_rows)}/{len(all_rows)} sampled pair sums positive")
    print(f"Min sum {min(float(r['T_sum']) for r in all_rows):.8g}")
    print(f"Max flux residual {max(float(r['err_max']) for r in all_rows):.5g}")
    print(
        f"{len(refinements)} refinements. Max absolute sum change "
        f"{max(float(r['abs_change_sum']) for r in refinements):.5g}"
    )


def ode_comparison(mst, ode):
    reference = {
        (g["s"], g["l"], g["m"], g["chi"], row["frac"]): row
        for g in mst["symmetric_positivity_checks"]
        for row in g["rows"]
    }
    require(
        [run["settings"] for run in ode]
        == [
            dict(order=24, far=25, rtol=2e-12, nang=20),
            dict(order=32, far=28, rtol=1e-13, nang=28),
        ],
        "two ODE settings",
    )
    for run in ode:
        seen = set()
        rel_errors, sum_errors = [], []
        for obs in run["rows"]:
            key = tuple(obs[k] for k in ("s", "l", "m", "chi", "frac"))
            require(key in reference and key not in seen, "ODE sample grid")
            seen.add(key)
            target = reference[key]
            rel = max(abs(obs[k] / float(target[k]) - 1) for k in ("T_p", "T_m"))
            diff = abs(obs["T_p"] + obs["T_m"] - float(target["T_sum"]))
            near(rel, obs["rel_error_max"], abs_tol=1e-15)
            near(diff, obs["abs_error_sum"], abs_tol=1e-15)
            require(rel < 1e-8 and diff < 1e-8, "ODE and MST disagreement")
            rel_errors.append(rel)
            sum_errors.append(diff)
        require(seen == reference.keys(), "missing ODE sample")
        print(
            f"ODE order {run['settings']['order']}: max relative T difference "
            f"{max(rel_errors):.5g}, max absolute sum difference {max(sum_errors):.5g}"
        )


def schwarzschild_ode(rw, ode):
    records = rw["dispersion_schwarzschild"]
    seen = set()
    for group in ode:
        key = f"s={group['s']},l={group['l']}"
        require(key in records and key not in seen, "Schwarzschild direct integration modes")
        seen.add(key)
        near(group["c_lo"], records[key]["c_lo"])
        require(group["eps_edges"] == [0, 0.25, 0.5, 0.75, 1, 1.5, 2], "GL boundaries")
        ref = records[key]["table"][0]["I_trunc"]
        require([r["n"] for r in group["runs"]] == [10, 16], "Gauss-Legendre orders")
        for run in group["runs"]:
            require(len(run["panels"]) == len(group["eps_edges"]) - 1, "GL panels")
            near(run["I_2"], math.fsum(run["panels"]))
        first, second = (r["I_2"] for r in group["runs"])
        require(abs(second - ref) < 1e-5, "direct quadrature and RW disagree")
        print(
            f"Direct I(2) {key}: n=10 {first:.11f}, n=16 {second:.11f}, "
            f"change {abs(first - second):.3g}, difference from Simpson {abs(second - ref):.3g}"
        )
    require(seen == records.keys(), "missing Schwarzschild ODE modes")


def spectral(data):
    for dps in (50, 80):
        r = data[f"dps_{dps}"]
        for k, row in enumerate(r["fixed_constant"]):
            w = float(row["w"])
            expected = math.log((100 - w * w) / (w * w))
            near(float(row["re"]), expected)
            near(float(r["naive_onshell"][k]["re_over_w"]), expected)
            near(
                float(r["s_channel_only"][k]["re_minus_static_over_w"]),
                math.log((10 - w) / w),
            )
            near(
                float(r["symmetric_linear"][k]["re_minus_static_over_w2"]),
                -2 * math.atanh(w / 10) / w,
            )
        near(float(r["ghost_LO"]["I_pos"]), 10 * math.sqrt(2 / math.e))
        near(float(r["ghost_LO"]["I_neg"]), 10 * math.sqrt(2 / math.e))
        near(float(r["ghost_NLO_s0"]["a2"]), 2 / 100 + 2 * math.sqrt(math.pi) / 10)
        near(float(r["detailed_balance_pair"]["I_pair"]), 10 * math.sqrt(math.pi))
        near(float(r["derivative_p1"]["eucl_num"]), -math.pi * 10 * 0.37 / 10.37)
        near(
            float(r["derivative_p1"]["kerr_corot_Re_chi0"]),
            -math.pi * 10 * 0.25 / 100.25,
        )
        bump = r["below_threshold_caveat"]
        near(
            float(bump["Im_chi_025"]),
            math.pi * (0.25 * math.exp(-(0.25**2) / 100) - float(bump["A_sol"])),
            rel=6e-12,
        )
        zeros = [
            r["ghost_LO"]["chi_0"],
            r["ghost_NLO_s0"]["chi_0"],
            r["derivative_p1"]["diff"],
            r["half_int_positive"]["leading_real_coeff"],
            r["detailed_balance_pair"]["diff"],
            bump["chi_0"],
        ]
        largest = max(abs(float(t)) for t in zeros)
        require(largest < 1e-35, "model zero residuals")
        print(
            f"{dps} digits. Largest model residual {largest:.4g}, "
            f"A = {bump['A_sol']}, Im chi(0.25) = {bump['Im_chi_025']}"
        )


if __name__ == "__main__":
    part123 = json.loads((HERE / "results.json").read_text(encoding="utf-8"))
    schwarzschild(part123)
    part45 = json.loads((HERE / "results_part4_5.json").read_text(encoding="utf-8"))
    kerr(part45["kerr"])
    ode = json.loads((HERE / "results_ode.json").read_text(encoding="utf-8"))
    ode_comparison(part45["kerr"], ode["kerr"])
    schwarzschild_ode(part123, ode["schwarzschild"])
    spectral(part45["spectral_tests"])
    print("Saved-data consistency checks passed.")

"""Read-only checks of the reported numbers against the deposited data.

Run after the files are generated. This checks transcription and the stated
norm conventions. It does not replace the proofs or simulate the systems.
Requires only the standard library.
"""

import json
import math
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent


def load(name):
    return json.loads((HERE / name).read_text())


def tables():
    groups = []
    for block in (HERE / "solution.md").read_text().split("\n\n"):
        lines = block.strip().splitlines()
        if len(lines) > 1 and lines[1].startswith("|---"):
            groups.append([[x.strip() for x in line.strip().strip("|").split("|")]
                           for line in lines[2:] if line.startswith("|")])
    return groups


def agrees(cell, value):
    # Compare within half a unit of the last digit, including scientific notation.
    s = cell.strip("$ ").replace(" ", "")
    s = re.sub(r"\\times10\^\{(-?\d+)\}", r"e\1", s)
    base, _, exponent = s.partition("e")
    digits = len(base.partition(".")[2])
    absolute = 0.500001 * 10**(int(exponent or 0) - digits)
    if not digits and not exponent:
        absolute = 1e-10
    if abs(value) < 1e-13 and 0 < abs(float(s)) < 1e-13:
        # Last digits of the machine-precision fit vary with LAPACK.
        return True
    return abs(float(s) - value) <= absolute


def check_numbers():
    pulse = load("pulse_windows.json")
    lattice = load("lattice_windows.json")
    main = load("theorem1_2_data.json")
    supplement = load("theorem1_2_supp.json")
    fit = load("theorem3a_exact.json")
    fine = load("theorem3c_fine.json")
    cert = load("certificates.json")
    result = load("result.json")
    reported = tables()
    expected = []
    four = pulse["review_case"]
    rk = four["convergence"]
    expected.append([[r[k] for k in ("Nt", "rk4_symmetric_hann_over_weight_sum",
                                      "rk4_symmetric_hann_over_Nt", "rk4_bin_error_norm_at_same_window")]
                     for r in rk])
    scan = []
    for section in ("off_grid_scan", "commensurate_scan"):
        pulses = pulse[section]
        for window in ("continuous_hann", "symmetric_hann"):
            rows = [x for x in pulses["rows"] if x["window"] == window]
            assert len({(r["eps"], r["E0"], r["n"]) for r in rows}) == 30
            pair = max(r["pair"] for r in rows)
            individual = max(max(r["LL1"], r["LL2"]) for r in rows)
            assert pair == pulses["maxima"][window]["L12"]
            assert individual == pulses["maxima"][window]["max_individual"]
            scan.append([pulses["omega"], None, pair, individual])
    expected.append(scan)
    pairs = []
    for run in ("four_cycle", "ten_cycle"):
        for r in lattice[run]["rows"]:
            for n, b in r["bins"].items():
                x = [t for z in b["raw_xy_re_im"] for t in z]
                y = [t for z in b["linear_xy_re_im"] for t in z]
                assert math.isclose(math.hypot(*x), b["raw_norm"], abs_tol=1e-15)
                assert math.isclose(math.hypot(*y), b["linear_norm"], abs_tol=1e-15)
                error = math.dist(x, y)
                assert math.isclose(error, b["residual_norm"], abs_tol=1e-15)
                if n == "2" and run == "four_cycle":
                    pairs.append([r["q"], math.hypot(*x), error, r["q"]*error])
    expected.append(pairs)
    runs = main["hofstadter_q_scaling"]["runs"]
    strong = []
    for r in runs:
        q, v = r["q"], r["nu"]
        if q in (16, 32) or (q, v) in ((8, 2), (24, 2), (24, -2)):
            strong.append([q, v, r["C_fhs"], r["gap"], r["time_err_vs_kohn"]]
                          + [r["harmonics"][n] for n in ("1", "2", "3", "5", "7")])
    expected.append(strong)
    expected.append([[r["q"], r["gap"], r["time_err"]]
                     + [r["harmonics"][n] for n in ("1", "2", "3", "5")]
                     for r in supplement["asymptotic_hofstadter_nu2"]["rows"]])
    stack = main["decoupled_stack"]
    ratios = []
    for r in stack["rows"]:
        if r["q"] != 32:
            continue
        j = [r["nu"], r["C_total"]]
        for n in ("1", "3", "5", "7"):
            hn = next((z["harmonics"][n] for z in runs if z["q"] == 32 and z["nu"] == r["nu"]), 0.)
            value = hn/stack["H0_harmonics"][n]
            assert math.isclose(value, r["rel_diff_vs_H0"][n], abs_tol=1e-12)
            j.append(value)
        ratios.append(j)
    expected.append(ratios)
    expected.append([[24, 240, fit["final_residual_l2_2x2"]]]
                    + [[k, t, fit[f"fine_grid_Nk{k}_Nt{t}_residual_l2"]]
                       for k, t in ((24, 480), (36, 240), (36, 480))])
    examples = []
    for r in fine["rows"]:
        h = r["harmonics"]
        examples.append([None, r["C"], r["gap"], r["W"]]
                        + [h[n]["CD_tot"] for n in ("3", "5", "7")]
                        + [h[n]["I_LP"] for n in ("3", "5")])
    expected.append(examples)
    expected.append([[None, r["Nk"], r["harmonics"]["5"]["CD_tot"], r["harmonics"]["5"]["I_LP"]]
                     for r in fine["refinements"]])

    # Also check the normalized versus unnormalized Hann values and result.json.
    assert math.isclose(cert["pulse"]["four_cycle"]["four_cycle_n2_norm"],
                        four["continuous_Hann_L12_n2"], rel_tol=1e-13)
    for r in rk:
        nt = r["Nt"]
        assert math.isclose(r["rk4_symmetric_hann_over_Nt"],
                            r["rk4_symmetric_hann_over_weight_sum"]*(nt-1)/(2*nt),
                            rel_tol=1e-12)
    r600 = next(r for r in rk if r["Nt"] == 600)
    case = result["review_example"]
    values = [
        ("RK4_norm_hann_over_weight_sum", r600["rk4_symmetric_hann_over_weight_sum"]),
        ("RK4_norm_hann_over_Nt", r600["rk4_symmetric_hann_over_Nt"]),
        ("continuous_norm_hann_over_weight_integral", four["continuous_Hann_L12_n2"]),
        ("exact_sampled_norm_hann_over_weight_sum", r600["exact_samples_symmetric_hann_over_weight_sum"]),
        ("q1024_raw_norm", pairs[-1][1]), ("q1024_vector_error", pairs[-1][2]),
    ]
    for k, value in values:
        assert agrees(str(case[k]), value), (k, case[k], value)
    assert cert["fit"]["gap_path_lower_decimal"] > 1
    assert len(expected) == len(reported), (len(expected), len(reported))
    errors = []
    count = 0
    for i, (report, computed) in enumerate(zip(reported, expected), 1):
        assert len(report) == len(computed), (i, len(report), len(computed))
        for j, (row, vals) in enumerate(zip(report, computed), 1):
            assert len(row) == len(vals), (i, j, row, vals)
            for k, (cell, v) in enumerate(zip(row, vals), 1):
                if v is not None:
                    count += 1
                    if not agrees(cell, v):
                        errors.append(f"table {i} row {j} column {k}: {cell} vs {v}")
    if errors:
        raise AssertionError("\n".join(errors))
    print(f"Checked {count} numeric cells in {len(reported)} tables, vector norms and result.json.")


if __name__ == "__main__":
    check_numbers()

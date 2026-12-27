"""Compare the printed numerical tables with the supplied (archived) JSON.

Run on the posted files before regenerating any data. A solver rerun may
change the last displayed digits across platforms. For convergence and
balance checks with tolerances use verify_results.py instead.
"""

from itertools import groupby

from verify_results import AN, CH, NET, CASES, ROOT, high_metrics, load, point, require


def main():
    markdown = (ROOT / "solution.md").read_text()
    tables = [
        [list(map(str.strip, line.strip("|").split("|"))) for line in lines][2:]
        for is_table, lines in groupby(markdown.splitlines(), lambda s: s.startswith("|"))
        if is_table
    ]
    require(
        [len(t) for t in tables[:-1]] == [6, 3, 9, 6, 6, 8, 4, 2, 4, 5], "unexpected table structure"
    )
    checks = 0

    def check_row(table, idx, values, skip=1):
        nonlocal checks
        strings = [
            k.strip().replace("−", "-").strip("*")
            for cell in tables[table][idx][skip:]
            for k in cell.split(" / ")
        ]
        require(len(values) == len(strings), f"row length mismatch in table {table + 1}, row {idx + 1}")
        for value, s in zip(values, strings):
            digits = len(s.split(".")[-1]) if "." in s else 0
            loss = abs(value - float(s)) * 10**digits
            checks += 1
            require(loss <= 0.500001, f"table {table + 1} row {idx + 1}, printed {s} vs data {value}")

    # Both low-current sequences and the three high-current tables.
    sweep = load("validation_steady")["hydrated_50um"]["rows"][2:]
    for j, r in enumerate(sweep):
        check_row(0, j, [r[k] for k in ("i_mA_cm2", AN, "F_w_CH_tot_mmol", NET, "MEA_rate_mmol")], 0)
    for j, r in enumerate(load("crossing_check")["runs"]):
        h = {q["i_mA_cm2"]: q["at"]["2400s"] for q in r["holds"]}
        check_row(1, j, [h[x][AN] for x in (50, 60, 100, 130)] + [h[130][CH], h[120][NET], h[130][NET]])
    base = load("high_current_50um_8M")
    for j, r in enumerate(base["rows"] + [base["alternate_grading"]]):
        check_row(2, j, [r["at"]["600s"][k] for k in (AN, CH, "net_mmol", NET)])
    for j, name in enumerate(CASES):
        v = high_metrics(load("high_current_" + name))
        check_row(3, j, v["last_fa"] + v["last_net"])
        check_row(
            4,
            j,
            [v["end"][k] for k in (AN, CH, "net_mmol", "stoich_w_mmol", NET, "K_max_M", "ions_max_M")],
        )

    # Original and preconditioned starts, layer budgets and sampling intervals.
    step = load("step_budget")
    old = step["original_1ms"].copy()
    old["diff_an"] = old["F_an"] - old["EOD_an"]
    hold = step["held_step"]
    for j, r in enumerate(
        [step["initial_start"]["up"][0], old, hold["before"]]
        + [point(hold["up"], t) for t in (0, 0.001, 0.1, 1.0, 300.0)]
    ):
        check_row(
            5, j, [r[k] for k in ("diff_an", "F_an", "F_CH", "R5", "R12", "CT", "reaction", "rate_MEA")]
        )
    r = point(hold["up"], 0.001)
    for j, (layer, source) in enumerate(
        [("M", r["reaction_M"]), ("CL", r["reaction_CL"]), ("DM", 0), ("MEA", r["reaction"])]
    ):
        rate = r["rate_" + layer]
        check_row(6, j, [rate - source, source, rate])
    for j, case in enumerate(["held_step", "held_step_finer"]):
        for v, string in zip(step[case]["tau90_brackets_s"].values(), tables[7][j][1:]):
            a, b = map(float, string.split("–"))
            require(a <= v[0] < v[1] <= b, f"bracket {a} to {b} fails to contain {v}")
            checks += 2

    # Pulse windows and the earlier mesh test.
    p = load("transients_protocols")["P3_marufu2026"]
    for j, name in enumerate(["const_200", "pulse_200_100", "pulse_200_50", "pulse_200_20"]):
        tr = p[name]["trajectory"]
        peaks = [
            max(y for t, y in zip(tr["t_s"], tr["s_CL_avg"]) if 3600 * i < t <= 3600 * i + 900)
            for i in range(1, 5)
        ]
        check_row(8, j, [max(peaks), max(tr["F_w_CH_liq_mmol"]), max(tr["M_L_CH_uL_cm2"])])
    for j, r in enumerate(load("convergence")["spatial"]):
        check_row(
            9,
            j,
            [r["dx_CL_min_um"]] + [r["at"]["300s"][k] for k in (AN, CH, "s_CL_avg", "N_CO2_MCL_mmol")],
        )
    readme = ROOT / "README.md"
    if readme.exists():
        rm_tables = [
            [list(map(str.strip, line.strip("|").split("|"))) for line in lines][2:]
            for is_table, lines in groupby(readme.read_text().splitlines(), lambda s: s.startswith("|"))
            if is_table
        ]
        require(len(rm_tables) == 1 and len(rm_tables[0]) == 2, "unexpected README.md table structure")
        for j, case in enumerate(["held_step", "held_step_finer"]):
            for v, string in zip(step[case]["tau90_brackets_s"].values(), rm_tables[0][j][1:]):
                a, b = map(float, string.split("–"))
                require(a <= v[0] < v[1] <= b, f"README bracket {a} to {b} fails to contain {v}")
                checks += 2
    print("Checked printed values and sampling bounds against archived data:", checks)


if __name__ == "__main__":
    main()

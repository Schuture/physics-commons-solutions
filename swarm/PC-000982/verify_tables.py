"""Check the nine solution tables against the saved data, using the standard library.

This is a transcription and rounding check. Use verify_revision.py --ode to
evaluate the physical response and to run different phase averages.
"""
import json
import math
from pathlib import Path
import re

BASE = Path(__file__).resolve().parent


def read(name):
    return json.loads((BASE / "data" / (name + ".json")).read_text())


def numbers(line):
    """Parse the decimal and scientific notation used in the Markdown tables."""
    line = line.replace("−", "-").replace(r"{:}", ":").replace(r"\to", " ")
    line = re.sub(r"^(\|\s*\d),(\d{3}\s*\|)", r"\1\2", line)
    line = re.sub(r"\\times10\^\{(-?\d+)\}", r"e\1", line)
    line = re.sub(r"10\^\{(-?\d+)\}", r"1e\1", line)
    return re.findall(r"(?<![A-Za-z])[-+]?\d+(?:\.\d*)?(?:e-?\d+)?", line)


def check_rounding(label, lines, expected):
    if len(lines) != len(expected):
        raise ValueError(f"{label} has {len(lines)} rows, expected {len(expected)}.")
    count = 0
    for index, (line, row) in enumerate(zip(lines, expected), 1):
        cells = numbers(line)
        if len(cells) != len(row):
            raise ValueError(f"{label}, row {index}: check the numeric cells in {line}")
        for column, (literal, value) in enumerate(zip(cells, row), 1):
            mantissa, _, exponent = literal.partition("e")
            decimals = len(mantissa.partition(".")[2])
            unit = 10.**(int(exponent or "0") - decimals)
            if not math.isfinite(value) or abs(float(literal)-value) > .500001*unit:
                raise ValueError(f"{label}, row {index}, column {column}: "
                                 f"printed {literal}, calculated {value:.14g}")
            count += 1
    return count


def calculated_tables():
    quad = read("quadrature_checks")
    yield "Quadrature", [
        [r["n"], r["rel"]["Phi1_0"], r["rel"]["Phi1_2"], r["err_k0"], r["err_k2"]]
        for r in quad]

    conv = read("kerr_sn_convergence")["kerr_e2_conv"]
    yield "Eccentric flux", [
        [x["l_max"], 1.e4*x["dE_tot2"], y["e_probe"], 1.e4*y["dE_tot2"]]
        for x, y in zip(conv["l_max"], conv["e_probe"])]

    science = read("pc000982_science_results")
    yield "Schwarzschild phases", [
        [r["r_i"], r["r_f"], r["eps"], r["dPhi1_1pat1"], r["dPhi1_quad"]]
        for r in science["benchmark_wasabi_1pat1"][::2]]

    kerr = science["kerr_1pa_kernels_and_targets"]
    circ = []
    for spin, row in kerr.items():
        year = row["circular_window_check"]["one_year"]
        circ.append([float(spin), year["p_i"], row["p_f"], year["S_fixed_time"],
                     year["S_fixed_pf"], 100*year["abs_delta_F1_over_F0"]])
    yield "Fixed duration", circ

    grid = read("circular_convergence")["comparison"]
    keyed = {a: {(r["n"], r["l_max"]): r["allowed_percent"]
                 for r in data["tests"] if not r["log_flux"]} for a, data in grid.items()}
    yield "Grid refinement", [
        [n, lm, keyed["-0.9"][n, lm], keyed["0.9"][n, lm]]
        for n, lm in ((10,5), (19,5), (19,7), (19,9), (19,10))]

    columns = ("S_circ_leak_e2", "S_FE2", "S_FL2", "S_EL2_coh")
    yield "Eccentric response", [
        [float(spin), *[row["sensitivities_gw_rad"][c] for c in columns],
         row["dPhi_GW_horizon_ev"]] for spin, row in kerr.items()]

    jumps = read("resonance_checks")
    x, y = jumps["scalar"], jumps["vector"]
    yield "Action coefficients", [
        [r["eta"], *r["drift"], *s["drift"]]
        for r, s in zip(x["eta_sweep"], y["eta_sweep"])] + [
            [*x["extrapolated"], *y["extrapolated"]],
            [*x["total"], *y["total"]],
            [x["extrapolated_rel"], y["extrapolated_rel"]]]
    yield "Window refinement", [
        [L, *[r["controls"][f"window_{L}"]["window_rel"] for r in (x, y)]]
        for L in (8, 12)] + [
            [16, x["eta_sweep"][-1]["window_rel"], y["eta_sweep"][-1]["window_rel"]]]
    yield "Flux ranges", [
        [*map(int, r["resonance"].split(":")), r["p"], r["energy_percent"],
         r["energy_half_range_fraction"]] for r in science["resonance_2609_flux_ranges"]]


def main():
    solution = (BASE / "solution.md").read_text()
    tables = re.findall(r"(?:^\|.*\n)+", solution, re.MULTILINE)
    expected = list(calculated_tables())
    if len(tables) != len(expected):
        raise ValueError("Unexpected number of tables in solution.md.")
    count = sum(check_rounding(label, table.splitlines()[2:], rows)
                for table, (label, rows) in zip(tables, expected))
    print(f"All {count} numbers in {len(tables)} tables agree with the saved data.")


if __name__ == "__main__":
    main()

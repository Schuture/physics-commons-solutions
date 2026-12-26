"""Compare numeric table columns of solution.md with the archived JSON files.

Run this before regenerating the JSON on another system. Entries measuring
roundoff in particular can vary with the math libraries. This is a check of
the transcription and rounding, independent of the physics assertions.
"""
from decimal import Decimal
import json
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
SECTORS = ("1/2", "3/2")


def columns(row, names):
    return [row[key] for key in names.split()]


def references(a, b, c):
    """Yield the table index, number of label columns and numerical data.

    The partition and channel-slot tables at indices 1 and 3 are definitions.
    """
    yield 0, 1, [
        columns(row, "M_pi_over_M_N E_min E_max min_gap_sig_pi_in_Mpi2 "
                "min_gap_sig_2pi_in_Mpi2 max_M12_minus_thr_in_Mpi "
                "max_M13_minus_4Mpi_in_Mpi")
        + [max(row["max_overlap_N"], row["max_overlap_pi"])]
        for row in b["test1_cutoffs"]
    ]
    yield 2, 1, [
        columns(row["margins_in_Mpi2"], "P1 P2 P4 P5 P7 P8 P9")
        for row in b["test2_tree_2to3"]
    ]
    yield 4, 0, [
        columns(row, "l_max max_err_lstar_le_1 max_err_full")
        for row in a["test3_wigner_and_bilinears"]["D0_unitarity_convergence"]
    ]
    conversion = []
    optics = []
    for sector in SECTORS:
        record = b["test3_spectator_conversion"][sector]
        trials = record["trials"]
        conversion.append([
            record["err_block_formula"],
            max(max(t["err_22_23_32_33"]) for t in trials),
            max(t["err_det_relative"] for t in trials),
            min(t["err_no_regular_terms"] for t in trials),
            min(t["err_reuse_U"] for t in trials),
        ])
        record = b["test4_summed_unitarity"][sector]
        optics.append(columns(record["standard"], "rel_full rel_connected")
                      + columns(record["controls"], "swap_LR omit_switch_cut "
                                "replace_thirds only_N"))
    yield 5, 1, conversion
    yield 6, 1, optics
    yield 7, 0, [
        columns(row, "N_r Re_T22 Im_T22 T_identity_abs abs_diff_vs_64")
        for row in b["test5_inteq_convergence"]
    ]
    waves = [{r["m_pi_L"]: r["err_with_PV"] for r in wave["scan"]}
             for wave in b["test7_ordered_PV"]]
    yield 8, 0, [[size, waves[0][size], waves[1][size]]
                 for size in (6, 10, 14, 40, 80, 160, 240)]
    yield 9, 1, [
        columns(b["test8_mixed_support"]["comparisons"][sector],
                "rel_reference rel_optical rel_double_count rel_optical_double_count")
        for sector in SECTORS
    ]
    yield 10, 0, [
        columns(row, "alpha_GeV_m2 n_max F_00 F_10 F_11 F_00_10 max_diff_vs_last")
        for row in c["test1_F2_convergence"]
    ]
    yield 11, 0, [
        columns(row, "l_max E_lab_with_lab_spin abs_diff")
        for row in c["test2_moving_frame_QC2"]
    ]
    yield 12, 0, [
        [row["c23_GeV_m2"], *row["levels_GeV"], row["splitting_MeV"]]
        for row in c["test4_I12_avoided_crossing"]["scan"]
    ]


def matches(cell, value):
    number = re.sub(r"\\(?:times|,)\s*10\^\{(-?\d+)\}", r"e\1",
                    cell.strip().strip("$"))
    printed = Decimal(number)
    stored = Decimal(str(value))
    # Bare integer counts and scientific-notation zero residuals are exact.
    # A fixed-point level splitting can round to zero at the quoted precision.
    if printed.as_tuple().exponent == 0 or (printed.is_zero() and "e" in number):
        return printed == stored
    return abs(printed - stored) <= Decimal("0.5").scaleb(printed.as_tuple().exponent)


def main():
    text = (ROOT / "solution.md").read_text(encoding="utf-8")
    tables = re.findall(r"(?m)(?:^\|.*\|\n)+", text)
    data = [json.loads((ROOT / f"verify_part{i}_results.json").read_text())
            for i in (1, 2, 3)]
    count = errors = 0
    for index, skip, expected in references(*data):
        lines = tables[index].splitlines()[2:]
        for i, (line, row) in enumerate(zip(lines, expected, strict=True), 1):
            cells = line.split("|")[1 + skip:-1]
            for j, (cell, value) in enumerate(zip(cells, row, strict=True), 1 + skip):
                count += 1
                if not matches(cell, value):
                    errors += 1
                    print(f"Table index {index}, row {i}, column {j}, "
                          f"printed {cell.strip()}, computed {value}")
    print(f"{count} numerical cells checked, {errors} mismatches")
    return int(errors > 0)


if __name__ == "__main__":
    raise SystemExit(main())

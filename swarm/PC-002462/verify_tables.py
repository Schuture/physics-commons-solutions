#!/usr/bin/env python3
"""Check the printed tables against the underlying data at displayed precision.

Run verify.py for independent numerical tests of the underlying data.
This part uses only the Python standard library.
"""
from __future__ import annotations

import json
import re
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ORDERS = ("2", "3", "4")


def tables(name):
    """Return each Markdown table's data rows as a list of cells."""
    blocks = re.findall(r"(?:^\|.*\| *\n)+", (HERE/name).read_text()+"\n", flags=re.M)
    return [[[c.strip().replace("**", "") for c in row.split("|")[1:-1]]
             for row in block.splitlines()[2:]] for block in blocks]


def check(cells, values):
    printed = [v.strip().replace("−", "-").replace("%", "") for cell in cells for v in cell.split(",")]
    for token, value in zip(printed, values, strict=True):
        d = Decimal(token)
        tolerance = Decimal("0.5").scaleb(d.as_tuple().exponent)
        if abs(Decimal(str(value))-d) > tolerance:
            raise AssertionError(f"{token} does not round from {value} in {cells}")
    return len(printed)


def run():
    results = json.loads((HERE/"results_headon_sep.json").read_text())
    audit = json.loads((HERE/"results_extrap_audit.json").read_text())
    exterior = json.loads((HERE/"results_exterior.json").read_text())
    main, losses, levels, shifts, curvature, qnm, slopes, eta, examples = tables("solution.md")
    by_time = {r["u_Mf"]: r for r in results["nr_vs_rwz_3994"]}

    def orders(time):
        return [by_time[int(time)]["orders"][k] for k in ORDERS]

    count = 0
    for t, *cells in main:
        rows = orders(t)
        vals = [1e6*r[k] for r in rows for k in ("NR_over_eta", "linear_per_eta")]
        count += check(cells, vals + [r["excess_pct"] for r in rows])
    for t, *cells in losses:
        st = by_time[int(t)]
        vals = [1e6*st["far_controls"]["far"]["3"]] + [r["linear_loss_pct"] for r in orders(t)]
        count += check(cells, vals+[st["NR_shift_N3_vs_N2_pct"], st["NR_shift_N4_vs_N3_pct"]])
    for t, lev, *cells in levels:
        name = "excess_pct" if lev == "Lev3" else lev+"_excess_pct"
        count += check(cells, [r[name] for r in orders(t)])
    variants = [("Lev2",), ("Lev1",), ("fine",), ("narrow", "wide"),
                ("tortoise",), ("alternate_shells",), ("half_width_1.25", "half_width_5"),
                ("half_width_0",)]
    for (_, *cells), group in zip(shifts, variants, strict=True):
        worst = []
        for t in (150, 400, 480):
            differences = [r["delta_excess_pp"] for r in orders(t)]
            worst.append(max(abs(d[v]-(d["fine"] if v in ("narrow", "wide") else 0))
                             for d in differences for v in group))
        count += check(cells, worst)
    for interval, *cells in curvature:
        limits = list(map(int, interval.split("–")))
        count += check(cells, [r["residual_over_change_pct"] for r in results["curvature_check_3994"]
                               if r["interval"] == limits])
    decay = {k: {r["u_Mf"]: r for r in box["samples"]}
             for k, box in results["decay_ringdown_3994"].items()}
    for t, *cells in qnm:
        fields = ("raw_over_Npk", "QNM_over_Npk", "residual_over_Npk", "rational_filter_over_Npk")
        count += check(cells, [decay["2"][int(t)][f] for f in fields])
    for t, *cells in slopes:
        count += check(cells, [decay[k][int(t)][field]
                               for field in ("raw_over_Npk", "news_log_slope_sg") for k in ORDERS])
    for (_, *cells), label in zip(eta, ("point", "rms"), strict=True):
        count += check(cells, [r["ratio_pct"] for r in results["eta_scaling"]
                               if r["u_Mf"] == 400 and r["estimator"] == label])
    for case, t, *cells in examples:
        r = next(v for v in audit[case[:4]] if v["u_Mf"] == int(t))
        count += check(cells, [1e6*r["N"+k] for k in ORDERS]+[r["N4_over_N2"]])
    for dx, label, *cells in tables("exterior_control.md")[0]:
        grid = {"0.20": "base", "0.125": "fine"}[dx]
        run = next(v for v in exterior["runs"] if v["grid"] == grid and v["label"] == int(label)
                   and v["degree"] == 16 and v["dt"] == float(dx)/2)
        count += check(cells, [r["loss_N2_pct"] for r in run["measurements"] if r["u_Mf"] in (400, 480)])
    print(f"PASS  {count} rounded numerical entries in the solution and exterior tables")


if __name__ == "__main__":
    run()

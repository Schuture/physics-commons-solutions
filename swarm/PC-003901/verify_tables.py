#!/usr/bin/env python3
"""Check the six Markdown tables against the component data at printed precision."""

import json
import re
from pathlib import Path

import review_checks as review


def pm(value, se, precision=4, sign=""):
    return f"{value:{sign}.{precision}f}\\pm{se:.{precision}f}"


def rows(data, results):
    """Return the table bodies in solution order, excluding headings."""
    cavity = data["cav_N576"]
    times = (review.HOT, "0.115", review.COLD)

    def fields(t, label, entry):
        pooled = entry["pooled"]
        return [f"{float(t):.3f}", label, str(entry["M"]),
                pm(entry["per_cfg_eps_mean"], entry["per_cfg_eps_se"]),
                f"{pooled['eps_star']:.4f}", f"{pooled['dQ_asym']:.3f}",
                f"{entry['round_trips_mean']:.3f}" if entry["round_trips_mean"] else "0"]

    bulk = data["bulk_L8"]
    peaks = [fields(t, "bulk", bulk[t]) for t in sorted(bulk, key=float, reverse=True)]
    peaks += [fields(t, f"R={r}", cavity[f"T{t}_R{r}"]) for t in times for r in (2, 4)]
    yield peaks

    profiles = []
    for radius in (2, 4):
        for t in times:
            p = cavity[f"T{t}_R{radius}"]["radial"]
            profiles.append([f"{float(t):.3f}", str(radius), f"{p['R_eff_int']:.3f}",
                             f"{p['R_eff_tanh']:.3f}", f"{p['w_tanh']:.3f}",
                             f"{p['far_dq_mean']:.4f}"])
    yield profiles

    two_radius = []
    ratios = []
    for key in ("Ups_GTB_pc", "Ups_GTB_dQasym_pc", "Ups_app_R4", "Ups_geom_dQasym_R4"):
        values = [results["cavity"][t] for t in times]
        ratios.append([f"{row[key + '_over_T']:.3f}" for row in values])
        if key in results["changes"]:
            delta = results["changes"][key]
            two_radius.append([pm(row[key], row[key + "_se"]) for row in values]
                              + [pm(delta["cold_minus_warm"], delta["se"], 3, "+")])
    yield two_radius

    energy = results["is_N576"]
    for key in ("IS_over_T", "harm_over_T"):
        ratios.append([f"{energy[t]['8'][key]:.3f}" for t in times])
    yield ratios

    is_rows = []
    harmonic = []
    for t, radii in energy.items():
        label = f"{float(t):.3f}"
        r8 = radii["8"]
        is_rows.append([label] + [f"{radii[r]['IS']:.4f}" for r in ("2", "3", "4", "5", "6")]
                       + [pm(r8["IS"], r8["IS_se"])])
        harmonic.append([label] + [f"{r8[k]:.4f}" for k in ("subset", "vib", "harm")])
    yield is_rows
    yield harmonic


def main():
    data = json.loads(review.DATA.read_text())
    expected = list(rows(data, review.compute(data)))
    document = review.DATA.with_name("solution.md").read_text()
    tables = re.findall(r"(?:^\|[^\n]*\|\n)+", document, flags=re.MULTILINE)
    if len(tables) != len(expected):
        raise ValueError(f"Found {len(tables)} tables, expected {len(expected)}")
    for index, (table, body) in enumerate(zip(tables, expected), 1):
        table = table.replace("$", "").replace("−", "-").replace("**", "")
        cells = [[s.strip() for s in line.strip("|").split("|")] for line in table.splitlines()]
        if len(cells) != len(body) + 2 or any(len(row) != len(cells[0]) for row in cells):
            raise ValueError(f"Inconsistent shape in table {index}")
        for number, (got, want) in enumerate(zip(cells[2:], body), 1):
            if index in (3, 4):
                got = got[1:]  # estimator name
            if got != want:
                raise ValueError(f"Table {index}, row {number}: found {got}, expected {want}")
        print(f"Table {index} matches ({len(body)} rows).")


if __name__ == "__main__":
    main()

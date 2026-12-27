#!/usr/bin/env python3
"""Render the four tables of solution.md §9 and optionally check them."""

import argparse
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
NAMES = ("7balls_T3", "8equal_T3")


def row(*values):
    return "| " + " | ".join(str(v) for v in values) + " |"


def table1(data):
    orbits = [data[name]["orbit"] for name in NAMES]
    for v in orbits:
        assert v["n_steps"] == 20000 and v["fallback_beyond_box2"] == 0
        c = 1 + 2 * v["tau_min_exact"] * v["K_min"]
        assert math.isclose(c, v["optimistic_1step_p_bound"])
        n = v["n0_lower_bound_for_lam_gt_16"]
        assert c ** (n-1) <= 16 < c ** n
    rows = [
        ("Spheres", "{K}"),
        ("Closest gap, pair and shift", "{tau_min_exact:.6e} {tau_min_pair}"),
        ("Curvature range", "[{K_min:.4f}, {K_max:.4f}]"),
        ("Flight time, min / mean / max", "{tau_min_obs:.5f} / {tau_mean_obs:.5f} / {tau_max_obs:.5f}"),
        ("Smallest incidence cosine", "{cos_phi_min_obs:.5f}"),
        ("Log determinant, mean / naive spread", "{chi_SRB_est:.4f} / {chi_SRB_se:.4f}"),
        ("Small eigenvalue, min / percentile 1 / median",
         "{lam_min_obs_p_metric:.4f} / {lam_p01_p_metric:.4f} / {lam_median_p_metric:.4f}"),
        ("Comparison factor", "{optimistic_1step_p_bound:.7f}"),
        ("First power exceeding 16", "{n0_lower_bound_for_lam_gt_16}"),
        ("Near misses, maxima at 0.001 / 0.01", "{near_grazing_1e-3_max} / {near_grazing_1e-2_max}"),
    ]
    lines = [row("Metric", *NAMES), "|---|---:|---:|"]
    for label, fmt in rows:
        lines.append(row(label, *(fmt.format_map(v) for v in orbits)))
    return "\n".join(lines)


def verify_counts(x, count):
    for sample, metric in (("K_list", "K"), ("per_list", "per_over_delta")):
        values = x[sample]
        assert len(values) == count
        assert math.isclose(sum(values)/count, x["mean_" + metric])
        assert math.isclose(max(values), round(x["max_" + metric], 3))


def table2(data):
    lines = [row("Table", "Radius", "1 hit", "2 hits", "3 hits", "4 hits"), "|---|---:|---:|---:|---:|---:|"]
    for name in NAMES:
        for radius in ("0.02", "0.005", "0.001", "0.0002"):
            entries = []
            for n in range(1, 5):
                x = data[name][f"graz_d{radius}_g61"][str(n)]
                verify_counts(x, 16)
                entries.append("{max_K} / {mean_K:.2f} ({max_per_over_delta:.3f})".format_map(x))
            lines.append(row(name, radius, *entries))
    return "\n".join(lines)


def table3(data):
    lines = [row("Table", "Grid", "Labels, max", "Labels, mean", "Edge statistic, max", "Edge statistic, mean"),
             "|---|---:|---:|---:|---:|---:|"]
    for name in NAMES:
        for grid in (41, 81, 121):
            x = data[name][f"conv_d0.005_g{grid}"]["4"]
            verify_counts(x, 4)
            lines.append(row(name, grid, x["max_K"], f'{x["mean_K"]:.2f}',
                             f'{x["max_per_over_delta"]:.3f}', f'{x["mean_per_over_delta"]:.3f}'))
    return "\n".join(lines)


def table4(data):
    ns = (50, 200, 500, 2000)
    lines = [row("Shave fraction", *ns), "|---:|---:|---:|---:|---:|"]
    for f in (0.05, 0.01):
        lines.append(row(f, *(f'{data["nested_halfspace_O5"][f"f={f}_N={n}"]:.4f}' for n in ns)))
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=Path, default=HERE / "probe_results.json")
    parser.add_argument("--verify", action="store_true", help="compare each table with solution.md")
    args = parser.parse_args()
    data = json.loads(args.input.read_text(encoding="utf-8"))
    text = (HERE / "solution.md").read_text(encoding="utf-8") if args.verify else ""
    for generate in (table1, table2, table3, table4):
        output = generate(data)
        if args.verify:
            if output not in text:
                raise SystemExit(f"Mismatch in {generate.__name__}\n{output}")
        else:
            print(output, end="\n\n")
    if args.verify:
        print("All four probe tables agree with the data.")


if __name__ == "__main__":
    main()

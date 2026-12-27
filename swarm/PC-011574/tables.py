#!/usr/bin/env python3
"""Print the numeric tables in the text. Use --update to replace marked blocks."""

import argparse
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
POTS = ("m2", "m3", "minf")
DISPLAY = {"m2": "2", "m3": "3", "minf": "∞", "poly": "poly", "m4": "4", "m6": "6"}


def table(title, rows):
    def line(cells):
        return "| " + " | ".join(map(str, cells)) + " |"

    return "\n".join(
        [line(title), line([":---"] + ["---:"] * (len(title) - 1))] + [line(x) for x in rows]
    )


def window(a, b):
    return f"{a:.3f}_{b:.3f}wD"


def test(x):
    if x > 0.9995:
        return ">0.999"
    if x >= 0.001:
        return f"{x:.3g}"
    m, e = f"{x:.2e}".split("e")
    return f"{m}e{int(e)}"


def plus(f):
    return (
        f"{f['s_eps1']:.3f} ± {f['se_eps1']:.3f}"
        if f["s_eps1"] is not None
        else f"— (n={f['n_eps1']})"
    )


def interval(ci):
    return f"[{ci[0]:.2f}, {ci[1]:.2f}]"


def tables(d):
    runs = d["runs"]
    rows = []
    for r in runs:
        rows.append(
            [
                DISPLAY[r["pot"]],
                r["N"],
                f"{r['Tp']:.2f}",
                f"{r['rho']:.1f}",
                r["n_is_kept"],
                f"{r['p']:.3f}",
                f"{r['K_born']:.3f}",
                f"{r['K']:.3f}",
                f"{r['G']:.3f}",
                f"{r['p_over_K']:.5f}",
                f"{r['Z']:.2f}",
                f"{r['wD']:.4f}",
                f"{r['w0_over_wD']:.4f}",
            ]
        )
    yield (
        "moduli",
        table(
            ["Taper", "N", "Tₚ", "ρ", "Kept", "p", "K (Born)", "K", "G", "p/K", "Z", "ωᴅ", "ω₀/ωᴅ"],
            rows,
        ),
    )
    new = d["pooled_N256_N1024"]
    old = d["original_scale_pooled"]
    rows = []
    for key, v in new["m2"].items():
        for pot in POTS:
            f = new[pot][key]
            rows.append(
                [
                    f"{v['lo']:.3f}–{v['hi']:.3f}",
                    DISPLAY[pot],
                    f"{f['n256']} + {f['n1024']} = {f['n_eps1']}",
                    f"{f['s_unfilt']:.3f}",
                    plus(f),
                    interval(f["ci95"]),
                    test(f["p_vs_ghet"]),
                    test(f["p_vs_4"]),
                ]
            )
    yield (
        "pooled",
        table(
            [
                "Window",
                "m",
                "Modes (256 + 1024)",
                "All",
                "Filtered ± SE",
                "95% CI",
                "p (3 + 2/m)",
                "p (4)",
            ],
            rows,
        ),
    )
    rows = []
    for key, v in old["minf"].items():
        line = [f"{v['lo']:.3f}–{v['hi']:.3f}"]
        for pot in POTS:
            f = old[pot][key]
            line.append(f"{f['s_eps1']:.4f} ({f['n_eps1']})")
        rows.append(line + [test(v["p_vs_3"]), test(v["p_vs_4"])])
    yield "original", table(["Window", "m = 2", "m = 3", "m = ∞", "p (3), ∞", "p (4), ∞"], rows)
    rows = []
    for pot in POTS:
        for r in runs:
            if r["pot"] != pot or r["Tp"] != 0.1 or r["rho"] != 1:
                continue
            row = [DISPLAY[pot], r["N"]]
            for a, b in [(0.02, 0.06), (0.02, 0.07), (0.03, 0.08), (0.05, 0.1)]:
                row.append(plus(r["window_summary"][window(a, b)]))
            rows.append(row + [f"{r['F_filtered_06_over_u5']:.1f}"])
    yield (
        "sizes",
        table(["m", "N", "0.02–0.06", "0.02–0.07", "0.03–0.08", "0.05–0.10", "A₀.₀₆"], rows),
    )
    rows = []
    for r in runs:
        f = r["window_summary"]
        rows.append(
            [
                DISPLAY[r["pot"]],
                r["N"],
                f"{r['Tp']:.2f}",
                f"{r['rho']:.1f}",
                f"{r['n_ul_lt_10']}",
                f"{r['f_ul_lt_10']:.3g}",
                f"{r['alpha_pair']:.3f}",
                f"{r['alpha_part']:.3f}",
                plus(f[window(0.02, 0.06)]),
                plus(f[window(0.05, 0.1)]),
            ]
        )
    yield (
        "controls",
        table(
            [
                "Taper",
                "N",
                "Tₚ",
                "ρ",
                "Removed",
                "Fraction",
                "α pair",
                "α particle",
                "0.02–0.06",
                "0.05–0.10",
            ],
            rows,
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, default=HERE / "summary.json")
    parser.add_argument("--solution", type=Path, default=HERE / "solution.md")
    parser.add_argument("--update", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    doc = args.solution.read_text()
    for name, tab in tables(json.loads(args.summary.read_text())):
        if args.update or args.check:
            pattern = f"<!-- {name} -->.*?<!-- /{name} -->"
            section = f"<!-- {name} -->\n{tab}\n<!-- /{name} -->"
            doc, count = re.subn(pattern, lambda match: section, doc, flags=re.S)
            if count != 1:
                raise ValueError(f"expected one block {name}")
        else:
            print(tab + "\n")
    if args.check and doc != args.solution.read_text():
        raise ValueError("table mismatch")
    if args.update:
        args.solution.write_text(doc)

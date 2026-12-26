"""Cross-check the displayed numerical rows against the data and fitted groups."""

import csv
import json
import argparse
from difflib import unified_diff
from pathlib import Path

from refit import group_runs, fits
from analyze_ramps import aggregate, RAW

ROOT = Path(__file__).resolve().parent


def val(x, n, e=None, signed=False):
    out = format(x, "+" * signed + f".{n}f").replace("-", "−")
    if e is not None:
        out += f"({round(e * 10**n)})"
    return out


def coeff(f, n, name="slope", signed=False):
    return val(f[name], n, f["se_" + name], signed)


def c2(f):
    return "%s/%d" % (val(f["chi2"], 2), f["dof"])


def tags(rs):
    return ", ".join(str(r["L"]) for r in rs).replace("64, 64", "64a, 64b")


def rows():
    """Build data rows in article order using the same rounding throughout."""
    archive = json.loads((ROOT / "summary_results.json").read_text())
    groups = group_runs(archive)
    first = groups[8, 0.455]
    for r in first:
        yield [
            r["L"],
            val(r["mu_eq"], 5),
            val(r["dF"], 2, r["dF_err"]),
            val(r["chi_max"], 1, r["chi_max_err"]),
            val(r["delta_rho"], 3),
            val(r["U_drho"], 3),
            r["ov_min"],
            r["int_gaps"],
            r["h1_h2_dF"].replace("/", " / "),
        ]
    for i, r in enumerate(first[:-1]):
        f = fits(first[i:])
        cols = [r["L"], len(first) - i, f["linear"]["dof"]]
        for k in ["linear", "log"]:
            cols += [
                coeff(f[k], 3, "intercept"),
                coeff(f[k], 4 if k == "linear" else 3, signed=k == "linear"),
                val(f[k]["chi2"], 3) if f[k]["dof"] else "—",
            ]
        yield cols
    for T in (0.445, 0.455, 0.460, 0.465, 0.470):
        rs = groups[8, T]
        f = fits(rs)
        tail = fits([r for r in rs if r["L"] >= 32])
        yield [
            val(T, 3),
            tags(rs),
            coeff(f["linear"], 4, signed=True),
            c2(f["linear"]),
            c2(f["log"]),
            coeff(f["power"], 3),
            coeff(tail["power"], 3),
        ]
    for T, cut in [(0.455, 0), (0.455, 32), (0.460, 0), (0.460, 32), (0.465, 0)]:
        f = fits([r for r in groups[8, T] if r["L"] >= cut])
        yield [
            val(T, 3),
            r"$L\ge32$" if cut else "all",
            val(f["power_1.52"]["chi2"], 2),
            val(f["power_1.76"]["chi2"], 2),
            f["power_1.76"]["dof"],
        ]
    for temp, sector in [(455, 0), (460, 0), (460, 1)]:
        for bond in (28, 40):
            r = archive["tnr_bisections"][f"bis_p8_{temp}_c{bond}"]
            gaps = [
                val(h["q_low"][str(sector) + ",1"][1 - sector], 4)
                for h in r["h_lo"]
                if 4 <= h["L"] <= 64
            ]
            yield [val(r["T"], 3), bond, val(r["mu_c"], 6), f"$x_{sector}$", *gaps]
    with (ROOT / "xy_barriers.csv").open() as f:
        hist = {r["run"]: r for r in csv.DictReader(f)}
    for T, L in ((410, 16), (420, 16), (420, 24), (420, 32)):
        rs = [hist[f"xy{T}_{L}{label}"] for label in "ab"]
        fields = []
        for key, n in [("D_eq", 5), ("dF", 2), ("width", 5)]:
            fields.append(
                " / ".join(
                    val(float(r[key]), n, None if key == "width" else float(r[key + "_se"]))
                    for r in rs
                )
            )
        yield [val(T / 1000, 3), L, *fields]
    for r in aggregate(RAW):
        if r["D"] >= 1.18:
            yield [
                val(r["T"], 3),
                r["grid"],
                val(r["D"], 2),
                val(r["V_up"], 4),
                val(r["V_down"], 4),
                val(r["lag"], 4, signed=True) if round(r["lag"], 4) else "0.0000",
                val(r["se"], 4),
            ]
    for T in (0.455, 0.460, 0.465):
        rs = groups[0, T]
        f = fits(rs)
        yield [
            val(T, 3),
            tags(rs),
            ", ".join(val(r["dF"], 2, r["dF_err"]) for r in rs),
            coeff(f["linear"], 4, signed=True),
            coeff(f["power"], 3),
        ]
    for p, T in [(6, 0.505), (7, 0.470), (8, 0.455), (8, 0.460), (0, 0.455), (0, 0.460)]:
        rs = [r for r in groups[p, T] if r["L"] in (24, 32, 48)]
        f = fits(rs)
        yield [
            f"$p={p}$" if p else "XY",
            val(T, 3),
            val(rs[-1]["mu_eq"], 5),
            coeff(f["linear"], 4, signed=True),
            coeff(f["power"], 3),
            val(f["power_1.52"]["chi2"], 2),
            val(f["power_1.76"]["chi2"], 2),
        ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--show", action="store_true", help="also print the derived rows")
    args = parser.parse_args()
    expected = ["|" + "|".join(map(str, r)) + "|" for r in rows()]
    if args.show:
        print("\n".join(expected))
    actual = []
    for block in (ROOT / "solution.md").read_text().split("\n\n"):
        lines = block.splitlines()
        if len(lines) > 2 and lines[0].startswith("|") and lines[1].startswith("|"):
            actual.extend(lines[2:])
    if actual != expected:
        print(
            "\n".join(
                unified_diff(
                    actual, expected, fromfile="solution.md", tofile="recomputed", lineterm=""
                )
            )
        )
        raise SystemExit(1)
    print(f"All {len(actual)} numerical rows in solution.md agree with the data.")


if __name__ == "__main__":
    main()

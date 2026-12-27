#!/usr/bin/env python3
"""Render or check the numerical tables embedded in solution.md."""
import argparse
import csv
import json
from pathlib import Path

DIR = Path(__file__).resolve().parent


def read_rows(name):
    with (DIR / name).open() as f:
        return {float(r["T_GeV"]): r for r in csv.DictReader(f)}


def markdown(head, body):
    def fmt(row):
        return "| " + " | ".join(row) + " |"
    return "\n".join([fmt(head), fmt(["---:"] * len(head))] + [fmt(r) for r in body])


def number(x):
    return f"{float(x):.4g}"


def rate_table(rows):
    head = [r"$T$ (GeV)", r"$\tilde\sigma$", "Unit", "Central", "Fit only",
            "Scale only", "Plateau only", r"$R/R_{\rm MT}$"]
    body = []
    for t in [.5, .57, .6, 1., 2., 3., 5., 10., 100., 1e5, 1e10, 1e12]:
        r = rows[t]
        power = 3 if t <= 10. else 6
        def value(field):
            return number(float(r[field]) * 10**power)
        def interval(a, b):
            return f"[{value(a)}, {value(b)}]"
        tstr = f"{t:g}" if t <= 100. else "$10^{" + str(len(str(int(t))) - 1) + "}$"
        body.append([tstr, f"{float(r['sigma_tilde']):.4f}", "$10^{-" + str(power) + "}$",
                     value("c"), interval("fit_lo", "fit_hi"), interval("mu4piT", "mu1piT"),
                     interval("plateau_lo", "plateau_hi"), f"{float(r['ratio_to_MT']):.3f}"])
    return markdown(head, body)


def poster_table(rows):
    head = [r"$T$ (GeV)", r"$\alpha_s(1.6\pi T)$", r"$10^3 P$ (coeff. error)",
            r"$10^3 R_c$", r"$10^3 R_{\rm scale,hi}$", r"$P/R_c$",
            r"$P/R_{\rm scale,hi}$", r"$10^3 R_{\rm joint,hi}$"]
    body = []
    for t in [.57, .6, 1., 1.5, 2., 2.5, 3.]:
        r = {k: float(v) for k, v in rows[t].items()}
        body.append([f"{t:g}", f"{r['alpha_1p6piT']:.5f}",
                     f"{r['poster']*1e3:.3f} ± {r['poster_coeff_err']*1e3:.3f}",
                     f"{r['c']*1e3:.3f}", f"{r['mu1piT']*1e3:.3f}", f"{r['poster_over_c']:.3f}",
                     f"{r['poster_over_scale_hi']:.3f}", f"{r['scale_plateau_hi']*1e3:.3f}"])
    return markdown(head, body)


def low_table(summary):
    head = [r"$\tilde\sigma$", r"$aN_cg^2T$", r"$N_s$", "Windows", "Lag in units of $a$",
            "Rescaled $F$", "Slope estimate"]
    body = []
    for r in sorted([d for d in summary["lattice_runs"] if d["in_fit"] and d["sigma_tilde"] < .29],
                    key=lambda d: d["sigma_tilde"]):
        body.append([f"{r['sigma_tilde']:.2f}", f"{r['a_Ncg2T']:.1f}", str(r["Ns"]),
                     str(r["n_confs"]), f"{r['plateau_dt_lag']:g}",
                     f"{r['gamma_oa']:.2f} ± {r['gamma_oa_err']:.2f}",
                     f"{r['slope_oa']:.2f} ± {r['slope_oa_err']:.2f}"])
    return markdown(head, body)


def spacing_table(summary):
    equivalent = {r["A"]: r["G"] for r in summary["plateau_scenarios"]["independent_spacing"]}
    with (DIR / "spacing_check.csv").open() as f:
        data = {(int(r["Ns"]), int(r["lag_steps"])): r for r in csv.DictReader(f)}
    head = [r"$A$", r"$N_s$", "Chains", r"$F_{\rm bare}(12)$",
            r"$F(6)$", r"$F(12)$", r"$F(18)$", "Omit one, $F(12)$", r"$G_A$"]
    body = []
    for n in (15, 12, 9):
        primary = data[n, 8]
        def value(k, name="gamma_oa"):
            row = data[n, k]
            return f"{float(row[name]):.2f} ± {float(row[name + '_err']):.2f}"
        body.append([f"{float(primary['a_Ncg2T']):.1f}", str(n), primary["chains"],
                     value(8, "gamma_bare"), value(4), value(8), value(12),
                     f"[{float(primary['omit_one_min']):.2f}, {float(primary['omit_one_max']):.2f}]",
                     f"{equivalent[float(primary['a_Ncg2T'])]:.2f}"])
    return markdown(head, body)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="refresh marked tables in solution.md")
    args = parser.parse_args()
    summary = json.loads((DIR / "matching_summary.json").read_text())
    tables = dict(low=low_table(summary), spacing=spacing_table(summary),
                  rates=rate_table(read_rows("rates_2p1.csv")),
                  poster=poster_table(read_rows("poster_comparison.csv")))
    path = DIR / "solution.md"
    original = text = path.read_text()
    for key, table in tables.items():
        start, end = f"<!-- {key} -->", f"<!-- /{key} -->"
        if text.count(start) != 1 or text.count(end) != 1:
            raise ValueError(f"Missing or duplicate table marker: {key}")
        a = text.index(start) + len(start)
        b = text.index(end, a)
        text = text[:a] + "\n\n" + table + "\n\n" + text[b:]
    if args.write:
        path.write_text(text)
    elif text != original:
        raise SystemExit("Numerical table mismatch. Inspect the outputs or run paper_tables.py --write.")
    print(f"Checked {len(tables)} numerical tables in solution.md")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Render the data rows in solution.md from the JSON diagnostics.

Run 'python3 tables.py' to print them, or 'python3 tables.py --check'
to check the text. Use --data PATH for a different diagnostics directory.
"""
import argparse
import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
P2_STABILITY = [
    (2, 3, 0.3), (2, 3, 0.5), (2, 3, 0.7),
    (2, 5, 0.2), (2, 5, 0.5), (2, 5, 0.7), (2, 5, 0.95),
]
PHASE_LABELS = {"1RSB": "1-RSB", "1FRSB": "1-FRSB", "FRSB": "FRSB"}
REFERENCE = [(2, 3, 0.5), (2, 5, 0.2), (2, 5, 0.5), (3, 4, 0.5)]
GRID = [
    "p23_106_N128_du04", "p23_106_N160_du04", "p23_106_N192_du04",
    "p23_106_N256_du04", "p23_106_N160_du0.07", "p23_106_N160_du0.035",
    "p23_106_N160_du0.02", "p25_096_N128_du08", "p25_096_N128_du04",
    "p25_096_N128_du02", "p25_096_N192_du04", "p25_096_N256_du04",
]
RESPONSE = [
    "p23_106_N160_du0.07", "p23_106_1e5",
    "p23_106_1e6", "p25_096_N128_du04", "p25_096_N192_du04",
    "p25_096_N256_du04", "sc34_0835521_N128",
]


def render(data):
    def load(name):
        return json.loads((data/name).read_text(encoding="utf-8"))

    def index(name):
        return {(r["p"], r["s"], float(r["lam"])): r for r in load(name)}

    def row(*cells):
        return "| " + " | ".join(("−" + s[1:] if s.startswith("-") else s) for s in map(str, cells)) + " |"

    theory, bounds = index("theory_table.json"), index("step_bounds.json")
    summary = load("summary.json")
    with (ROOT/"cases.tsv").open(encoding="utf-8") as fh:
        cases = {r["tag"]: r for r in csv.DictReader(fh, delimiter="\t")}
    for p, s, lam in P2_STABILITY:
        ref = theory[p, s, lam]
        t_pm = math.sqrt(2.0 * lam)
        yield row(f"$({p}+{s},{lam:.2f})$", PHASE_LABELS[ref["phase_Tinf"]],
                  f"{ref['chi_W']:.6f}", f"{1.0/t_pm:.6f}",
                  f"{ref['T_lin']:.6f}", f"{t_pm:.6f}", f"{ref['T_K']:.6f}")
    for p, s, lam in REFERENCE:
        ref, bound = theory[p, s, lam], bounds[p, s, lam]
        limit = f"{2*lam*ref['chi_W']:.6f}" if p == 2 else "0"
        yield row(f"$({p}+{s},{lam:.2f})$", f"{ref['X_mg']:.6f}", f"{ref['chi_W']:.6f}",
                  f"{ref['E_W']:.6f}", limit, f"({bound['lower']}, {bound['upper']})")
    for tag in GRID:
        case, r = cases[tag], summary["runs"][tag]
        if r["t"] != 1e4 or float(case["lam"]) != 0.5:
            raise ValueError("Unexpected grid case "+tag)
        yield row(case["p"]+"+"+case["s"], case["T"], case["N"], case["du"],
                  f"{r['C0']:.6f}", f"{r['E']:.8f}", f"{1e4*r['gap']:.4f}",
                  f"{1e6*r['dV']:.3f}")
    for tag in RESPONSE:
        case = cases[tag]
        r = summary["profiles"][case["profile"]+"_profile.txt"]
        power = round(math.log10(r["t"]))
        if r["trace"] != tag or r["t"] != 10**power or float(case["lam"]) != 0.5:
            raise ValueError("Unexpected response case "+tag)
        yield row(case["p"]+"+"+case["s"], case["T"], f"$10^{power}$", case["N"],
                  f"{r['C0']:.6f}", f"{r['step_C1']:.6f}", f"{r['response_below_step']:.6f}",
                  f"{r['Delta_mem']:.6f}", f"{r['memory_fraction']:.5f}",
                  f"{r['step_gap']:.6f}", f"{r['gap']:.6f}")


    # Same theta grid for all three targets. Its mapping depends on tmax*scale.
    for tag in ("p23_106_1e4_N160_scale100", "p23_106_1e5_N160_scale10", "p23_106_1e6"):
        case = cases[tag]
        r = summary["profiles"][case["profile"]+"_profile.txt"]
        power = round(math.log10(r["t"]))
        if (r["trace"] != tag or r["t"] != 10**power or r["t"]*float(case["scale"]) != 1e6
                or case["N"] != "160" or float(case["du"]) != 0.07
                or (case["p"], case["s"], case["T"], case["lam"]) != ("2","3","1.06","0.5")):
            raise ValueError("Unexpected fixed-map case "+tag)
        yield row(f"$10^{power}$", int(float(case["scale"])), f"{r['R0']:.7f}",
                  f"{r['step_crossing_time']:.3f}", f"{r['response_below_step']:.7f}",
                  f"{r['response_before_one']:.7f}", f"{r['Delta_mem']:.7f}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=ROOT/"data")
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    rows = list(render(args.data))
    if not args.check:
        print("\n".join(rows))
        return
    md = (ROOT/"solution.md").read_text(encoding="utf-8")
    saved = [line for line in md.splitlines()
             if line.startswith("| ") and not line.startswith(("| $p+s$", "| $(p+s,", "| $(2+s,", "| $t$"))]
    if saved != rows:
        for line in rows:
            if line not in saved:
                print("Expected", line)
        raise ValueError("Manuscript tables differ from reconstructed data rows")
    print(f"{len(rows)} manuscript rows agree with the calculated values.")


if __name__ == "__main__":
    main()

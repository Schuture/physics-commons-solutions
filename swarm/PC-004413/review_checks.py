#!/usr/bin/env python3
"""Reconstruct the finite-temperature comparisons in §5 from the posted data.

The historical p_fit and C_num are inputs. This is arithmetic on the original
summaries, not a refit to unarchived Parisi iterates. No third-party packages.
"""
import argparse
import json
import math
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"
# Preserve the precision of I used for the published table.
I_TABLE = 0.01143
P_TARGET = 13 / 5 - 1


def predicted_amplitude(run, lam):
    return (run["J"] ** 2 * run["Pm0"] * run["P0"] * I_TABLE / (6 * lam)) ** 0.4


def comparison(run):
    """Apply the published substitution using Lam_pastur (never Lam_quad)."""
    lam = run["Lam_pastur"]
    if not (0 < lam < 1 and run["P0"] > 0 and run["Pm0"] > 0):
        raise ValueError("The amplitude comparison requires 0 < Lam_pastur < 1 and positive densities")
    pred = predicted_amplitude(run, lam)
    return {
        "alpha": run["alpha"], "J": run["J"], "B": int(run["beta"]),
        "P_B": run["P0"], "Lambda_B": lam,
        "p_fit": run["p_fit"], "p_target_minus_fit": P_TARGET - run["p_fit"],
        "C_num": run["C_num"], "C_pred_pastur": pred, "ratio": run["C_num"] / pred,
    }


def archive():
    runs = json.loads((DATA / "all_runs_summary.json").read_text())
    theory = json.loads((DATA / "exact_theory_checks.json").read_text())
    fine = max(theory["univ_conv"], key=lambda r: r["n_s"])
    if fine["alpha_s"] != 0.4 or round(fine["I_cal"], 5) != I_TABLE:
        raise ValueError("The archived reduced-equation normalization has changed")
    s_peak = round(fine["peak_s"], 4)
    rows = []
    for r in runs:
        # The stiffness law is supported on [0.1, 1.0] in these runs.
        shift = r["J"] ** 2 * r["chi"] - 0.1
        pm = (r["alpha"] + 1) / 0.9 * (shift / 0.9) ** r["alpha"]
        if not (0 < shift < 0.9 and math.isclose(pm, r["Pm0"], rel_tol=1e-12)):
            raise ValueError("Inconsistent stiffness density")
        # Check the provenance of the original C_pred field independently
        # from the Lam_pastur substitution used in the printed table.
        quad = r["Lam_quad"]
        stored = predicted_amplitude(r, quad) if quad > 0 else 0.0
        if not math.isclose(stored, r["C_pred"], rel_tol=1e-12):
            raise ValueError("Unexpected convention for the archived C_pred")
        peak = -s_peak / (6 * r["C_num"] * r["beta"] ** 0.4)
        if not (math.isclose(peak, r["m_pk_pred"]) and math.isclose(-shift, r["m_m"])):
            raise ValueError("Inconsistent lower endpoint or peak substitution")
        rows.append(dict(comparison(r), Lambda_quad=quad, C_pred_stored=r["C_pred"],
                         m_min=-shift, m_peak_proxy=peak,
                         below_support=peak < -shift))
    rows.sort(key=lambda r: (r["alpha"], r["J"], r["B"]))
    index = {(r["alpha"], r["J"], r["B"]): r for r in rows}
    if len(index) != len(rows):
        raise ValueError("Duplicate (alpha,J,B) in archive")
    trends = []
    for j in (0.40, 0.55):
        a, b = (index[0, j, temp] for temp in (300, 1000))
        trends.append({
            "J": j, "P_B": [a["P_B"], b["P_B"]],
            "log_slope_P_B": math.log(b["P_B"] / a["P_B"]) / math.log(b["B"] / a["B"]),
            "p_fit": [a["p_fit"], b["p_fit"]],
            "ratio": [a["ratio"], b["ratio"]],
            "ratio_growth": b["ratio"] / a["ratio"],
            "farther_from_one": abs(b["ratio"] - 1) > abs(a["ratio"] - 1),
        })
    return {"I_used": I_TABLE, "s_peak_used": s_peak, "p_target": P_TARGET,
            "rows": rows, "alpha0_B300_to_B1000": trends}


def print_table(report):
    print("| alpha | J | B | P_B | Lambda_B | p_fit | C_num | C_pred | ratio |")
    print("|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for r in report["rows"]:
        print("| {alpha:.0f} | {J:.2f} | {B:d} | {P_B:.4f} | {Lambda_B:.4f} | "
              "{p_fit:.3f} | {C_num:.4f} | {C_pred_pastur:.4f} | {ratio:.2f} |".format(**r))
    print(f"p target = {report['p_target']:.3f}, I = {report['I_used']:.5f}")
    zeros = [r for r in report["rows"] if r["Lambda_quad"] <= 0 and r["C_pred_stored"] == 0]
    print(f"{len(zeros)} of {len(report['rows'])} runs have nonpositive Lam_quad "
          "and a stored C_pred of zero.")
    for t in report["alpha0_B300_to_B1000"]:
        print("J={J:.2f} B=300 -> 1000   log-slope(P_B)={log_slope_P_B:.3f}   "
              "ratio growth factor={ratio_growth:.3f}   farther from 1: {farther_from_one}".format(**t))
    for r in report["rows"]:
        if r["below_support"]:
            print("J={J:.2f} B={B}   peak proxy {m_peak_proxy:.4f} below m_min={m_min:.4f}".format(**r))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, help="optional file for full-precision JSON")
    args = ap.parse_args()
    report = archive()
    print_table(report)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

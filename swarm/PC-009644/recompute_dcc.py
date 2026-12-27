#!/usr/bin/env python3
"""Recompute crackling statistics from stored fits without pooling seeds.

By default check the saved values, including the flat C2 rows and Part F
diagnostics. Use --write to update derived fields and the companion CSV. The C2 rows
of the initial submission require run_experiments.py --part C2 first.
"""
import argparse
import csv
from io import StringIO
import json
from math import isclose, isfinite, isnan
from pathlib import Path

from analyze_transfer import crackling_relation
from project_paths import RESULTS

PARTS = ("partA_msweep", "partB_controls", "partC_convergence", "partD_lif2d",
         "partF_thm2b_limits")
INPUTS = ("alpha", "tau", "gamma_fit")


def fits(node, path=""):
    """Yield all ordinary avalanche fits, including filter and bin sweeps."""
    if isinstance(node, dict):
        if all(k in node for k in INPUTS):
            yield path, node, ""
        for key, val in node.items():
            yield from fits(val, f"{path}/{key}")
    elif isinstance(node, list):
        for i, val in enumerate(node):
            yield from fits(val, f"{path}/{i}")


def lif_diagnostics(rows):
    """Copy the six 3-SD LFP diagnostics per LIF condition for Part F."""
    result = {}
    for row in rows:
        spikes = row["spikes"]
        diag = dict(pop_A_mr30=spikes["pop_A"]["mr_m_30"],
                    sub_64_mr30=spikes["sub_64"]["mr_m_30"],
                    sub_64_r2=spikes["sub_64"]["mr_r2_30"])
        for label, kernel in (("1r", "unscreened_1r"), ("tile", "no_overlap")):
            for short, proxy in (("spk", "spike_lfp"), ("abs", "abs_curr"), ("net", "net_curr")):
                fit = row["lfp_thr"][proxy][kernel]["bp01_200_3SD"]
                diag[f"dcc_{short}_{label}"] = fit.get("dcc")
        result[row["tag"]] = diag
    return result


def same(x, y):
    if x is None or y is None:
        return x is y
    return (isnan(x) and isnan(y)) or isclose(x, y, rel_tol=1e-12, abs_tol=1e-12)


def tabulate_fits(blocks, roots):
    """Export one row per recorded fit. Keep formal ratios separate from estimates.

    An algebraic ratio may exist even for truncated marginals with exponents at
    or below one. It is printed for transparency only and never used to fill a
    missing estimate in the analysis.
    """
    out = StringIO()
    table = csv.writer(out, lineterminator="\n")
    table.writerow(["file", "path", "prefix", "tag", "m", "seed", "n_aval", "n_gamma_D",
                    "alpha", "tau", "gamma_fit", "gamma_pred", "dcc", "status",
                    "formal_ratio", "formal_abs_diff"])

    def finite(x):
        return x if isfinite(x) else ""

    for name, block in blocks.items():
        file, root = roots[name]
        for path, row, prefix in block:
            run = root
            for elem in path.split("/")[1:]:
                if isinstance(run, dict) and ("meta" in run or "T_steps" in run):
                    break
                run = run[int(elem)] if isinstance(run, list) else run[elem]
            meta = run.get("meta", {})
            a, t, g, p, d = (row[prefix + k] for k in (*INPUTS, "gamma_pred", "dcc"))
            ratio = (t - 1) / (a - 1) if isfinite(a) and isfinite(t) and a != 1 else float("nan")
            reasons = []
            if not (isfinite(a) and isfinite(t)):
                reasons.append("missing exponent")
            else:
                if a <= 1:
                    reasons.append("alpha<=1")
                elif a <= 1.05:
                    reasons.append("1<alpha<=1.05")
                if t <= 1:
                    reasons.append("tau<=1")
            if not isfinite(g):
                reasons.append("missing slope")
            table.writerow([file, path, prefix, run.get("tag", ""), meta.get("m_target", run.get("m", "")),
                            meta.get("seed", run.get("seed", "")),
                            row[prefix + "n_aval"], row[prefix + "n_gamma_D"],
                            *map(finite, (a, t, g, p, d)), " + ".join(reasons) or "used",
                            finite(ratio), finite(abs(ratio - g))])
    return out.getvalue()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true", help="update derived fields and the CSV")
    ap.add_argument("--export", action="store_true", help="refresh the CSV after checking all JSONs")
    args = ap.parse_args()
    paths = [Path(RESULTS, f"{name}.json") for name in PARTS]
    A, B, C, D, F = data = [json.loads(p.read_text()) for p in paths]
    roots = {"A": (paths[0].name, A), "B": (paths[1].name, B), "C1": (paths[2].name, C),
             "C2": (paths[2].name, C), "D": (paths[3].name, D)}
    blocks = {"A": list(fits(A)), "B": list(fits(B)), "C1": list(fits(C["L_conv"], "/L_conv")),
              "D": list(fits(D))}
    blocks["C2"] = [(f"/T_conv/{i}", row, prefix)
                    for i, row in enumerate(C["T_conv"])
                    for prefix in ("lfp_aval_", "spk_aval_")]
    if any(prefix + k not in row for _, row, prefix in blocks["C2"] for k in INPUTS):
        raise SystemExit("Missing T_conv fits. Run run_experiments.py --part C2 first.")

    changes = []

    def update(path, row, key, value):
        if key not in row or not same(row[key], value):
            changes.append(f"{path}/{key}")
        row[key] = value

    for name, block in blocks.items():
        n_pred = n_dcc = 0
        for path, row, prefix in block:
            pred, dcc = crackling_relation(*(row[prefix + k] for k in INPUTS))
            n_pred += int(isfinite(pred))
            n_dcc += int(isfinite(dcc))
            update(name + path, row, prefix + "gamma_pred", pred)
            update(name + path, row, prefix + "dcc", dcc)
        print(f"{name}: {len(block)} fits, {n_pred} predictions, {n_dcc} DCCs")

    for tag, diag in lif_diagnostics(D).items():
        for key, value in diag.items():
            if key.startswith("dcc_"):
                update(f"F/{tag}", F["partD_diagnostics"][tag], key, value)
    print(f"F: checked {len(D) * 6} diagnostic copies")
    csv_path = Path(RESULTS, "crackling.csv")
    csv_data = tabulate_fits(blocks, roots)
    if args.write:
        for p, rows in zip(paths, data):
            p.write_text(json.dumps(rows, indent=2))
        print(f"Recomputed all derived fields ({len(changes)} changed).")
    elif changes:
        raise SystemExit(f"{len(changes)} inconsistent values, starting with {changes[0]}")
    else:
        print("All saved predictions and mismatches agree.")
    if args.write or args.export:
        csv_path.write_text(csv_data)
        print("Exported crackling.csv.")
    elif not csv_path.is_file() or csv_path.read_text() != csv_data:
        raise SystemExit("Missing or stale crackling.csv. Run recompute_dcc.py --export.")
    else:
        print("The fit table matches the compact results.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Compare the reported Markdown tables with the supplied compact results.

This is a consistency check on the displayed precision and missing entries.
Run recompute_dcc.py and test_revision.py for the underlying estimators.
"""
import json
import math
from pathlib import Path
import re
from statistics import mean, stdev

from project_paths import ROOT, RESULTS
from verify_claims import EVENT, readout, step_errors


def tables(name):
    """Extract pipe-delimited data rows from this version of the manuscript."""
    text = Path(ROOT, name).read_text()
    for table in re.findall(r"(?:^\|.*\n)+", text, re.M):
        rows = table.splitlines()[2:]
        yield [[val.strip().replace("**", "").replace(r"$\pm$", "±").replace("%", "")
                for val in row.split("|")[1:-1]] for row in rows]


def load(stem):
    return json.loads(Path(RESULTS, stem + ".json").read_text())


class Audit:
    def __init__(self):
        self.count = 0
        self.errors = []

    def match(self, where, cell, value):
        """Match rounding to half a unit in the last printed decimal place."""
        if isinstance(value, (list, tuple)):
            if len(cell) != len(value):
                raise ValueError(f"{where} has {len(cell)} entries, expected {len(value)}")
            for col, (subcell, val) in enumerate(zip(cell, value), start=1):
                self.match(f"{where}, item {col}", subcell, val)
            return
        self.count += 1
        cell = cell.strip().replace(",", "")
        if cell == "—":
            ok = value is None or math.isnan(value)
        else:
            decimals = len(cell.partition(".")[2])
            ok = (value is not None and math.isfinite(value)
                  and abs(float(cell) - value) <= 0.5 * 10**(-decimals) + 1e-12)
        if not ok:
            self.errors.append(f"{where}, printed {cell}, calculated {value}")

    def mean_se(self, where, cell, sample):
        if all(math.isnan(x) for x in sample):
            return self.match(where, cell, math.nan)
        if not all(math.isfinite(x) for x in sample):
            raise ValueError(f"{where} has mixed availability across seeds")
        estimates = [mean(sample)]
        if "±" in cell:
            estimates.append(stdev(sample) / math.sqrt(len(sample)))
        self.match(where, cell.split("±"), estimates)


def fit(row, source):
    if source in ("raster64_grid", "sub_64"):
        return row["spikes"][source]["aval_4ms"]
    return row["lfp_thr"][source][EVENT]


def slope_columns(records):
    return [mean(d[key] for d in records)
            for key in ("alpha", "tau", "gamma_pred", "gamma_fit", "dcc")]


def main():
    audit = Audit()
    check = audit.match
    (summary, mr, dcc, slopes, filters, settings, steps, lags, sizes, lengths,
     lif_mr, lif_dcc) = tables("solution.md")
    readme = next(tables("README.md"))
    A, B, C, D, E = map(load, ["partA_msweep", "partB_controls", "partC_convergence",
                                "partD_lif2d", "partE_followup"])
    ms = sorted({row["meta"]["m_target"] for row in A})
    groups = {m: [row for row in A if row["meta"]["m_target"] == m] for m in ms}
    grid, random, tile, field = "raster64_grid", "sub_64", "no_overlap", "unscreened_1r"

    # Section 1 uses endpoints for "to" and extrema for an en dash.
    for j, (source, key) in enumerate([(grid, grid), (tile, "tile"), (field, "none")], start=1):
        for i, stat in enumerate(["alpha", "dcc", "err_col", "mr_m_30", "dfa_long"]):
            sub = [m for m in ms if m > 0 and (source != tile or stat != "dcc" or m >= .98)]
            vals = [mean((fit(r, source) if i < 3 else readout(r, key))[stat]
                         for r in groups[m]) for m in sub]
            cell = summary[i][j].split(" at ")[0]
            pair = [vals[0], vals[-1]] if " to " in cell else [min(vals), max(vals)]
            check(f"Summary {source} {stat}", re.split(" to |–", cell), pair)

    for i, m in enumerate(ms):
        rows = groups[m]
        check(f"MR row {i}", mr[i][0], m)
        check(f"DCC row {i}", dcc[i][:2], [m, len(rows)])
        for j, key in enumerate(["pop_A", random, "tile", "none", "syn_20", "bp_4_40", "events"]):
            audit.mean_se(f"MR {m} {key}", mr[i][j+1],
                          [readout(r, key)["mr_m_30"] for r in rows])
        for j, source in enumerate([grid, random, tile, field]):
            vals = [fit(r, source)["dcc"] for r in rows]
            audit.mean_se(f"DCC {m} {source}", dcc[i][j+2], vals)
            if m and source != random:
                k = [grid, tile, field].index(source)
                check(f"README {m} {source}", readme[k][i], mean(vals))

    examples = [(grid, .85), (grid, .995), (tile, .995), (field, .85), (field, .99), (field, .995)]
    for row, (source, m) in zip(slopes, examples):
        check(f"Slopes {source} {m}", row[1:],
              [m] + slope_columns([fit(r, source) for r in groups[m]]))
    r = next(r for r in groups[.95] if r["meta"]["seed"] == 41)
    sweep = r["lfp_thr"][field]
    for i, name in enumerate(["none", "syn_10", "syn_20", "synbp_10_0.1_200", "bp_1_100",
                               "bp_4_40", "bp_30_100", "bp_0.1_200", "bp_0.1_200"]):
        method = "thr_cross" if i == 8 else "peak_exc"
        record = sweep[f"{name}__{method}__3.0__4ms"]
        check(f"{name} {method}", filters[i][1:], slope_columns([record]))
    variants = [
        [sweep[EVENT.replace("3.0", str(x))] for x in (1.5, 2.0, 3.0, 4.0)],
        [sweep[EVENT.replace("4ms", f"{x}ms")] for x in (2, 4, 8, 16)],
        [r["spikes"][grid]["aval_bins"][str(x)] for x in (2, 4, 8, 16)],
        [fit(row, field) for row in B["dE_sweep"] if row["meta"]["m_target"] == .95],
    ]
    for i, records in enumerate(variants):
        for j, key in enumerate(["alpha", "dcc"]):
            check(f"Sensitivity row {i} {key}", settings[i][j+2].split(","),
                  [x[key] for x in records])

    # Compare each readout with the same six step targets, then audit E2.
    for i, (key, errors) in enumerate(step_errors(groups, E["high_snr_perturb"]).items()):
        check(f"Step prediction {key}", steps[i][1:], errors)
    for j, name in enumerate(["syn_40", "bp_causal_4_40"]):
        off = j * 4 + 1
        for i, row in enumerate(E["thm2b_xcorr"]):
            check(f"E2 {i}", lags[i][0], row["m"])
            check(f"E2 {name} {i} auto", lags[i][off], row[name]["lfp_auto_mr30"])
        for col, key in enumerate(["pop_A", "raster64", "sub_640"], start=off+1):
            errors = []
            for i, row in enumerate(E["thm2b_xcorr"]):
                value = row[name][key]["mr_neg"]
                check(f"E2 {name} {key} {i}", lags[i][col], value)
                errors.append(abs(value - row["m"]))
            check(f"E2 {name} {key} maximum", lags[-1][col], max(errors))

    for i, r in enumerate(C["L_conv"]):
        meta = [r["meta"][k] for k in ("m_target", "L_mm", "N")]
        estimates = [readout(r, k)["mr_m_30"] for k in ("pop_A", random, "none", "tile")]
        check(f"Size row {i}", sizes[i], meta + estimates + [fit(r, field)[k] for k in ("alpha", "dcc")])
    for i, row in enumerate(lengths):
        stat = ["lfp1r_none_mr30", "lfp_aval_alpha", "lfp_aval_dcc", "spk_aval_dcc"][i % 4]
        check(f"Length row {i}", row[2:], [r[stat] for r in C["T_conv"] if r["m"] == float(row[0])])
    proxies = ["spike_lfp", "abs_curr", "net_curr"]
    for i, r in enumerate(D):
        tag = r["tag"]
        for table in [lif_mr, lif_dcc]:
            if tag not in table[i][0]:
                raise ValueError(f"LIF row {i} should refer to {tag}")
        a = [r["spikes"][k]["mr_m_30"] for k in ("pop_A", "raster64")]
        a += [r["lfp_cont"][k][field]["none"]["mr_m_30"] for k in proxies]
        check(f"LIF MR {tag}", lif_mr[i][1:], a)
        b = [r["spikes"]["raster64"]["aval_4ms"]["dcc"]]
        b += [r["lfp_thr"][k][source]["bp01_200_3SD"].get("dcc")
              for source in (field, tile) for k in proxies]
        check(f"LIF DCC {tag}", lif_dcc[i][1:], b)

    if audit.errors:
        raise SystemExit("\n".join(audit.errors))
    print(f"{audit.count} comparisons passed for the solution and README tables.")


if __name__ == "__main__":
    main()

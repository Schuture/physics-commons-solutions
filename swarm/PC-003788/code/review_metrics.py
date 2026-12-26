#!/usr/bin/env python3
"""Tabulate the archived diagnostics. No tensor inference or time propagation.

Run without arguments for the table, --json for the full reproducible summary,
or --check for a comparison to data/summary_metrics.json.
"""
import argparse
import json
import math
from runtime import ARCHIVE


def read(name):
    return json.loads((ARCHIVE / name).read_text())


def span(values):
    """Percent range, normalized to the minimum of the four positive values."""
    lo, hi = min(values), max(values)
    return {"min": lo, "max": hi, "spread_percent": 100*(hi/lo-1)}


def level(rec):
    runs = rec["runs"]
    assert [r["gauge_id"] for r in runs] == [0, 1, 2, 3]
    keys = sorted(runs[0]["shell_m2"], key=int)
    for r in runs:
        for key in ("shell_fit_res", "shell_gw_obs", "shell_m2"):
            assert sorted(r[key], key=int) == keys
    rows = {}
    for k in keys:
        p = [r["shell_gw_obs"][k] for r in runs]
        f = [r["shell_fit_res"][k] for r in runs]
        a = [r["york_and_std"]["bins"][k][1] for r in runs]
        rows[k] = {
            "filtered": span([r["shell_m2"][k] for r in runs]),
            "template": span(p), "mean_relative_residual": span(f),
            "At": span(a),
            "template_over_At_total_by_gauge": [
                x/r["york_and_std"]["Om_At"] for x, r in zip(p, runs)]}
    return {
        "bins": rows, "At_total": span([r["york_and_std"]["Om_At"] for r in runs]),
        "slices_t": [r["york_and_std"]["t"] for r in runs],
        "H_l2_end": [r["diag"]["H_l2_end"] for r in runs],
        "rms_dz": [rec["sky_diff_vs_1pluslog"][r["gauge"]]["rms_dz"] for r in runs],
        "At2_sync_over_rad": runs[0]["york_and_std"]["bins"]["2"][1]/runs[2]["york_and_std"]["bins"]["2"][1],
    }


def build():
    result = {"description": "Shell sums and fit diagnostics only. Spreads are 100 (max/min - 1).",
              "gauge_order": ["sync", "1+log", "radiation", "1+log+Gamma"]}
    for label, path in (("two_dimensional", "conv2d_results.json"),
                        ("three_dimensional", "full3d_results.json")):
        data = read(path)
        out = {}
        for n in sorted(data, key=int):
            current = level(data[n])
            if out:
                last_n = list(out)[-1]
                for field in ("H_l2_end", "rms_dz"):
                    current["order_" + field] = [
                        math.log(a/b)/math.log(int(n)/int(last_n)) if b else None
                        for a, b in zip(out[last_n][field], current[field])]
            out[n] = current
        result[label] = out
    q = read("ko_quad_checks.json")["quad_conv"]
    result["angular_tests"] = {
        field: {k: {f"{a}_to_{b}_signed_percent": 100*(q[str(b)][source][k]/q[str(a)][source][k] - 1)
                    for a,b in ((12,20), (16,20))} for k in ("1","2","3")}
        for field,source in (("filtered","shell_m2"), ("template","shell_gw_obs"))}
    return result


def show(result):
    print("All shell values are dimensionless. T is free-wave template power.")
    print("Grid, gauge, shell, filtered, T, mean relative residual, total At, T/total At")
    for label, path in (("2D","conv2d_results.json"), ("3D","full3d_results.json")):
        data = read(path)
        for n in sorted(data, key=int):
            for r in data[n]["runs"]:
                total = r["york_and_std"]["Om_At"]
                for k, p in r["shell_gw_obs"].items():
                    print(f"{label} {n:3s} {r['gauge']:11s} {k} {r['shell_m2'][k]:.7e} "
                          f"{p:.7e} {r['shell_fit_res'][k]:.7f} {total:.7e} {p/total:.5f}")
    print("N=128 ranges")
    print(json.dumps(result["two_dimensional"]["128"]["bins"], indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = build()
    if args.check:
        assert result == read("summary_metrics.json"), "Regenerate summary_metrics.json"
        rec = result["two_dimensional"]["128"]
        assert rec["bins"]["1"]["template"]["min"] > rec["At_total"]["max"]
        print("All archived 2D and 3D summary values match. Bin 1 exceeds every At total at N=128.")
    elif args.json:
        print(json.dumps(result, indent=2, allow_nan=False))
    else:
        show(result)

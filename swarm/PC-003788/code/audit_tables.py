#!/usr/bin/env python3
"""Check the printed rows against data, allowing half a unit of the last digit.

This check is deliberately independent of the format checker. It reads the
Markdown to catch transcription errors, including totals used as single bins.
"""
from decimal import Decimal
import json
from runtime import ARCHIVE
from review_metrics import build, read


def match(printed, expected):
    cell = printed.replace("*", "").replace("%", "").replace("−", "-")
    if cell == "ref" or cell == "0":
        assert expected == 0
        return
    value = Decimal(cell)
    step = Decimal(10)**value.as_tuple().exponent
    assert abs(value-Decimal(str(expected))) <= step*Decimal(".50001"), (printed, expected)


def table(header):
    lines = (ARCHIVE.parent/"solution.md").read_text().splitlines()
    first, = [i for i,line in enumerate(lines) if line.startswith("| "+header+" |")]
    rows = []
    for line in lines[first+2:]:
        if not line.startswith("|"):
            break
        rows.append([c.strip() for c in line.strip("|").split("|")])
    return rows


def checkrow(row, values):
    assert len(row) == len(values), row
    for printed, expected in zip(row, values):
        if expected is not None:
            match(printed, expected)


def main():
    flat = read("opt_dist_S2.json")
    rows = table("Quantity")
    assert len(rows) == 8
    for col,c in enumerate(("N","S","S2"), 1):
        checkrow([row[col] for row in rows],
                 [flat["fft_gw_"+c]["2"], flat["fit_res_k2"][c],
                  flat["met_hdot2"][c], flat["At_hdot2"][c]]
                 +[flat["cl0_"+c][str(l)] for l in range(3,7)])

    skies = read("sky_audit.json")
    ray = skies["B1_0.05_N"]
    metric = read("snapshot_B1_0.05.json")
    rows = table(r"B1, $\epsilon=0.05$")
    assert len(rows) == 3 and metric["eta"] == 4.
    for row, m in zip(rows, ("1","2","3")):
        checkrow(row[1:], [ray["reference"].get(m,0),metric["metric_bins"][m],
                           ray["P"][m],ray["T"][m],ray["mean_relative_residual"][m]])
    theory = read("b1_response.json")["B1_0.05"]["bins"]["1"]
    rows = table("Model fitted to that same B1 forward signal")
    assert len(rows) == 3
    for r,k in zip(rows,("original_on_affine_sky","affine_constant_amplitude","affine_free_radiation")):
        checkrow(r[1:], [theory[k][key] for key in
                        ("template_power","error_percent","relative_residual")])
    rows = table("B1 sky")
    assert len(rows) == 3
    for r,suffix in zip(rows, ("","_q12_dt0.06_dl0.03","_q16_dt0.06_dl0.03")):
        trial = skies["B1_0.05_N"+suffix]
        assert r[0] == f"$"+str(trial["shape"][-1])+"^2$"
        assert r[1] == ("0.06, 0.03" if suffix else "0.12, 0.06")
        checkrow(r[2:], [trial["P"]["1"], trial["T"]["1"], trial["signed_bias_percent"]["1"],
                         trial["mean_relative_residual"]["1"], trial["T"]["2"]])

    data = read("conv2d_results.json")["128"]["runs"]
    summary = build()["two_dimensional"]
    rows = table("Gauge")
    assert len(rows) == 5
    for r,s in zip(rows,data):
        assert r[0] == s["gauge"]
        checkrow(r[1:], [s[k][j] for j in ("1","2","3") for k in
                        ("shell_gw_obs","shell_fit_res")] + [s["york_and_std"]["Om_At"]])
    per_bin = summary["128"]["bins"]
    checkrow(rows[-1][1:6:2], [per_bin[j]["template"]["spread_percent"] for j in ("1","2","3")])
    rows = table("$j$ ($k/k_0$ rounded)")
    for r in rows:
        s = per_bin[r[0]]
        for column, field in ((1, "filtered"), (3, "At")):
            checkrow(r[column].split(" to "), [s[field]["min"],s[field]["max"]])
        match(r[2], s["filtered"]["spread_percent"])
    rows = table("$N$")
    assert len(rows) == len(summary)
    for r in rows:
        s = summary[r[0]]
        checkrow(r[1:], [s["H_l2_end"][0], s["rms_dz"][0], *s["rms_dz"][2:],
                         s["At2_sync_over_rad"],s["bins"]["2"]["filtered"]["spread_percent"]])
    qdata = read("ko_quad_checks.json")["quad_conv"]
    rows = table("$q$")
    for row in rows:
        q = qdata[row[0]]
        checkrow(row[2:], [q[k][j] for k in ("shell_m2","shell_gw_obs") for j in ("1","2","3")])
    full = read("full3d_results.json")
    rows = table("Grid")
    assert len(rows) == 8
    for r in rows:
        dataset = full[r[0][1:3]]
        s, = [s for s in dataset["runs"] if s["gauge"] == r[1]]
        checkrow(r[2:], [dataset["sky_diff_vs_1pluslog"][r[1]]["rms_dz"],
                         s["shell_m2"]["1"], s["shell_gw_obs"]["1"],
                         s["shell_fit_res"]["1"], s["york_and_std"]["Om_At"]])
    result = json.loads((ARCHIVE.parent/"result.json").read_text())
    for item in result["nonlinear_N128"]["bins"]:
        source = per_bin[str(item["j"])]
        for key, field in (("template_range","template"), ("mean_misfit_range","mean_relative_residual")):
            for stored, end in zip(item[key], ("min","max")):
                match(str(stored),source[field][end])
        match(str(item["template_spread_percent"]),source["template"]["spread_percent"])
    print("Printed benchmark, convergence, sampling and nonlinear comparison rows agree with the data.")


if __name__ == "__main__":
    main()

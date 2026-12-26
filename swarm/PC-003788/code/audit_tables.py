#!/usr/bin/env python3
"""Check the printed rows against data, allowing half a unit of the last digit.

This check is deliberately independent of the format checker. It reads the
Markdown to catch transcription errors, including totals used as single bins.
"""
from decimal import Decimal
import json
from runtime import ARCHIVE
from review_metrics import build, read
from direct_fit_check import b1_ray_fits


def match(printed, expected):
    cell = printed.replace("*", "").replace("%", "").replace("−", "-")
    if cell == "ref" or cell == "0":
        assert expected == 0
        return
    value = Decimal(cell)
    step = Decimal(10)**value.as_tuple().exponent
    assert abs(value-Decimal(str(expected))) <= step*Decimal(".50001"), (printed, expected)


def table(header, document="solution.md"):
    lines = (ARCHIVE.parent/document).read_text().splitlines()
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
    skies = read("sky_audit.json")
    rows = table("Quantity")
    assert len(rows) == 10
    for col,c in enumerate(("N","S","S2"), 1):
        checkrow([row[col] for row in rows],
                 [flat["fft_gw_"+c]["2"], flat["fit_res_k2"][c],
                  skies["A_"+c]["active_count"]["2"],skies["A_"+c]["pooled_relative_residual"]["2"],
                  flat["met_hdot2"][c], flat["At_hdot2"][c]]
                 +[flat["cl0_"+c][str(l)] for l in range(3,7)])

    ray = skies["B1_0.05_N"]
    metric = read("snapshot_B1_0.05.json")
    rows = table(r"B1, $\epsilon=0.05$")
    assert len(rows) == 3 and metric["eta"] == 4.
    for row, m in zip(rows, ("1","2","3")):
        checkrow(row[1:], [ray["reference"].get(m,0),metric["metric_bins"][m],
                           ray["P"][m],ray["T"][m],ray["mean_relative_residual"][m]])
    theory = read("b1_response.json")["B1_0.05"]["bins"]["1"]
    rows = table("Model for B1, bin 1")
    assert len(rows) == 3
    models = ("original_on_affine_sky","affine_constant_amplitude","affine_free_radiation")
    for r,k,ray_values in zip(rows,models,b1_ray_fits()):
        checkrow(r[1:], [theory[k][key] for key in
                        ("template_power","error_percent","relative_residual")] + list(ray_values))
    rows = table("B1 sky")
    assert len(rows) == 3
    for r,suffix in zip(rows, ("","_q12_dt0.06_dl0.03","_q16_dt0.06_dl0.03")):
        trial = skies["B1_0.05_N"+suffix]
        assert r[0] == "$"+str(trial["shape"][-1])+"^2$"
        assert r[1] == ("0.06, 0.03" if suffix else "0.12, 0.06")
        checkrow(r[2:], [trial["P"]["1"], trial["T"]["1"], trial["signed_bias_percent"]["1"],
                         trial["mean_relative_residual"]["1"], trial["T"]["2"]])

    rows = table("Ray metric, chart N")
    assert len(rows) == 3
    for row,label in zip(rows,("B1_0.01_N","B2_0.01_N","scalar_0.01_N")):
        s = skies[label]
        checkrow(row[1:], [s[field]["1"] for field in
                           ("P","T","mean_relative_residual","pooled_relative_residual")])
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
    rows = table("Synchronous $q$")
    for row in rows:
        sky = skies["2d128_sync"+("" if row[0] == "12" else "_q"+row[0])]
        assert int(row[0]) == sky["shape"][-1]
        assert sky["L_com"] == skies["2d128_sync"]["L_com"]
        checkrow(row[1:], [sky["P"]["2"]] + [sky[k][m] for m in ("1","2","3")
                                              for k in ("T","mean_relative_residual")])
    qdata = read("ko_quad_checks.json")["quad_conv"]
    rows = table("$q$")
    assert len(rows) == len(qdata)+1
    for row in rows:
        if row[:2] == ["12","0.04, 0.02"]:
            q = skies["quad64_q12fine"]
            assert q["L_com"] == skies["quad64_q12"]["L_com"]
            fields = ("P","T")
        else:
            q = qdata[row[0]]
            fields = ("shell_m2","shell_gw_obs")
        checkrow(row[2:], [q[k][j] for k in fields for j in ("1","2","3")])
    full = read("full3d_results.json")
    rows = table("Grid")
    assert len(rows) == 8
    for r in rows:
        dataset = full[r[0][1:3]]
        s, = [s for s in dataset["runs"] if s["gauge"] == r[1]]
        checkrow(r[2:], [dataset["sky_diff_vs_1pluslog"][r[1]]["rms_dz"],
                         s["shell_m2"]["1"], s["shell_gw_obs"]["1"],
                         s["shell_fit_res"]["1"], s["york_and_std"]["Om_At"]])
    replay_rows = table("3D sky $q$")
    assert [r[0] for r in replay_rows] == ["8","12","16","20"]
    for row in replay_rows:
        s = skies["3d32_sync"+("" if row[0] == "8" else "_q"+row[0])]
        assert s["L_com"] == skies["3d32_sync"]["L_com"]
        checkrow(row[1:], [s[k]["1"] for k in
                           ("P","T","mean_relative_residual","pooled_relative_residual")])
    result = json.loads((ARCHIVE.parent/"result.json").read_text())
    assert result["verdict"] == "partial"
    rep3 = result["three_dimensional"]["synchronous_32_replay"]
    assert rep3["angular_order_per_coordinate"] == [8,12,16,20]
    for field,src in (("filtered_power","P"),("template_power","T"),
                      ("mean_relative_amplitude_residual","mean_relative_residual"),
                      ("pooled_norm_ratio_all_pairs","pooled_relative_residual")):
        checkrow(list(map(str,rep3[field])),
                 [skies["3d32_sync"+suffix][src]["1"] for suffix in ("","_q12","_q16","_q20")])
    fine = result["B1"]["fine_ray_fits_epsilon_0.05_bin_1"]
    checkrow([str(fine[k]) for k in ("original","with_affine_endpoint","free_RD_with_affine_endpoint")],
             [p for p,bias in b1_ray_fits()])
    for trial in result["B1"]["bin_1_tests"]:
        eps = str(trial["epsilon"])
        s = skies[f"B1_{eps}_N"]
        d = read(f"snapshot_B1_{eps}.json")
        match(str(trial["snapshot_metric_bin"]), d["metric_bins"]["1"])
        for k,label in (("tensor_reference","reference"),("T","T"),
                        ("signed_error_percent","signed_bias_percent")):
            match(str(trial[k]),s[label]["1"])
        if "snapshot_metric_total" in trial:
            match(str(trial["snapshot_metric_total"]), d["Om_met"])
        if "fine_16_by_16_T" in trial:
            f = skies[f"B1_{eps}_N_q16_dt0.06_dl0.03"]
            match(str(trial["fine_16_by_16_T"]), f["T"]["1"])
            match(str(trial["fine_signed_error_percent"]), f["signed_bias_percent"]["1"])
    models = result["B1"]["forward_tests_epsilon_0.05_bin_1"]
    for k,label in (("original","original_on_affine_sky"),
                    ("with_affine_endpoint","affine_constant_amplitude"),
                    ("free_RD_with_affine_endpoint","affine_free_radiation")):
        match(str(models[k]),theory[label]["template_power"])
    match(str(models["emitter_time_probe_on_rays"]),ray["endpoint_probe"]["T"]["1"])
    for item in result["nonlinear_N128"]["bins"]:
        source = per_bin[str(item["j"])]
        for key, field in (("template_range","template"), ("mean_misfit_range","mean_relative_residual")):
            for stored, end in zip(item[key], ("min","max")):
                match(str(stored),source[field][end])
        match(str(item["template_spread_percent"]),source["template"]["spread_percent"])
    rep = result["nonlinear_N128"]["synchronous_replay"]
    for kind in ("P","T"):
        signed_change = 100*(skies["2d128_sync_q16"][kind]["2"]/skies["2d128_sync"][kind]["2"]-1)
        match(str(rep["sampling_test"][f"bin_2_{kind}_change_percent"]), signed_change)
    for field,src in (("active_pairs_in_archived_mean", "active_count"),
                      ("mean_relative_amplitude_residual","mean_relative_residual"),
                      ("pooled_norm_ratio_all_pairs","pooled_relative_residual")):
        checkrow(list(map(str,rep[field])),
                 [skies["2d128_sync"][src][str(m)] for m in rep["shell_order"]])
    for field,values in (("total_Om_At_range", [s["york_and_std"]["Om_At"] for s in data]),
                         ("bin_1_over_total_Om_At_range", per_bin["1"]["template_over_At_total_by_gauge"])):
        checkrow(list(map(str,result["nonlinear_N128"][field])), [min(values),max(values)])
    for key,field in (("template_range","shell_gw_obs"),("mean_misfit_range","shell_fit_res")):
        values = [r[field]["1"] for rec in full.values() for r in rec["runs"]]
        checkrow(list(map(str,result["three_dimensional"][key])), [min(values),max(values)])
    for r in table("Shell", "issue.md"):
        source = per_bin[r[0]]
        checkrow(r[1].split(" to "), [source["template"][e] for e in ("min","max")])
        match(r[2],source["template"]["spread_percent"])
        for end in ("min","max"):
            match(r[3],source["mean_relative_residual"][end])
    print("Printed benchmark, convergence, sampling and nonlinear comparison rows agree with the data.")


if __name__ == "__main__":
    main()

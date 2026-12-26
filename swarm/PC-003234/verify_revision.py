#!/usr/bin/env python3
"""Offline checks of the posted derived tables. Standard library only.

Reconstruct the main aggregates and residual markers from the per-scan files.
This does not check an instrument response. For an independent refit from
the original measurements, see reference_fits.py.
"""
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
from statistics import mean, median, stdev

ROOT = Path(__file__).resolve().parent
RES = ROOT / "results"
LIMIT = 0.025
ERR = "rmse_GG2_0.5"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows(file):
    with (RES / file).open(encoding="utf-8") as src:
        return list(csv.DictReader(src))


def by(items, key):
    groups = defaultdict(list)
    for r in items:
        groups[r[key]].append(r)
    return groups


def check_survey(survey, limited, analysis, audit):
    failures = analysis["qc_fail_counts"]
    rejected = sum(n for k, n in failures.items() if k != "insufficient_peak_coverage")
    require(len(survey) == analysis["n_qc_passed"] == 535 and
            len(survey) + rejected == analysis["n_total_records"] == 991, "Survey sizes")
    require(Counter(r["modality"] for r in survey) ==
            {"diel": 320, "shear_G": 147, "bulk_K": 18, "diel_highP": 50}, "Modalities")
    inventory = analysis["records_by_dataset"]
    require(sum(rec["before_qc"] for rec in inventory.values()) == analysis["n_total_records"] and
            {name: rec["after_qc"] for name, rec in inventory.items()} ==
            Counter(r["dataset"] for r in survey), "Counts by source archive")
    require(Counter(d["group"] for d in analysis["numerical_overlaps_removed"]) ==
            {"PCCP20_2018": 7, "Squalane_bulk": 14}, "Numerical overlaps")
    diel = [r for r in survey if r["modality"] == "diel" and "monoalcohol" not in r["chem_class"]]
    shear = [r for r in survey if r["modality"] == "shear_G" and
             r["chem_class"].startswith(("H_bonded", "monoalcohol")) and "mixture" not in r["chem_class"]]
    require(len(diel) == audit["nominal_non_mono_diel"] == 267, "Nominal dielectric subset")
    require(len(limited) == audit["cut_status_counts"]["ok"] == 213, "Capped dielectric subset")
    for r in limited:
        require(float(r["max_fitted_Hz"]) <= audit["cap_Hz_inclusive"] == 100000 and
                float(r["usable_hi_dec"]) >= 1.5 and float(r["usable_lo_dec"]) >= 0.8 and
                float(r["span_dec"]) >= 1.2 and int(r["n"]) >= 10, f"Coverage {r}")

    def passing(scans, legacy=False, field=ERR):
        scores = {}
        for liquid, group in by(scans, "liquid").items():
            values = [float(r[field]) for r in group]
            scores[liquid] = (round(median(round(x, 5) for x in values), 5)
                              if legacy else median(values))
        return scores, {k for k, v in scores.items() if v <= LIMIT}

    unc, original = passing(diel)
    cut, common = passing(limited)
    _, rounded = passing(diel, legacy=True)
    _, no_offsets = passing(limited, field=ERR + "_no_offsets")
    single = [r for r in limited if int(r["n_other_maxima_in_flank"]) == 0]
    _, no_maxima = passing(single)
    mech, shear_pass = passing(shear)
    require(set(unc) == set(cut) and len(cut) == 27, "Liquid sets")
    require(rounded == original | {"APAED"} and len(rounded) == 10 and len(original) == 9, "Rounding")
    require(original == common | {"Isoeugenol"} and len(common) == 8, "Coverage change")
    require(sorted(common) == audit["full_window_fixed_rmse_le_025"], "Liquid names")
    require(sorted(no_offsets) == audit["full_window_no_offsets_rmse_le_025"] ==
            ["BP2IB", "DC704", "DC705", "TPE"], "Directly scaled curves")
    require(len(single) == 208 and no_maxima == common, "Other local maxima")
    require(len(mech) == 8 and not shear_pass, "Shear subset")
    for name, score in cut.items():
        listed = audit["full_window_by_liquid"][name]
        require(abs(listed["median_fixed_rmse"] - score) < 1.e-12, f"Median for {name}")
    print(f"Survey {len(survey)}/{len(survey)+rejected}. Fixed GG passes for {len(rounded)}/27 "
          f"with legacy rounding, {len(original)}/27 unrounded, {len(common)}/27 with full coverage "
          f"under the cap and {len(no_offsets)}/27 there without fitted offsets.")


def check_dc704(limited, audit):
    records = rows("dc704_cutoff.csv")
    dc = [r for r in limited if r["liquid"] == "DC704"]
    accepted = [r for r in records if int(r["cut_full_window"])]
    require(len(records) == 22 and sum(r["nominal_QC"] == "ok" for r in records) == 15, "DC704 inventory")
    require(len(dc) == len(accepted) == 12, "DC704 reference population")
    require(Counter(r["dataset"] for r in accepted) == {"JCP123_2005": 8, "JCP130_2009": 4},
            "DC704 sources")
    require([(r["temp_K"], r["cut_beta"]) for r in accepted] ==
            [(r["temp_K"], r["beta_GG2_free"]) for r in dc], "DC704 table consistency")
    require(all(r["cut_n"] == r["nominal_n"] and r["cut_beta"] == r["nominal_beta"]
                for r in accepted), "Capped reference fits")
    b = [float(r["cut_beta"]) for r in accepted]
    require(round(median(float(r["beta_min_1.5"]) for r in dc), 4) == 0.4621, "DC704 slope magnitude")
    require(abs(mean(b) - audit["DC704_held_out_reference_beta"]) < 5.1e-8 and
            round(mean(b), 4) == 0.5290 and round(stdev(b), 4) == 0.0047, "Mean and sample SD")
    require([round(float(r["temp_K"]), 1) for r in (accepted[0], accepted[-1])] ==
            [215.4, 231.6], "DC704 coverage endpoints")
    warm = [r for r in records if float(r["temp_K"]) >= 233.0]
    require([round(float(r["cut_beta"]), 3) for r in warm[:-1]] == [0.523, 0.516, 0.511],
            "Short-window diagnostics")
    require([round(float(r["nominal_beta"]), 3) for r in warm[1:3]] == [0.576, 0.691] and
            [round(float(r["cut_hi_dec"]), 3) for r in warm[:-1]] == [1.165, 0.743, 0.347],
            "Original warm estimates and reduced frequency coverage")
    require(all(not int(r["cut_full_window"]) for r in warm) and
            not warm[-1]["cut_beta"] and warm[-1]["cut_QC"] == "no_interior_peak",
            "Ineligible DC704 diagnostics")
    residuals = by(rows("dc704_residuals.csv"), "temp_K")
    require(len(residuals) == len(audit["DC704_held_out"]) == 4, "Warm residual groups")
    for meta in audit["DC704_held_out"]:
        group = residuals[str(meta["temp_K"])]
        origin = next(float(r["log10_fmax"]) for r in warm if float(r["temp_K"]) == meta["temp_K"])
        require(all(abs(math.log10(float(r["freq_Hz"])) - origin - float(r["x_from_full_peak"]))
                    < 1.1e-6 for r in group), "Residual coordinates")
        require(all(int(r["held_out"]) == (float(r["freq_Hz"]) > 100000) for r in group),
                "Alignment used a held-out frequency")
        training = [float(r["log10_obs_minus_model"]) for r in group if not int(r["held_out"])]
        rms = math.sqrt(mean(e*e for e in training))
        require(len(training) == meta["alignment_n"] and abs(rms-meta["alignment_rmse_log10"]) < 1.e-8,
                "Alignment error")
        test = [(float(r["freq_Hz"]), float(r["log10_obs_minus_model"]))
                for r in group if int(r["held_out"])]
        for threshold, name in [(2*rms, "2_RMSE"), (0.01, "0.01")]:
            first = next(f for (f, a), (_, c) in zip(test, test[1:]) if max(a, c) < -threshold)
            require(first == meta["first_pair_below_minus_" + name]["freq_Hz"], "Residual marker")
    require([g["first_pair_below_minus_2_RMSE"]["freq_Hz"] for g in audit["DC704_held_out"]] ==
            [150000, 200000, 200000, 200000], "First qualifying held-out frequencies")
    print(f"DC704 n={len(b)}, mean beta={mean(b):.6f}, sample SD={stdev(b):.6f}. "
          "Both residual thresholds verified in four warm scans.")


def check_comparisons(survey, analysis):
    focus = analysis["nielsen_Fig6_comparison"]
    n = focus["DC704"]
    require(n["n_table"] == 4 and n["n_same_T_QC_pairs"] == 2 and
            [round(s, 4) for s in n["table_alpha_min_range"]] == [-0.4804, -0.4756],
            "Nielsen DC704 slope range and overlap")
    for liquid, entry in focus.items():
        for pair in entry["pairs"]:
            matches = [r for r in survey if r["dataset"] == pair["source"] and r["liquid"] == liquid
                       and r["modality"] == "diel" and float(r["temp_K"]) == pair["T_K"]]
            require(len(matches) == 1 and pair["table_alpha_min"] < 0 and
                    (pair["our_beta_min_2.0"] is None and not matches[0]["beta_min_2.0"] or
                     pair["our_beta_min_2.0"] == float(matches[0]["beta_min_2.0"])) and
                    pair["our_beta_GG2"] == float(matches[0]["beta_GG2_free"]) and
                    pair["our_fixed_RMSE"] == float(matches[0][ERR]), f"Nielsen pair {pair}")
    legacy = analysis["nielsen_2009_crosscheck"]
    require(legacy["n_with_slope"] == 50 and legacy["n_matched_spectra"] == 85 and
            legacy["n_distinct_table_entries"] == 78, "Legacy matches")
    require(abs(legacy["right_half_width_Debye_divisor_dec"] - math.log10(2+math.sqrt(3))) < 1.e-12,
            "Right half-width in Debye units")
    ref = json.loads((RES / "reference_fits.json").read_text())
    summary = ref["summary"]
    require(summary["dc704_window_fits"] == 30 and summary["dc704_full_scans"] == 12 and
            summary["dc704_max_abs_beta_difference_vs_lookup"] < 6.e-5 and
            summary["dc704_max_abs_beta_difference_on_halving_step"] < 1.e-7, "Direct-integration fits")
    require(LIMIT < summary["APAED_median_fixed_rmse"] < LIMIT + 2.e-6, "APAED direct median")
    inventory = {(r["dataset"], float(r["temp_K"])): r for r in rows("dc704_cutoff.csv")}
    for case in ref["DC704_fits"]:
        row = inventory[case["dataset"], case["temp_K"]]
        require(abs(float(row[case["window"] + "_beta"]) - case["beta"]) < 6.e-5 and
                int(row[case["window"] + "_n"]) == case["n"], "DC704 quadrature match")
    hottest, = ref["DC704_no_interior_peak_after_cut"]
    row = inventory[hottest["dataset"], hottest["temp_K"]]
    require(int(row["cut_measurement_n"]) == hottest["n_positive"] == 24 and
            hottest["n_increasing"] == 23 and hottest["min_successive_loss_ratio"] > 1 and
            hottest["freq_range_Hz"] == [500, 100000], "Truncated scan has only rising losses")
    require(len(ref["DC704_short_window_controls"]) == 3, "Number of short windows")
    for limit in ref["DC704_short_window_controls"]:
        lo, hi = limit["control_beta_range"]
        require(len(limit["controls"]) == 12 and lo < limit["warm_beta"] < hi, "Truncation controls")
    print("Nielsen comparisons, independent GG fit summaries and shorter-window controls verified.")


def main():
    survey = rows("per_spectrum_metrics.csv")
    limited = rows("band_limited_dielectric.csv")
    analysis = json.loads((RES / "analysis_summary.json").read_text())
    audit = json.loads((RES / "frequency_audit.json").read_text())
    check_survey(survey, limited, analysis, audit)
    check_dc704(limited, audit)
    check_comparisons(survey, analysis)


if __name__ == "__main__":
    main()

"""Data and reproduction checks for PC-011337, independent of the format checker.

Run without arguments for the submitted data. --angles-only checks just the LL
and full-dipole results. The MC check rebuilds sums and leave-outs with scalars
and math.fsum, without using the production vectorized estimator.
"""
import argparse
import json
import math
import re
from pathlib import Path

import numpy as np

from study_config import BENCHMARK, CENTRAL, DESIGN, TARGETS

HERE = Path(__file__).resolve().parent


def read(filename):
    def invalid(x):
        raise ValueError(f"Nonfinite JSON entry in {filename}: {x}")

    def number(x):
        f = float(x)
        return f if math.isfinite(f) else invalid(x)
    return json.loads((HERE / filename).read_text(), parse_constant=invalid, parse_float=number)


def close(a, b, tol=4.e-11):
    if not math.isclose(a, b, rel_tol=tol, abs_tol=tol):
        raise AssertionError(f"{a!r} does not agree with {b!r}")


def compare(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a:
            compare(a[k], b[k])
    elif isinstance(a, (list, tuple)):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            compare(x, y)
    elif isinstance(a, float):
        close(a, b)
    else:
        assert a == b


def verify_angles(data):
    rows = data["kinematic_scan"]
    assert len(rows) == 23
    keys = [(r["sqrt_s"], r["xB"], r["Q2"]) for r in rows]
    assert len(set(keys)) == 23
    tab = {q["x"]: q for q in data["Qs_table"]}
    refs = ("0.3", "0.5", "1.3")
    limits = ("25", "50", "100", "200", "400")
    assert data["scan_definition"]["Fg_tabulated_max_GeV"] >= 400.
    for row in rows:
        q = tab[row["xB"]]
        close(row["y"], row["Q2"]/(row["xB"]*row["sqrt_s"]**2))
        close(row["Qs_au_over_Q"], q["Qs_rcbk_au_cA10"]/math.sqrt(row["Q2"]))
        log_step = math.log(q["Qs_rcbk_au_cA10"]/q["Qs_rcbk_au_cA05"])
        for item in row["diagnostic_only_40rad"].values():
            close(item["H_limit_fixed_cut"],
                  (math.log(2)-7./12.)*item["ell_second_moment"])
            close(item["theta_Q_over_Qs"], item["theta"]/row["Qs_au_over_Q"])
        for ref in refs:
            H0 = 0.
            for cut in limits:
                item = row["by_cut"][cut][ref]
                for key in TARGETS:
                    h = item[key]
                    assert 0. < h["theta"] < float(ref) and abs(h["residual"]) < 1.e-8
                    if cut == "200":
                        idx = data["scan_definition"]["H_ll_angles"].index(float(ref))
                        close(h["H_ref"], row["H_ll"][key][idx])
                assert item["au10"]["H_ref"] > H0
                H0 = item["au10"]["H_ref"]
                close(item["au10"]["theta_Q_over_Qs"], item["au10"]["theta"]/row["Qs_au_over_Q"])
                close(item["log_secant"], math.log(item["au10"]["theta"]/item["au05"]["theta"])/log_step)

    for limit in limits:
        s = data["cutoff_summary"][limit]
        diag = [r["diagnostic_only_40rad"][limit]["theta"]/r["Qs_au_over_Q"] for r in rows]
        compare([min(diag), max(diag)], s["diagnostic_only_40rad"])
        for ref in refs:
            h = [r["by_cut"][limit][ref]["au10"]["theta"] for r in rows]
            coeff = [a/r["Qs_au_over_Q"] for a, r in zip(h, rows)]
            compare([min(h), max(h)], s[ref]["au10_theta_range"])
            compare([min(coeff), max(coeff)], s[ref]["au10_theta_Q_over_Qs_range"])
            assert sum(t <= .5 for t in h) == s[ref]["n_au10_le_0p5"]
            assert sum(r["by_cut"][limit][ref]["au10"]["theta"] > r["by_cut"][limit][ref]["p"]["theta"]
                       for r in rows) == s[ref]["n_au10_above_p"]
            ls = [r["by_cut"][limit][ref]["log_secant"] for r in rows]
            compare([min(ls), max(ls)], s[ref]["log_secant_range"])
            for field, test in (("theta", "max_abs_rel_theta"), ("H_ref", "max_abs_rel_H")):
                for key in TARGETS:
                    err = max(abs(r["by_cut"][limit][ref][key][field] / r["by_cut"]["200"][ref][key][field]-1.)
                              for r in rows)
                    close(err, s[ref][key+"_relative_to"]["200"][test])
    for ref in refs:
        h200 = [r["by_cut"]["200"][ref]["au10"]["theta"] for r in rows]
        chk = data["checks"][ref]
        for k in ("finer_quadrature", "finer_F_grid", "lower_l_min"):
            vals = [r["au10_checks"][k][ref]["au10"]["theta"] for r in rows]
            close(max(abs(v / a - 1.) for v, a in zip(vals, h200)), chk[k + "_max_abs_relative"])
        if ref in ("0.5", "1.3"):
            full_rel = [r["au10_checks"]["full_dipole"][ref]["theta"] / a - 1. for r, a in zip(rows, h200)]
            compare([min(full_rel), max(full_rel)], chk["full_over_LL_minus_one_range"])
    sm = data["cutoff_summary"]
    assert sm["200"]["0.5"]["n_au10_le_0p5"] == 23
    assert sm["200"]["1.3"]["n_au10_le_0p5"] == 3
    assert sm["25"]["0.5"]["au10_relative_to"]["200"]["max_abs_rel_theta"] < .00190
    assert sm["25"]["1.3"]["au10_relative_to"]["200"]["max_abs_rel_theta"] < .01557
    assert sm["400"]["0.5"]["au10_relative_to"]["200"]["max_abs_rel_theta"] < .0000251
    for row in data["checks"]["azimuthal_average"]:
        assert row["max_abs_rel"] < 1.e-12
    audit = read("angle_audit.json")
    assert len(audit["checks"]) == 4 and audit["max_abs_residual"] < 4.e-6
    assert audit["max_relative_height_change"] < 1.7e-5
    assert audit["max_relative_full_root_change"] < 3.5e-6
    all_res, all_hdiff, all_fdiff = [], [], []
    for test in audit["checks"]:
        r = rows[keys.index((test["sqrt_s"], test["xB"], test["Q2"]))]
        for cut, diag in test["LL"].items():
            for ref, v in diag.items():
                close(v["H_reference"] / r["by_cut"][cut][ref]["au10"]["H_ref"]-1.,
                      v["H_ref_relative_difference"])
                all_res.append(abs(v["root_residual"]))
                all_hdiff.append(abs(v["H_ref_relative_difference"]))
        for ref, fv in test["full"].items():
            close(fv["nominal"], r["au10_checks"]["full_dipole"][ref]["theta"])
            close(fv["refined"] / fv["nominal"] - 1., fv["relative_change"])
            all_fdiff.append(abs(fv["relative_change"]))
    close(max(all_res), audit["max_abs_residual"])
    close(max(all_hdiff), audit["max_relative_height_change"])
    close(max(all_fdiff), audit["max_relative_full_root_change"])
    print("Angle checks passed for 23 points, 5 upper limits and 3 finite references.")


def jackknife(vals):
    n = len(vals)
    mean = math.fsum(vals)/n
    return math.sqrt((n-1)/n * math.fsum((v-mean)**2 for v in vals))


def scalar_profile(batches, obs, skipped=None, field="bands", nbins=3):
    result = []
    for target in ("p", "au10", "au05"):
        subset = [v[target] for i, v in enumerate(batches) if i != skipped]
        # Start from total energy sums, not the mean of already normalized ratios.
        totals = [math.fsum(x[field][obs][j]*x["n_done"] for x in subset) for j in range(nbins)]
        result.append([s/math.fsum(totals) for s in totals])
    return result


def verify_group(name, result, parton, seen):
    raw = read("replicas/"+name+".json")
    batches = raw["batches"]
    d = raw["design"]
    assert d == result["design"]
    assert len(batches) == d["n_batches"]
    for target in TARGETS:
        accepted = 0
        failed = 0
        for v in batches:
            row = v[target]
            assert row["n_done"] + row["n_failed"] == d["n_each"]
            accepted += row["n_done"]
            failed += row["n_failed"]
            for seedname in ("numpy_seed", "pythia_seed"):
                seed = row[seedname]
                assert seed not in seen
                seen.add(seed)
            for j in range(3):
                x = row["counts"]
                assert x["had_EQ2"][j] == x["had_EQ2_from_ge"][j]+x["had_EQ2_from_lt"][j]
        assert accepted == result["accepted"][target]
        assert failed == result["rejected"][target]
    qs = next(x for x in parton["Qs_table"] if x["x"] == d["xB"])
    denom = math.log(qs["Qs_rcbk_au_cA05"])-math.log(qs["Qs_rcbk_au_cA10"])
    assert denom < 0.
    first = {}
    for obs in ("hard_qq", "hard_EQ2", "had_all", "had_EQ2"):
        summary = result["observables"][obs]["profile"]
        heights = [scalar_profile(batches, obs, j) for j in [None, *range(len(batches))]]
        for j in range(3):
            r = [a[1][j]/a[0][j] for a in heights]
            c = [a[2][j]/a[0][j] for a in heights]
            if j == 0:
                first[obs] = r
            diff = [half-full for half, full in zip(c, r)]
            for key, series in (("R1", r), ("R05", c), ("delta_R", diff),
                                ("secant_cA", [-2*x for x in diff]),
                                ("secant_log_Qs", [x/denom for x in diff])):
                close(series[0], summary[key]["value"][j])
                close(jackknife(series[1:]), summary[key]["mc_se"][j])
            close(summary["cov_R1_R05"][j],
                  (jackknife(r[1:])**2+jackknife(c[1:])**2-jackknife(diff[1:])**2)/2)
    # A matched comparison uses the covariance of the two stages.
    for obs, hard in (("had_all", "hard_qq"), ("had_EQ2", "hard_EQ2")):
        changes = [h-p for h,p in zip(first[obs],first[hard])]
        item = result["matched"][obs]["R_had_minus_hard"]
        close(changes[0], item["value"])
        close(jackknife(changes[1:]), item["mc_se"])
        # Independently check energy_had_over_hard per target in band 0.
        for it, target in enumerate(TARGETS):
            ratios_e = []
            for skipped in [None, *range(len(batches))]:
                sub = [v[target] for i, v in enumerate(batches) if i != skipped]
                num = math.fsum(x["bands"][obs][0]*x["n_done"] for x in sub)
                den = math.fsum(x["bands"][hard][0]*x["n_done"] for x in sub)
                ratios_e.append(num/den)
            er = result["matched"][obs]["energy_had_over_hard"]
            close(ratios_e[0], er["value"][it])
            close(jackknife(ratios_e[1:]), er["mc_se"][it])
    # Independently check event_class_fraction_ge and xg_clipped per target.
    for it, target in enumerate(TARGETS):
        f_ge, clips = [], []
        for skipped in [None, *range(len(batches))]:
            sub = [v[target] for i, v in enumerate(batches) if i != skipped]
            ge = math.fsum(x["bands"]["had_EQ2_from_ge"][0]*x["n_done"] for x in sub)
            tot = math.fsum(x["bands"]["had_EQ2"][0]*x["n_done"] for x in sub)
            f_ge.append(ge/tot)
            clips.append(math.fsum(x["frac_xg_clipped"] for x in sub)/len(sub))
        close(f_ge[0], result["matched"]["event_class_fraction_ge"]["value"][it])
        close(jackknife(f_ge[1:]), result["matched"]["event_class_fraction_ge"]["mc_se"][it])
        close(clips[0], result["xg_clipped"]["value"][it])
        close(jackknife(clips[1:]), result["xg_clipped"]["mc_se"][it])
    # Independently check separate_target_check variance decomposition (Section 4.2).
    for obs in ("had_all", "had_EQ2"):
        full_h = scalar_profile(batches, obs, None)
        parts = {}
        for it, target in enumerate(TARGETS):
            changes = []
            for j in range(len(batches)):
                h = [list(row) for row in full_h]
                h[it] = scalar_profile(batches, obs, j)[it]
                changes.append(h[2][0]/h[0][0] - h[1][0]/h[0][0])
            parts[target] = jackknife(changes)**2
        stc = result["separate_target_check"][obs]
        for target in TARGETS:
            close(parts[target], stc["variance_parts"][target])
        close(math.sqrt(math.fsum(parts.values())), stc["mc_se"])
    # Independently check the 8-bin fine profile (Appendix D / profiles.png) when present.
    if "fine_edges" in d:
        nb = len(d["fine_edges"]) - 1
        for obs in ("hard_qq", "hard_EQ2", "had_all", "had_EQ2"):
            fsum = result["fine"][obs]
            fheights = [scalar_profile(batches, obs, j, field="fine", nbins=nb)
                        for j in [None, *range(len(batches))]]
            for j in range(nb):
                r = [a[1][j]/a[0][j] for a in fheights]
                c = [a[2][j]/a[0][j] for a in fheights]
                diff = [half-full for half, full in zip(c, r)]
                for key, series in (("R1", r), ("R05", c), ("delta_R", diff)):
                    close(series[0], fsum[key]["value"][j])
                    close(jackknife(series[1:]), fsum[key]["mc_se"][j])
                for it in range(3):
                    sh = [a[it][j] for a in fheights]
                    close(sh[0], fsum["normalized_shapes"]["value"][it][j])
                    close(jackknife(sh[1:]), fsum["normalized_shapes"]["mc_se"][it][j])
    det = next(r for r in parton["deterministic_light_bands"]
               if all(r[k] == d[k] for k in ("sqrt_s", "xB", "Q2")))
    assert det["band_edges"] == d["band_edges"]
    r = result["observables"]["had_EQ2"]["profile"]["R1"]
    for cut, item in result["fixed_x_reference"].items():
        close(det[cut]["au10"][0], item["Rdet"])
        close((1.-r["value"][0])/(1.-item["Rdet"]), item["D"]["value"])
        close(r["mc_se"][0]/abs(1.-item["Rdet"]), item["D"]["mc_se"])


def verify_derived_summaries(summary):
    """Scalar verification of 60k fifths (Appendix D) and Lund variations (Appendix E)."""
    raw = read("replicas/" + CENTRAL + ".json")
    batches = raw["batches"]
    step = summary["octet"][CENTRAL]["log_Qs1_over_Qs05"]
    for obs in ("had_all", "had_EQ2"):
        saved = summary["nominal_60k_checks"][obs]
        drs = []
        for g_idx in range(5):
            chunk = batches[g_idx*6:(g_idx+1)*6]
            heights = [scalar_profile(chunk, obs, j) for j in [None, *range(6)]]
            r = [a[1][0]/a[0][0] for a in heights]
            c = [a[2][0]/a[0][0] for a in heights]
            diff = [h-f for h, f in zip(c, r)]
            drs.append(diff[0])
            rec = saved["groups_of_60000"][g_idx]
            for key, series in (("R1", r), ("R05", c), ("delta_R", diff),
                                ("secant_log_Qs", [-x/step for x in diff])):
                close(series[0], rec[key]["value"])
                close(jackknife(series[1:]), rec[key]["mc_se"])
        close(min(drs), saved["range_delta_R"][0])
        close(max(drs), saved["range_delta_R"][1])
        mean_dr = math.fsum(drs)/5.0
        se5 = math.sqrt(math.fsum((x-mean_dr)**2 for x in drs)/(4.0*5.0))
        close(se5, saved["se_from_five_groups"])
    for tune in ("central_hard", "central_soft"):
        for obs in ("had_all", "had_EQ2"):
            a = summary["octet"][CENTRAL]["observables"][obs]["profile"]
            b = summary["octet"][tune]["observables"][obs]["profile"]
            comp = summary["changes_relative_to_nominal"][tune][obs]
            for key in ("R1", "R05", "delta_R", "secant_log_Qs"):
                close(b[key]["value"][0] - a[key]["value"][0], comp[key]["value"])
                close(math.hypot(a[key]["mc_se"][0], b[key]["mc_se"][0]), comp[key]["mc_se"])


def verify_historical(blocks, summary, old):
    """Scalar replay using the ten unnormalized block heights and a shared deletion."""
    def shape(x, obs, skip):
        rows = [v for i, v in enumerate(x[obs]) if i != skip]
        assert len(rows) == (10 if skip is None else 9)
        return math.fsum(v[0] for v in rows)/math.fsum(a for v in rows for a in v)
    a = blocks["facility"]
    b, c = blocks["baseline_beta05_1"], blocks["cA_0p5_weak_sat"]
    for name, p, au, p2, weak in (
        ("facility", a["p"], a["au10"], a["p"], a["au05"]),
        ("variants", b["p"], b["au"], c["p"], c["au"]),
    ):
        for obs in ("had_all", "had_EQ2"):
            shift = []
            for skip in [None, *range(10)]:
                ratio = shape(au, obs, skip)/shape(p, obs, skip)
                ratio2 = shape(weak, obs, skip)/shape(p2, obs, skip)
                shift.append(ratio2-ratio)
            hist = summary["original_conditional_MC"][name][obs]
            close(shift[0], hist["delta_R"]["value"])
            close(jackknife(shift[1:]), hist["delta_R"]["mc_se"])
            close(2*jackknife(shift[1:]), hist["secant_cA"]["mc_se"])
    variants = summary["historical_10k"]["variants"]
    assert len(variants) == 11
    for obs in ("had_all", "had_EQ2"):
        vals = [old["eic_140_systematics"][k][obs]["R_lo"] for k in variants]
        errs = [old["eic_140_systematics"][k][obs]["R_lo_err"] for k in variants]
        rec = summary["historical_10k"]["values"][obs]
        close((max(vals) - min(vals))/2.0, rec["descriptive_half_range"])
        compare([min(vals), max(vals)], rec["original_symmetric_range"])
        compare([min(errs), max(errs)], rec["single_run_error_range"])


def no_singlet(obj):
    if isinstance(obj, dict):
        return {k: no_singlet(v) for k, v in obj.items() if "singlet" not in k}
    if isinstance(obj, list):
        return [no_singlet(v) for v in obj]
    return obj


def has_signed(doc, val, decimals):
    """Check that val appears with the right sign (accepting ASCII '-' or Unicode '−')."""
    mag = f"{abs(val):.{decimals}f}"
    if val < 0:
        return bool(re.search(rf"[-−]{re.escape(mag)}(?!\d)", doc))
    return bool(re.search(rf"(?<![-−\d])\+?(?:{re.escape(mag)})(?!\d)", doc))


def main(only_angles=False):
    parton = read("nec_cgc_parton_results.json")
    verify_angles(parton)
    if only_angles:
        return
    import qs_identifiability as analysis
    from tables import render

    raw, blocks = read("pythia_nec_results.json"), read("historical_blocks.json")
    summary = read("qs_identifiability_results.json")
    assert set(summary["octet"]) == set(DESIGN)
    verify_historical(blocks, summary, raw)
    print("Conditional MC comparisons passed for the two archived 10k runs.")
    seen = set()
    for name, result in summary["octet"].items():
        verify_group(name, result, parton, seen)
    verify_derived_summaries(summary)
    print(f"Paired MC, 8-bin fine profile, 60k-split, and Lund checks passed for {len(DESIGN)} ensembles and {len(seen)} distinct seeds.")
    # A common fluctuating denominator must cancel exactly for identical numerators.
    toy = np.random.default_rng(9876).uniform(0.1, 2., (12, 3, 3))
    toy[:, 2] = toy[:, 1]
    test = analysis.paired(analysis.family(toy), 0.4)
    assert test["R1"]["mc_se"][0] > 0 and test["delta_R"]["mc_se"][0] == 0
    compare(analysis.analyze(parton, no_singlet(raw), blocks), summary)
    print("Removing the archived singlet records leaves the numerical analysis unchanged.")
    assert render(parton, summary, raw) == (HERE/"tables.md").read_text()
    assert (HERE/"profiles.png").read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
    assert not any((HERE/"replicas").glob("*.partial"))
    solution = (HERE/"solution.md").read_text()
    readme = (HERE/"README.md").read_text()
    report = (HERE/"report.md").read_text()
    claim = read("result.json")
    assert claim["verdict"] == "partial"

    summary_docs = [readme, claim["claim"]]
    headline_docs = [solution, readme, claim["claim"]]
    non_archival_headline = [readme, claim["claim"]]
    detail_headline = [readme]
    public_docs = [solution, readme, report, *(v for v in claim.values() if isinstance(v, str))]

    issue_path = HERE / "ISSUE.md"
    if issue_path.is_file():
        issue = issue_path.read_text()
        assert issue.startswith("# [PC-11337] Solution:")
        for heading in (
            "### Problem",
            "### Which open part does this address?",
            "### Earlier submissions this builds on",
            "### Result",
            "### Claim",
            "### Checker verdict",
            "### Materials",
            "### Sources used",
            "### Notes",
        ):
            assert heading in issue, f"Missing heading in ISSUE.md: {heading}"
        assert "\npartial result\n" in issue and "$" not in issue
        summary_docs.append(issue)
        headline_docs.append(issue)
        non_archival_headline.append(issue)
        detail_headline.append(issue)
        public_docs.append(issue)

    response_path = HERE / "RESPONSE.md"
    if response_path.is_file():
        response = response_path.read_text()
        assert len(response.split()) <= 600
        assert response.startswith("1. ") or "\n1. " in response
        assert response.rstrip().endswith("/recheck")
        summary_docs.append(response)
        headline_docs.append(response)
        public_docs.append(response)

    # Verify key revised numbers match with exact sign across all headline documents.
    for obs in ("had_all", "had_EQ2"):
        p = summary["octet"][CENTRAL]["observables"][obs]["profile"]
        for k in ("delta_R", "secant_log_Qs"):
            for stat in ("value", "mc_se"):
                val = p[k][stat][0]
                assert all(has_signed(doc, val, 5) for doc in headline_docs), f"Missing signed {val:.5f}"
        for stat in ("value", "mc_se"):
            val_sc = p["secant_cA"][stat][0]
            assert all(has_signed(doc, val_sc, 5) for doc in [solution, *detail_headline])
        b = summary["octet"][BENCHMARK]["observables"][obs]["profile"]
        for k in ("delta_R", "secant_log_Qs"):
            for stat in ("value", "mc_se"):
                val_b = b[k][stat][0]
                assert all(has_signed(doc, val_b, 5) for doc in [solution, *detail_headline])

    # Verify 89/140 GeV matched ratios, Lund variations, and finite-reference LL range.
    b_hard = summary["octet"][BENCHMARK]["observables"]["hard_qq"]["profile"]["R1"]
    b_fin = summary["octet"][BENCHMARK]["observables"]["had_all"]["profile"]["R1"]
    c_hard = summary["octet"][CENTRAL]["observables"]["hard_qq"]["profile"]["R1"]
    c_fin = summary["octet"][CENTRAL]["observables"]["had_all"]["profile"]["R1"]
    soft = summary["changes_relative_to_nominal"]["central_soft"]["had_EQ2"]["R1"]
    sm = parton["cutoff_summary"]
    lo_h, hi_h = sm["200"]["0.5"]["au10_theta_range"]
    pct25 = sm["25"]["0.5"]["au10_relative_to"]["200"]["max_abs_rel_theta"] * 100.0
    pct400 = sm["400"]["0.5"]["au10_relative_to"]["200"]["max_abs_rel_theta"] * 100.0
    for val in (
        b_hard["value"][0], b_hard["mc_se"][0], b_fin["value"][0], b_fin["mc_se"][0],
        c_hard["value"][0], c_hard["mc_se"][0], c_fin["value"][0], c_fin["mc_se"][0],
        soft["value"], soft["mc_se"], lo_h, hi_h,
    ):
        assert all(has_signed(doc, val, 4) for doc in headline_docs), f"Missing signed {val:.4f}"
    # solution.md reports the cutoff shifts to 5 decimals; headline summaries round to 3 and 4.
    assert f"{pct25:.5f}%" in solution and f"{pct400:.5f}%" in solution
    for doc in summary_docs:
        assert f"{pct25:.3f}%" in doc and f"{pct400:.4f}%" in doc

    # Verify detailed headline numbers (facility D endpoints, both Lund tunes, and a=1.3 range).
    fac_D = [summary["octet"][k]["fixed_x_reference"]["200"]["D"]
             for k in summary["octet"] if k not in (BENCHMARK, "central_hard", "central_soft")]
    d_lo = min(fac_D, key=lambda x: x["value"])
    d_hi = max(fac_D, key=lambda x: x["value"])
    lo_13, hi_13 = sm["200"]["1.3"]["au10_theta_range"]
    pct25_13 = sm["25"]["1.3"]["au10_relative_to"]["200"]["max_abs_rel_theta"] * 100.0
    hard_all = summary["changes_relative_to_nominal"]["central_hard"]["had_all"]["R1"]
    hard_cut = summary["changes_relative_to_nominal"]["central_hard"]["had_EQ2"]["R1"]
    soft_all = summary["changes_relative_to_nominal"]["central_soft"]["had_all"]["R1"]
    for doc in detail_headline:
        for val in (
            d_lo["value"], d_lo["mc_se"], d_hi["value"], d_hi["mc_se"],
            hard_all["value"], hard_all["mc_se"], hard_cut["value"], hard_cut["mc_se"],
            soft_all["value"], soft_all["mc_se"], lo_13, hi_13,
        ):
            assert has_signed(doc, val, 4), f"Missing signed {val:.4f} in README/ISSUE"
        assert f"{pct25_13:.3f}%" in doc

    # Ensure withdrawn headline claims do not reappear in README.md, result.json, or ISSUE.md.
    forbidden = (
        "3.12–5.07", "3.12-5.07", "θ_1/2", "0.835",
        "−0.052 to 0.109", "-0.052 to 0.109", "poor determination",
        "1.5σ", "1.5 sigma", "six above π", "only one point at",
        "0.14–0.23", "0.14-0.23", "1.04–1.66", "1.04-1.66", "0.962",
        "omit Monte Carlo", "omits Monte Carlo", "omitting Monte Carlo",
    )
    for doc in non_archival_headline:
        for bad in forbidden:
            assert bad not in doc, f"Withdrawn claim token {bad!r} found in headline document"

    # Guard against accidental internal workspace paths or harness/model leaks in public files.
    leaks = (
        "<path>", "submission/", "files/original", ".tmp/", "task.md",
        "files/review.md", "files/issue.md", "python3 check.py", "format ok",
        "Segment ", "Codex", "GPT", "Claude", "Gemini",
    )
    for doc in public_docs:
        for leak in leaks:
            assert leak not in doc, f"Internal path or provenance leak {leak!r} found"
    print("Appendix, figure, README, issue, response and headline consistency checks passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--angles-only", action="store_true")
    main(parser.parse_args().angles_only)

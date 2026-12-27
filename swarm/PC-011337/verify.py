"""Data and reproduction checks for PC-011337, independent of the format checker.

Run without arguments for the submitted data. --angles-only checks just the LL
and full-dipole results. The MC check rebuilds sums and leave-outs with scalars
and math.fsum, without using the production vectorized estimator.
"""
import argparse
import json
import math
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
            for field, test in (("theta", "max_abs_rel_theta"), ("H_ref", "max_abs_rel_H")):
                for key in TARGETS:
                    err = max(abs(r["by_cut"][limit][ref][key][field] / r["by_cut"]["200"][ref][key][field]-1.)
                              for r in rows)
                    close(err, s[ref][key+"_relative_to"]["200"][test])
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
    for test in audit["checks"]:
        r = rows[keys.index((test["sqrt_s"], test["xB"], test["Q2"]))]
        for cut, diag in test["LL"].items():
            for ref, v in diag.items():
                close(v["H_reference"] / r["by_cut"][cut][ref]["au10"]["H_ref"]-1.,
                      v["H_ref_relative_difference"])
                assert abs(v["root_residual"]) <= audit["max_abs_residual"]
    print("Angle checks passed for 23 points, 5 upper limits and 3 finite references.")


def jackknife(vals):
    n = len(vals)
    mean = math.fsum(vals)/n
    return math.sqrt((n-1)/n * math.fsum((v-mean)**2 for v in vals))


def scalar_profile(batches, obs, skipped=None):
    result = []
    for target in ("p", "au10", "au05"):
        subset = [v[target] for i, v in enumerate(batches) if i != skipped]
        # Start from total energy sums, not the mean of already normalized ratios.
        totals = [math.fsum(x["bands"][obs][j]*x["n_done"] for x in subset) for j in range(3)]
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
    det = next(r for r in parton["deterministic_light_bands"]
               if all(r[k] == d[k] for k in ("sqrt_s", "xB", "Q2")))
    assert det["band_edges"] == d["band_edges"]
    r = result["observables"]["had_EQ2"]["profile"]["R1"]
    for cut, item in result["fixed_x_reference"].items():
        close(det[cut]["au10"][0], item["Rdet"])
        close((1.-r["value"][0])/(1.-item["Rdet"]), item["D"]["value"])
        close(r["mc_se"][0]/abs(1.-item["Rdet"]), item["D"]["mc_se"])


def verify_historical(blocks, summary):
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


def no_singlet(obj):
    if isinstance(obj, dict):
        return {k: no_singlet(v) for k, v in obj.items() if "singlet" not in k}
    if isinstance(obj, list):
        return [no_singlet(v) for v in obj]
    return obj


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
    verify_historical(blocks, summary)
    print("Conditional MC comparisons passed for the two archived 10k runs.")
    seen = set()
    for name, result in summary["octet"].items():
        verify_group(name, result, parton, seen)
    print(f"Paired MC checks passed for {len(DESIGN)} ensembles and {len(seen)} distinct seeds.")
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
    response = (HERE/"RESPONSE.md").read_text()
    solution = (HERE/"solution.md").read_text()
    claim = read("result.json")
    assert claim["verdict"] == "partial" and len(response.split()) <= 600
    assert response.index("\n1. ") < response.index("\n2. ") and response.rstrip().endswith("/recheck")
    for obs in ("had_all", "had_EQ2"):
        p = summary["octet"][CENTRAL]["observables"][obs]["profile"]
        for k in ("delta_R", "secant_log_Qs"):
            for stat in ("value", "mc_se"):
                val = f"{abs(p[k][stat][0]):.5f}"
                assert all(val in doc for doc in (solution, response, claim["claim"]))
        b = summary["octet"][BENCHMARK]["observables"][obs]["profile"]
        assert f"{b['delta_R']['value'][0]:.5f}" in solution
    print("Appendix, figure, response and headline consistency checks passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--angles-only", action="store_true")
    main(parser.parse_args().angles_only)

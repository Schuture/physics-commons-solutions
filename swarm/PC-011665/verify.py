#!/usr/bin/env python3
"""Consistency checks on the fit outputs and their public summaries. No refits."""
from collections import Counter
from decimal import Decimal
import json
from pathlib import Path

import render_tables as tables
import selection_audit as audit

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
SAMPLE_FIELDS = ("n_pts", "n_spectra", "n_Q", "Q_range_GeV")


def require(test, where):
    if not test:
        raise AssertionError(where)


def near(x, y, where, tol=1e-11):
    require(abs(x-y) <= tol, f"{where}: {x} vs {y}")


def all_dicts(obj):
    if isinstance(obj, dict):
        yield obj
        for val in obj.values():
            yield from all_dicts(val)
    elif isinstance(obj, list):
        for val in obj:
            yield from all_dicts(val)


def match_sample(fit, info, name):
    for field in SAMPLE_FIELDS:
        require(fit[field] == info[field], f"{name}.{field}: {fit[field]} vs {info[field]}")


def check_fit_tree(tree):
    fits = 0
    for r in all_dicts(tree):
        if "chi2_dof" in r:
            fits += 1
            require(r["success"], f"Nonconverged fit {r}")
            n_par = 3 if "p3" in r or "sigma" in r else 2
            require(r["n_pts"] - n_par == r["dof"] and r["dof"] > 0, f"dof {r}")
            near(r["chi2"] / r["dof"], r["chi2_dof"], "chi2/dof")
            require(0 < r["n_Q"] <= r["n_spectra"] <= r["n_pts"], f"sample {r}")
        if {"p", "E", "D", "d_as_E"}.issubset(r):
            for s in "ED":
                match_sample(r[s], r["p"], "sample by scheme")
                near(r[s]["as_mz"] - r["p"]["as_mz"], r["d_as_"+s], "coupling shift")
                if "ratio_p2_"+s in r:
                    near(r[s]["p2"] / r["p"]["p2"], r["ratio_p2_"+s], "second parameter ratio")
    return fits


def check_samples(f, ex, rv, a):
    wmap = a["windows"]
    main = wmap[audit.PRIMARY]
    fixed = wmap[audit.FIXED]
    info = main["revised"]
    require((a["n_input"], a["n_after_Q_cut"]) == (50, 48), "energy cut")
    require([main["old"][k] for k in SAMPLE_FIELDS] == [215, 43, 31, [52.,207.]], "former primary")
    require([info[k] for k in SAMPLE_FIELDS] == [228, 45, 33, [44.,207.]], "revised primary")
    require(set(info["zero_bins"]) == {"L3_41.4","TASSO_35.0","TASSO_44.0"}, "empty spectra")
    require(set(main["old"]["zero_bins"]) - set(info["zero_bins"]) == {"JADE_44.0","DELPHI_45.0"},
            "restored spectra")
    require(Counter(b["key"].split("_")[0] for b in main["added"]) == {"JADE":1, "DELPHI":12},
            "restored experiments")
    require(all((b["tau_lo"],b["tau_hi"]) == (0.14,0.16) for b in main["added"]), "restored bin")
    require(len(main["exactly_half"]) == 14, "inclusive ties")
    require(info["bins_by_experiment"] == dict(ALEPH=38, AMY=1, DELPHI=109, JADE=1, L3=57,
                                                OPAL=19, SLD=3), "counts by experiment")
    require([fixed["revised"][k] for k in SAMPLE_FIELDS] == [249, 48, 35, [35.,207.]], "fixed window")
    pr = f["test2_primary_dijet"]
    for name, w in wmap.items():
        new = pr[tables.FIXED] if name == audit.FIXED else f["test3_window_scan"][name]
        match_sample(new["p"], w["revised"], name)
        require(not w["dropped"] and all(b in w["exactly_half"] for b in w["added"]), name+" ties")
        if w["added"]:
            old = rv["legacy"][name]
            match_sample(old["p"], w["old"], name+" legacy")
            diff = rv["comparison"][name]
            require(diff["bins_gained"] == len(w["added"]), name+" bins gained")
            for s in "ED":
                near(new["d_as_"+s] - old["d_as_"+s], diff[f"delta_{s}_new_minus_old"], name)
        else:
            require(w["old"] == w["revised"] and name not in rv["legacy"], name+" unchanged")

    match_sample(pr[tables.PRIMARY]["p"], info, "primary")
    match_sample(pr["ME14_[(6/Q),0.15]"]["p"], info, "14 GeV cut")
    match_sample(pr["ME35_[(6/Q),0.33]"]["p"], wmap["ME35_6Q_0.33"]["revised"], "wide")
    for group in ["test2_profile_scan", "test4_np_models", "test4_quad_convergence"]:
        for k, r in f[group].items():
            match_sample(r["p"], info, group + " " + k)
    for k,r in f["test4_orders"].items():
        match_sample(r["p"], wmap["ME35_6Q_"+k[-4:]]["revised"], k)
    for k,r in {**f["test4_migration_methods"], **f["test2_omega2_float"]}.items():
        if k.startswith("ME35"):
            match_sample(r["p"], info, k)
        else:
            require(r["p"]["n_pts"] == 8 and "[6/Q," in k, k)
    for k,r in f["test4_energies"].items():
        rows = main["spectra"]
        if k == "ALEPH_91.2":
            rows = [d for d in rows if d["key"] == k]
        elif k == "Zpole_all":
            rows = [d for d in rows if 90.5 <= d["Q_GeV"] <= 92]
        elif k.startswith("LowQ"):
            rows = [d for d in rows if d["Q_GeV"] <= 92]
        elif k.startswith("HighQ"):
            rows = [d for d in rows if d["Q_GeV"] >= 129]
        match_sample(r["p"], audit.summarize(rows,"indices"), k)
    for k,r in f["test4_pythia_systematics"].items():
        require(r["p"]["n_pts"] == (8 if k.startswith("AL91_") else 13), "systematics "+k)
    for k,r in ex["pythia_sys_AL91"].items():
        require(r["p"]["n_pts"] == 9, "AL91 fixed lower "+k)
    match_sample(ex["full_gaussian_sf"]["p"], info, "Gaussian")
    for key,r in f["test5_pythia_self_closure"].items():
        qs = [35,44,66,91.2,133,161,172,189,200,206] if key.startswith("PY_ME") else [91.2]
        counts = []
        for q in qs:
            bins = [dict(tau_lo=Decimal(i)/100,tau_hi=Decimal(i+1)/100) for i in range(40)]
            counts.append(sum(audit.decimal_status(b,Decimal(str(q)),None,key[-4:])[0] for b in bins))
        require(sum(counts) == r["p"]["n_pts"], "MC bin count "+key)
        require(sum(n>0 for n in counts) == r["p"]["n_spectra"], "MC spectra "+key)


def check_migration(a):
    hd = tables.read("thrust_hepdata.json")["datasets"]
    spectra = {f"{d['exp']}_{d['Q']}": d for d in hd}
    mig = tables.read("pythia_migrations.json")
    for name in (audit.PRIMARY, audit.FIXED):
        for r in a["windows"][name]["spectra"]:
            key = r["key"]
            nearest = min(mig["meta"]["Q_grid"], key=lambda q: abs(q-r["Q_GeV"]))
            require(mig["meta"]["dataset_Q_map"][key] == nearest, key+" MC energy")
            hist = mig["baseline"][str(nearest)]["datasets"][key]
            for i in r["indices"]:
                b = spectra[key]["bins"][i]
                require(hist["edges"][i:i+2] == [b["tau_lo"], b["tau_hi"]], key+" MC edges")
                require(hist["counts_p"][i] > 0, key+" empty p bin")
                for s in "ED":
                    near(hist["counts_"+s][i] / hist["counts_p"][i],
                         hist["c_"+s][i], key+" MC ratio "+s)


def check_diagnostics(f, ex, rv, a):
    base = f["test2_primary_dijet"][tables.PRIMARY]
    same = [f["test2_profile_scan"]["default"], f["test3_window_scan"][audit.PRIMARY],
            f["test4_orders"]["N3LL'+NNLO_0.15"], f["test4_np_models"]["rgap_sf"],
            f["test4_energies"]["ME35_207"], f["test4_energies"]["ME14_207"],
            f["test4_migration_methods"]["ME35_[6/Q,0.15]_ratio_diag"],
            f["test4_quad_convergence"]["32"]]
    for repeat in same:
        for s in "pED":
            near(repeat[s]["as_mz"],base[s]["as_mz"],"repeated primary",1e-8)
    require("gauss_sf_3p" not in f["test4_np_models"], "obsolete Gaussian output")
    main = a["windows"][audit.PRIMARY]
    for fit, field in [(rv["legacy_direct_Q"], "old_indices"), (ex["interp_checks"]["direct_Q"], "indices")]:
        energies = sorted({b["Q_GeV"] for b in main["spectra"] if b[field]})
        require(all(fit[s]["Q_eval_GeV"] == energies for s in "pED"), "direct-Q grid")
    for s in "ED":
        direct = ex["interp_checks"]["direct_Q"]
        near(direct["d_as_"+s] - rv["legacy_direct_Q"]["d_as_"+s],
             rv["direct_Q_comparison"]["delta_"+s+"_new_minus_old"], "direct selection change")
        reg = ex["shift_subtraction"][s]
        for key in ("fit_after_zero","fit_after_const_c0_sub","fit_after_sub"):
            r = reg[key]
            match_sample(r,base["p"],key)
            require(r["Q_eval_GeV"] == base[s]["Q_eval_GeV"], "subtraction Q grid "+s)
            delta = r["as_mz"] - base["p"]["as_mz"]
            near(delta,r["d_as_vs_p"],"shift residual")
            near(r["d_as_orig"],base["d_as_"+s],"shift baseline")
            near(1 - abs(delta/base["d_as_"+s]),r["fraction_abs_reduced"],"reduction")
            if key == "fit_after_zero":
                near(delta,base["d_as_"+s],"identity control",1e-8)
    shifted = ex["interp_checks"]["direct_shift_E"]
    match_sample(shifted, direct["p"], "direct E diagnostic")
    require(shifted["Q_eval_GeV"] == direct["p"]["Q_eval_GeV"], "direct shift grid")
    delta = shifted["as_mz"] - direct["p"]["as_mz"]
    near(delta, shifted["d_as_vs_p"], "direct E residual")
    near(direct["d_as_E"], shifted["d_as_orig"], "direct E baseline")
    near(1-abs(delta / direct["d_as_E"]), shifted["fraction_abs_reduced"], "direct reduction")
    for name, r in rv["ratio_edge_check"]["refits"].items():
        match_sample(r["aligned"]["p"],a["windows"][name]["revised"],name+" edge check")
        for s in "ED":
            near(r["aligned"]["d_as_"+s] - f["test3_window_scan"][name]["d_as_"+s],
                 r["change_"+s], "aligned ratio effect")


def check_public(f, ex, rv, a):
    info = json.loads((ROOT / "result.json").read_text())
    base = f["test2_primary_dijet"][tables.PRIMARY]
    fixed = f["test2_primary_dijet"][tables.FIXED]
    p = info["primary"]
    match_sample(p, base["p"], "public primary")
    match_sample(info["fixed_window"],fixed["p"],"public fixed")
    old = info["selection_change"]
    main = a["windows"][audit.PRIMARY]
    for key, src in [("old_bins","n_pts"), ("old_spectra","n_spectra"), ("old_n_Q","n_Q"),
                     ("old_Q_range_GeV","Q_range_GeV")]:
        require(old[key] == main["old"][src], "public "+key)
    require(set(old["old_zero_bin_spectra"]) == set(main["old"]["zero_bins"]), "old empty")
    require(set(p["zero_bin_spectra"]) == set(main["revised"]["zero_bins"]), "new empty")
    require(len(info["scan_lower_6GeV_over_Q"]) == len(audit.WINDOWS)-1, "scan length")
    for w in info["scan_lower_6GeV_over_Q"]:
        name = f"ME35_6Q_{w['tau_max']:.2f}"
        match_sample(w,a["windows"][name]["revised"],"public scan "+name)
        require(w["old_bins"] == a["windows"][name]["old"]["n_pts"], "public scan former count")
        for s in "ED":
            near(w["d_as_"+s],f["test3_window_scan"][name]["d_as_"+s],name+" public shift",5.1e-7)
    direct = ex["interp_checks"]["direct_Q"]
    summary = info["primary_direct_Q"]
    for field in ("n_Q", "n_pts"):
        require(direct["p"][field] == summary[field], "public direct "+field)
    require(p["dof"] == base["p"]["dof"] and p["eligible_spectra"] == a["n_after_Q_cut"], "public counts")
    for s in "pED":
        near(summary["as_"+s],direct[s]["as_mz"],"public direct coupling",5.1e-7)
        for dest,src,places in [("as_mz","as_mz",6),("as_err","as_err",6),
                                ("Omega1_GeV","p2",6),("Omega1_err_GeV","p2_err",6),
                                ("chi2_dof","chi2_dof",3),("corr","corr_01",3)]:
            near(p[s][dest],base[s][src],s+"."+dest,0.51*10**(-places))
    for s in "ED":
        near(p["d_as_"+s],base["d_as_"+s],"public delta "+s,5.1e-7)
        near(info["fixed_window"]["d_as_"+s],fixed["d_as_"+s],"fixed delta "+s,5.1e-7)
        near(summary["d_as_"+s],direct["d_as_"+s],"direct delta "+s,5.1e-7)
        diag = ex["shift_subtraction"][s]["fit_after_sub"]
        near(info["shift_diagnostic"]["d_as_"+s],diag["d_as_vs_p"],"diagnostic delta "+s,5.1e-8)
        near(info["shift_diagnostic"]["fraction_reduced_"+s],diag["fraction_abs_reduced"],
             "diagnostic reduction "+s,5.1e-5)
    near(info["selection_change"]["old_d_as_E"],rv["legacy"][audit.PRIMARY]["d_as_E"],"old E-p",5.1e-7)
    for file in ("issue.md","README.md","solution.md","RESPONSE.md"):
        doc = (ROOT/file).read_text()
        for number in (str(p["n_pts"]),str(p["n_spectra"]),f"{p['p']['as_mz']:.6f}",
                       f"{p['E']['as_mz']:.6f}",f"{p['d_as_E']:+.6f}"):
            require(number in doc, file + " missing " + number)
    require((ROOT/"tables.md").read_text() == tables.build(), "tables.md differs from JSON")


def main():
    for path in [*DATA.glob("*.json"),ROOT/"result.json"]:
        json.dumps(json.loads(path.read_text()),allow_nan=False)
    f, ex, rv = [tables.read(name) for name in ("fit_results.json","extra_checks.json","review_checks.json")]
    a = audit.make_audit()
    require(a == tables.read("bin_selection.json"), "decimal audit changed")
    n = sum(check_fit_tree(tree) for tree in (f,ex,rv))
    check_samples(f,ex,rv,a)
    check_migration(a)
    check_diagnostics(f,ex,rv,a)
    check_public(f,ex,rv,a)
    print(f"Verified {n} fit records, selection totals, direct energy grids, shifts and public summaries.")


if __name__ == "__main__":
    main()

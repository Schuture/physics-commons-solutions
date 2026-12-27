#!/usr/bin/env python3
"""Reproduce the before/after comparison and check auxiliary wide-window bins.

--primary refits just the corrected p, E and D samples from the input spectra
and migration histograms. With no argument the script also refits the former
mask for every changed window, compares the two primary masks without Q
interpolation, and tests the wide-window ratios at gaps in the spectra.
"""
import argparse
import copy
import json
import math

import numpy as np

import run_fits as rf
import selection_audit as audit


def triplet(data, ns, interpolate_Q=True):
    """Same order, defaults and starting points as run_ped_triplet."""
    out = {}
    init = None
    for sch in "pED":
        fit = rf.fit_datasets(data[sch], ns, init=init, interpolate_Q=interpolate_Q)
        if not fit["success"]:
            raise ArithmeticError(f"Fit failed for {sch}")
        if sch == "p":
            init = [fit["as_mz"], fit["p2"]]
        out[sch] = fit
    for sch in "ED":
        out[f"d_as_{sch}"] = out[sch]["as_mz"] - out["p"]["as_mz"]
        out[f"ratio_p2_{sch}"] = out[sch]["p2"] / out["p"]["p2"]
    print(f"  n={out['p']['n_pts']}  spectra={out['p']['n_spectra']}  "
          f"dE={out['d_as_E']:+.8f}  dD={out['d_as_D']:+.8f}")
    return out


def old_data(hd, mig, window):
    """Restrict the default ratio/diagonal data to the old binary64 mask.

    The audit checks that the old set is a subset for the supplied windows.
    Subsetting C^{-1} here is valid for the diagonal covariance only.
    """
    if window["dropped"]:
        raise ValueError("This diagnostic assumes the revised mask contains the old one.")
    indices = {r["key"]: r["old_indices"] for r in window["spectra"]}
    lower = window["tau_min"]
    fn = rf.lower_6Q if isinstance(lower, str) else lambda q: lower
    data = {}
    for sch in "pED":
        data[sch] = []
        full = rf.prepare_datasets(hd, mig, scheme=sch, mig_method="ratio", cov_mode="diag",
                                   tau_min_fn=fn, tau_max=window["tau_max"])
        for d in full:
            sel = indices[d["key"]]
            if not sel:
                continue
            keep = np.isin(d["sel"], sel)
            if d["sel"][keep].tolist() != sel:
                raise AssertionError((d["key"], sel))
            inv = d["C_inv"]
            if np.count_nonzero(inv - np.diag(np.diag(inv))):
                raise AssertionError("Non-diagonal inverse in the legacy comparison")
            data[sch].append({**d, "sel": d["sel"][keep], "y_obs": d["y_obs"][keep],
                              "C_inv": inv[np.ix_(keep, keep)]})
        if rf.sample_info(data[sch])["n_pts"] != window["old"]["n_pts"]:
            raise AssertionError("Legacy count mismatch")
    return data


def cumulative_counts(block, edge):
    """All histograms in an energy block use exactly the same simulated events."""
    estimates = set()
    for hist in [block["univ_50"], *block["datasets"].values()]:
        if hist["edges"][0] != 0.0:
            continue
        for i, v in enumerate(hist["edges"]):
            # The universal grid is multiples of 0.01 from np.linspace.
            if math.isclose(edge, v, abs_tol=1e-14, rel_tol=0.0):
                estimates.add(tuple(sum(hist[f"counts_{s}"][:i]) for s in "pED"))
    if len(estimates) != 1:
        raise ValueError((block["Q"], edge, estimates))
    return estimates.pop()


def ratio_edge_check(hd, mig, ns, fits):
    """Preserve the supplied MC for the main comparison. Assess gapped bins separately."""
    aligned = copy.deepcopy(mig)
    gaps = []
    primary_sel = {d["key"]: d["sel"].tolist() for d in rf.prepare_datasets(hd, mig)}
    for d in hd:
        key = f"{d['exp']}_{d['Q']}"
        q_mc = aligned["meta"]["dataset_Q_map"][key]
        block = aligned["baseline"][str(q_mc)]
        hist = block["datasets"][key]
        for i, b in enumerate(d["bins"]):
            lo, hi = b["tau_lo"], b["tau_hi"]
            mc_edges = hist["edges"][i:i+2]
            if [lo, hi] == mc_edges:
                continue
            start = cumulative_counts(block, lo)
            end = cumulative_counts(block, hi)
            counts = {s: z - a for s, z, a in zip("pED", end, start)}
            original = {s: hist[f"c_{s}"][i] for s in "ED"}
            updated = {s: counts[s] / counts["p"] for s in "ED"}
            for s in "ED":
                hist[f"c_{s}"][i] = updated[s]
            selected = primary_sel.get(key, [])
            transitions = {}
            for sch in "ED":
                T = hist["T_" + sch]
                transitions[sch] = {
                    "from_primary": sum(T[j][i] for j in selected),
                    "to_primary": sum(T[i][j] for j in selected),
                }
                if any(transitions[sch].values()):
                    raise ValueError("Gapped bin overlaps a primary matrix migration.")
            gaps.append(dict(key=key, index=i, Q_MC_GeV=q_mc, experimental_edges=[lo, hi],
                             primary_transition_counts=transitions,
                             histogram_edges=mc_edges, counts=counts,
                             supplied_ratios=original, aligned_ratios=updated))
    out = {"mismatches": gaps, "refits": {}}
    for key, limits in audit.WINDOWS.items():
        lower, upper = limits
        fn = rf.lower_6Q if lower is None else lambda q: float(lower)
        selected = rf.prepare_datasets(hd, mig, tau_min_fn=fn, tau_max=float(upper))
        active = {(d["key"], i) for d in selected for i in d["sel"]}
        n_gap = sum((m["key"], m["index"]) in active for m in gaps)
        if not n_gap:
            continue
        if key in (audit.PRIMARY, audit.FIXED):
            raise ValueError("A migration edge differs in a dijet fit.")
        trip = rf.run_ped_triplet(hd, aligned, ns, label=key+" aligned",
                                  tau_min_fn=fn, tau_max=float(upper))
        ref = fits["test3_window_scan"][key]
        out["refits"][key] = {"affected_bins": n_gap, "aligned": trip,
                               "change_E": trip["d_as_E"] - ref["d_as_E"],
                               "change_D": trip["d_as_D"] - ref["d_as_D"]}
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--primary", action="store_true", help="print the primary refit and exit")
    args = parser.parse_args()
    hd = json.loads((rf.DATA / "thrust_hepdata.json").read_text())["datasets"]
    mig = json.loads((rf.DATA / "pythia_migrations.json").read_text())
    ns = rf.tt.NonSingularModel(rf.DATA / "weinzierl_thrust.json")
    if args.primary:
        primary = rf.run_ped_triplet(hd, mig, ns)
        print(json.dumps(primary, indent=2, allow_nan=False))
        return
    fits = json.loads((rf.DATA / "fit_results.json").read_text())
    extra = json.loads((rf.DATA / "extra_checks.json").read_text())
    selections = audit.make_audit()
    out = {"legacy": {}, "comparison": {}}
    for name, w in selections["windows"].items():
        revised = (fits["test2_primary_dijet"]["ME35_[0.05,0.15]"] if name == audit.FIXED
                   else fits["test3_window_scan"][name])
        if not w["added"] and not w["dropped"]:
            continue
        print("Former binary64 selection", name)
        old = old_data(hd, mig, w)
        legacy = triplet(old, ns)
        out["legacy"][name] = legacy
        out["comparison"][name] = {
            "bins_gained": revised["p"]["n_pts"] - legacy["p"]["n_pts"],
            "delta_E_new_minus_old": revised["d_as_E"] - legacy["d_as_E"],
            "delta_D_new_minus_old": revised["d_as_D"] - legacy["d_as_D"],
        }
        if name == audit.PRIMARY:
            print("Former mask, evaluating at each contributing Q")
            direct_old = triplet(old, ns, interpolate_Q=False)
            direct_new = extra["interp_checks"]["direct_Q"]
            out["legacy_direct_Q"] = direct_old
            out["direct_Q_comparison"] = {
                "delta_E_new_minus_old": direct_new["d_as_E"] - direct_old["d_as_E"],
                "delta_D_new_minus_old": direct_new["d_as_D"] - direct_old["d_as_D"],
            }
    out["ratio_edge_check"] = ratio_edge_check(hd, mig, ns, fits)
    (rf.DATA / "review_checks.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print("WROTE data/review_checks.json")


if __name__ == "__main__":
    main()

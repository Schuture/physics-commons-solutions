#!/usr/bin/env python3
"""Offline reanalysis of the posted PC-010855 pairs.

Run from any directory. NumPy is used for the original group bootstrap.
Use --figures to regenerate PNGs (also needs Matplotlib), or --check to
compare the distributed numbers and pair decisions to a fresh calculation.
No structure or model downloads are part of this analysis.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import os
from collections import Counter
from pathlib import Path

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"
import numpy as np

from decision_rules import (
    AUDITED, COD, EXTERNAL, LINKED, PROXY, REF140, TIERS, disagreements,
    evidence, geometric_match, near_distinct, overlay, r0, r1, r2, replay_dft,
)

HERE = Path(__file__).resolve().parent
BENCHMARK = HERE / "benchmark_postgeom_fixed.json"
CONVERGENCE = HERE / "conv_check_f64.json"
N_BOOT, SEED = 2000, 42
PRIMARY = ("R0", "R1", "R2")
RULES = {
    "R0": r0,
    "R1": r1,
    "R2": r2,
    "PXS >= 0.965": lambda p: p["geom"]["pxs_raw"] >= 0.965,
    "COMPACK-20 < 0.30 A": lambda p: overlay(p["geom"], 0.30),
    "COMPACK-20 < 0.50 A": lambda p: overlay(p["geom"]),
    "VC-PWDF < 0.03": lambda p: p["geom"]["vc_pwdf"] < 0.03,
    "VC-PWDF-super < 0.03": lambda p: p["geom"]["vc_pwdf_super"] < 0.03,
    "VC-PWDF-super < 0.05": lambda p: p["geom"]["vc_pwdf_super"] < 0.05,
    "COMPACK(0.50) AND VC-PWDF(<0.03)": lambda p: (
        overlay(p["geom"]) and p["geom"]["vc_pwdf"] < 0.03),
    "COMPACK(0.50) OR VC-PWDF(<0.03)": lambda p: (
        overlay(p["geom"]) or p["geom"]["vc_pwdf"] < 0.03),
    "Post-min |dE_lat| <= 1.0 kJ/mol only": lambda p: p["energy"]["dE_lat_kj"] <= 1.0,
    "Post-min |dE_lat| <= 3.0 kJ/mol only": lambda p: p["energy"]["dE_lat_kj"] <= 3.0,
    "R1t": lambda p: geometric_match(p["post_geom"], 0.40, 0.04),
    "R1t + gap <= 1.0": lambda p: (
        geometric_match(p["post_geom"], 0.40, 0.04) and p["energy"]["dE_lat_kj"] <= 1.0),
    "R2(2.5)": lambda p: r2(p, 2.5),
    "R2(3.0)": lambda p: r2(p, 3.0),
    "R2(4.0)": lambda p: r2(p, 4.0),
    "R1 + gap per atom <= 0.25": lambda p: r1(p) and p["energy"]["dE_atom_kj"] <= 0.25,
}
# These scores are separate diagnostics, not continuous versions of R0/R1/R2.
SCORES = {
    "PXS": lambda p: p["geom"]["pxs_raw"],
    "COMPACK-20": lambda p: -p["geom"]["rmsd_20"] - 0.5 * (20 - p["geom"]["n_match"]),
    "VC-PWDF": lambda p: -p["geom"]["vc_pwdf"],
    "VC-PWDF-super": lambda p: -p["geom"]["vc_pwdf_super"],
    "Post-min COMPACK-20": lambda p: (
        -p["post_geom"]["rmsd_20"] - 0.5 * (20 - p["post_geom"]["n_match"])),
    "Post-min VC-PWDF-super": lambda p: -p["post_geom"]["vc_pwdf_super"],
    "Post-min |dE_lat|": lambda p: -p["energy"]["dE_lat_kj"],
}


def force(p):
    return max(p["energy"]["fmax_a"], p["energy"]["fmax_b"])


def validate(pairs):
    """Check the retained rows without changing, relabelling or omitting them."""
    if len(set(p["id"] for p in pairs)) != len(pairs):
        raise ValueError("Duplicate pair identifiers")
    for p in pairs:
        pid = p["id"]
        if p["label"] not in (0, 1) or p["tier"] not in TIERS:
            raise ValueError(f"Unexpected tier or label in {pid}")
        proxy = p["tier"] in PROXY
        if proxy != ("dft_check" in p):
            raise ValueError(f"DFT provenance mismatch in {pid}")
        if proxy:
            d = p["dft_check"]
            if not all(math.isfinite(x) and x >= 0 for x in
                       (d["nm"], d["rmsd"], d["vc"], p["dE_dft_kj"])):
                raise ValueError(f"Invalid DFT fields in {pid}")
            if replay_dft(p) != p["label"]:
                raise ValueError(f"DFT label mismatch or gray zone in {pid}")
        for g in (p["geom"], p["post_geom"]):
            if g["n_match"] not in range(21) or not all(
                math.isfinite(g[k]) for k in ("pxs_raw", "rmsd_20", "vc_pwdf", "vc_pwdf_super")
            ):
                raise ValueError(f"Invalid geometry fields in {pid}")
        e = p["energy"]
        if e["engine"] != "mace" or not all(
            math.isfinite(e[k]) and e[k] >= 0
            for k in ("dE_lat_kj", "dE_atom_kj", "fmax_a", "fmax_b")
        ):
            raise ValueError(f"Invalid energy fields in {pid}")


def select(pairs):
    """Fixed provenance groups and overlapping diagnostics. No thresholds fitted."""
    def tier_in(tiers):
        return [p for p in pairs if p["tier"] in tiers]

    sets = {
        "all_869": pairs,
        "dft_proxy_680": tier_in(PROXY),
        "other_189": tier_in(EXTERNAL + AUDITED + LINKED),
        "external_116": tier_in(EXTERNAL),
        "cod_99": tier_in(COD),
        "controls_73": tier_in(AUDITED + LINKED),
        "linked_71": tier_in(LINKED),
        "exp_pv18_x23_140": tier_in(REF140),
        "exp_pv18_x23_no_dupes_138": tier_in(EXTERNAL + ("x23_expt_vs_dft",)),
        "no_pv18_dupes_867": [p for p in pairs if p["tier"] not in AUDITED],
    }
    for tier in TIERS:
        sets["tier_" + tier] = tier_in((tier,))
    masks = {"near_ident_diff": near_distinct}
    for kind in disagreements(pairs[0]):
        masks[kind] = lambda p, k=kind: disagreements(p)[k]
    # Keep the original masks intact and also cross-tabulate by label source.
    cross = {
        "": "all_869", "_dft_proxy": "dft_proxy_680", "_other": "other_189",
        "_external": "external_116", "_cod": "cod_99", "_ref140": "exp_pv18_x23_140",
    }
    for kind, match in masks.items():
        for suffix, name in cross.items():
            sets[kind + suffix] = [p for p in sets[name] if match(p)]
    sets["both_fmax_le_005"] = [p for p in pairs if force(p) <= 0.05]
    sets["any_fmax_gt_005"] = [p for p in pairs if force(p) > 0.05]
    sets["any_fmax_gt_010"] = [p for p in pairs if force(p) > 0.10]
    sets["non_bt_ix_837"] = [p for p in pairs if p["compound"] != "bt_ix"]
    sets["dft_proxy_le_005"] = [p for p in sets["dft_proxy_680"] if force(p) <= 0.05]
    sets["other_189_le_005"] = [p for p in sets["other_189"] if force(p) <= 0.05]
    return sets


def ratio(numerator, denominator):
    return numerator / denominator if denominator else None


def calc_metrics(pairs, preds):
    """Positive means 'same'. An absent class has an undefined (JSON null) rate."""
    c = Counter((p["label"], int(y)) for p, y in zip(pairs, preds, strict=True))
    tp, fn, fp, tn = (c[key] for key in ((1, 1), (1, 0), (0, 1), (0, 0)))
    ns, nd = tp + fn, fp + tn
    fsr, fmr = ratio(fn, ns), ratio(fp, nd)
    den = math.sqrt((tp + fp) * ns * nd * (tn + fn))
    return {
        "n": len(pairs), "n_same": ns, "n_diff": nd,
        "tp": tp, "fn": fn, "fp": fp, "tn": tn,
        "fsr": fsr, "fmr": fmr,
        "bacc": 1 - (fsr + fmr) / 2 if ns and nd else None,
        "mcc": ratio(tp * tn - fp * fn, den),
        "f1": ratio(2 * tp, 2 * tp + fp + fn),
    }


def bootstrap(pairs):
    """Resample stored 'compound' blocks as in the original analysis.

    A single sequence of draws is shared by all rules to retain pairing.
    Quotients exclude draws missing the relevant class. A zero-width range
    for zero events describes this resampling procedure only.
    """
    names = sorted({p["compound"] for p in pairs})
    nc = len(names)
    by_group = {c: [p for p in pairs if p["compound"] == c] for c in names}
    rng = np.random.default_rng(SEED)
    draw = rng.integers(0, nc, size=(N_BOOT, nc))

    def total(test):
        counts = np.array([sum(test(p) for p in by_group[c]) for c in names])
        return counts[draw].sum(axis=1)

    def quotient(a, b):
        return np.divide(a, b, out=np.full(N_BOOT, np.nan), where=b != 0)

    def bounds(a):
        v = a[np.isfinite(a)]
        return np.percentile(v, [2.5, 97.5]).tolist() if v.size else None

    ns = total(lambda p: p["label"] == 1)
    nd = total(lambda p: p["label"] == 0)
    samples, intervals = {}, {}
    for name, predict in RULES.items():
        fsr = quotient(total(lambda p: p["label"] == 1 and not predict(p)), ns)
        fmr = quotient(total(lambda p: p["label"] == 0 and predict(p)), nd)
        samples[name] = (fsr, fmr)
        intervals[name] = {
            "fsr_ci": bounds(fsr), "fmr_ci": bounds(fmr),
            "bacc_ci": bounds(1 - (fsr + fmr) / 2),
        }
    changes = {}
    for before, after in (("R0", "R1"), ("R1", "R2"), ("R0", "R2")):
        changes[f"{after}-{before}"] = {
            "fsr_ci": bounds(samples[after][0] - samples[before][0]),
            "fmr_ci": bounds(samples[after][1] - samples[before][1]),
        }
    return intervals, changes


def roc(pairs, score):
    """Sort from most to least similar. Include all rows tied at a threshold."""
    y = np.array([p["label"] for p in pairs], dtype=int)
    s = np.array([score(p) for p in pairs])
    order = np.argsort(-s, kind="stable")
    ends = np.r_[s[order][1:] != s[order][:-1], True]
    pos, neg = y.sum(), len(y) - y.sum()
    tpr = np.r_[0.0, np.cumsum(y[order])[ends] / pos]
    fpr = np.r_[0.0, np.cumsum(1 - y[order])[ends] / neg]
    auc = float(np.sum(np.diff(fpr) * (tpr[:-1] + tpr[1:]) / 2))
    return fpr, tpr, auc


def paired_changes(pairs, before, after):
    """List both beneficial and adverse flips against the *recorded* labels."""
    categories = {k: [] for k in ("splits_removed", "splits_added", "merges_removed", "merges_added")}
    for p in pairs:
        a, b = RULES[before](p), RULES[after](p)
        if a != b:
            kind = "splits" if p["label"] else "merges"
            action = "removed" if b == p["label"] else "added"
            categories[kind + "_" + action].append(p)
    return {k: {"n": len(v), "by_tier": dict(Counter(p["tier"] for p in v)),
                "ids": [p["id"] for p in v]} for k, v in categories.items()}


def gallic_check(p):
    """Energy resolution of this one pair, holding the geometry fixed.

    The two input cells each contain four C7H6O5.H2O units. The original
    molecule finder counts the water separately. verify_sources.py checks
    these cell sizes. Rounding sensitivity is not a model error estimate.
    """
    ev_to_kj = 96.48533212  # same conversion as energy_pipeline.py
    n = 4 * (7 + 6 + 5 + 2 + 1)
    z = p["Z_a"]
    e = p["energy"]
    if z != 8 or p["Z_b"] != z or not math.isclose(
            e["dE_atom_kj"] * n / z, e["dE_lat_kj"], abs_tol=1e-8):
        raise ValueError("Unexpected normalization of the monohydrate pair")
    cells = [e[f"e_{side}_atom_kj"] * n / ev_to_kj for side in "ab"]
    a, b = [np.float32(value) for value in cells]
    if any(abs(float(q) - x) > 1e-8 for q, x in zip((a, b), cells)):
        raise ValueError("Stored cell energies are not consistent with binary32")
    b_next = float(np.nextafter(b, a))
    return {
        **record(p),
        "gate_margin_kj": e["dE_lat_kj"] - 3.5,
        "atoms_per_cell": n, "components_per_cell": z,
        "cell_energies_eV": cells,
        "one_step_eV_per_cell": abs(float(b) - b_next),
        "one_step_kj_per_mol": abs(float(b) - b_next) * ev_to_kj / z,
        "gap_after_one_step_toward_other_cell_kj": abs(float(a) - b_next) * ev_to_kj / z,
    }


def audit(sets):
    """Record the details behind the examples and numerical cautions."""
    pairs = sets["all_869"]
    proxies = sets["dft_proxy_680"]
    near = sets["near_ident_diff"]
    aspirin = [p for p in near if p["compound"] == "cod_aspirin"]
    higher_force = [p for p in pairs if force(p) > 0.10]
    tight = json.loads(CONVERGENCE.read_text(encoding="utf-8"))
    # Is a distinct label triggered solely by the E energy rejection?
    energy_only = [
        p for p in proxies if p["tier"] == "csp_vs_expt" and p["label"] == 0
        and p["dft_check"]["nm"] == 20 and p["dft_check"]["rmsd"] <= 0.55
        and p["dft_check"]["vc"] <= 0.07 and p["dE_dft_kj"] > 0.40
    ]
    return {
        "proxy_labels_replayed": len(proxies),
        "dft_energy_only_distinct": [p["id"] for p in energy_only],
        "gallic_acid_monohydrate": gallic_check(next(
            p for p in pairs if p["id"] == "E_bt_xxi_xxi-vaneijck-1_vs_xxi-expt")),
        "retained_input_path_count": len({p[k] for p in pairs for k in ("path_a", "path_b")}),
        "near_by_tier": dict(Counter(p["tier"] for p in near)),
        "near_by_compound": dict(Counter(p["compound"] for p in near)),
        "aspirin_near": {
            "n": len(aspirin),
            "raw_n_match": sorted({p["geom"]["n_match"] for p in aspirin}),
            "raw_rmsd_range": [fn(p["geom"]["rmsd_20"] for p in aspirin) for fn in (min, max)],
            "raw_pxs_max": max(p["geom"]["pxs_raw"] for p in aspirin),
        },
        "r2_cod_splits_by_group": dict(Counter(
            p["compound"] for p in sets["cod_99"] if p["label"] == 1 and not r2(p))),
        "force": {
            "above_0.05": len(sets["any_fmax_gt_005"]),
            "above_0.10": len(higher_force),
            "p90": float(np.percentile([force(p) for p in pairs], 90)),
            "max": max(force(p) for p in pairs),
            "r1_splits_above_0.10": sum(p["label"] and not r1(p) for p in higher_force),
        },
        "tight_run": {
            "n": len(tight),
            "above_0.01": [r["name"] for r in tight if max(r["fmax_a64"], r["fmax_b64"]) > 0.01],
            "smaller_gap": sum(r["dE_f64"] < r["dE_f32"] for r in tight),
        },
    }


def record(p):
    """One self-contained row per pair, with unrounded numbers used to classify."""
    g, h, e = p["geom"], p["post_geom"], p["energy"]
    d = p.get("dft_check", {})
    return {
        "id": p["id"], "compound": p["compound"], "tier": p["tier"],
        "evidence": evidence(p["tier"]), "label": p["label"],
        "dft_proxy": int(p["tier"] in PROXY), "external_form": int(p["tier"] in EXTERNAL),
        "near_ident_diff": int(near_distinct(p)),
        **{k: int(v) for k, v in disagreements(p).items()},
        **{k: int(RULES[k](p)) for k in PRIMARY},
        "raw_n": g["n_match"], "raw_rmsd": g["rmsd_20"], "raw_pxs": g["pxs_raw"],
        "raw_vc": g["vc_pwdf"], "raw_vc_super": g["vc_pwdf_super"],
        "post_n": h["n_match"], "post_rmsd": h["rmsd_20"], "post_vc_super": h["vc_pwdf_super"],
        "mace_gap_kj": e["dE_lat_kj"], "pair_fmax": force(p),
        "dft_n": d.get("nm"), "dft_rmsd": d.get("rmsd"), "dft_vc_super": d.get("vc"),
        "dft_proxy_gap_kj": p["dE_dft_kj"] if d else None,
        "dft_replayed_label": replay_dft(p) if d else None,
    }


def evaluate(raw):
    pairs = raw["pairs"]
    validate(pairs)
    sets = select(pairs)
    output = {
        "input_sha256": hashlib.sha256(BENCHMARK.read_bytes()).hexdigest(),
        "primary_rules": {
            "R0": "Input n_match=20 AND rmsd_20<0.50 AND vc_pwdf_super<0.05",
            "R1": "Same cuts on post_geom after MACE relaxation",
            "R2": "R1 AND energy.dE_lat_kj<=3.5",
        },
        "units": "Rates and bootstrap limits are fractions. Missing class gives null. RMSD in A, gap in kJ/mol, atomic force in eV/A.",
        "bootstrap": {"group_key": "compound", "replicates": N_BOOT, "seed": SEED,
                      "percentiles": [2.5, 97.5], "paired_changes": {}},
        "counts": {}, "results": {},
        "n_compounds": len({p["compound"] for p in pairs}),
        "n_stoich_excl": raw["n_stoich_excl"], "n_bad_excl": raw["n_bad_excl"],
        "paired_changes": {
            a + "_to_" + b: paired_changes(pairs, a, b)
            for a, b in (("R0", "R1"), ("R1", "R2"), ("R0", "R2"))
        },
        "audit": audit(sets),
        "roc_auc_all_869": {k: roc(pairs, f)[2] for k, f in SCORES.items()},
    }
    for name, sub in sets.items():
        same = sum(p["label"] for p in sub)
        output["counts"][name] = {
            "n": len(sub), "same": same, "diff": len(sub) - same,
            "compound_keys": len({p["compound"] for p in sub}),
        }
        cis = {}
        if name in ("all_869", "both_fmax_le_005", "dft_proxy_680", "other_189", "external_116", "exp_pv18_x23_140"):
            cis, changes = bootstrap(sub)
            output["bootstrap"]["paired_changes"][name] = changes
        output["results"][name] = {
            key: {"metrics": calc_metrics(sub, map(predict, sub)), "ci": cis.get(key)}
            for key, predict in RULES.items()
        }
    output["errors"] = {
        k: {"false_splits": [p["id"] for p in pairs if p["label"] == 1 and not RULES[k](p)],
            "false_merges": [p["id"] for p in pairs if p["label"] == 0 and RULES[k](p)]}
        for k in PRIMARY
    }
    return output


def pair_csv(pairs):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(record(pairs[0])), lineterminator="\n")
    writer.writeheader()
    writer.writerows(map(record, pairs))
    return buf.getvalue()


def summary(out):
    print("Each cell gives false splits / same, false merges / distinct. A dash means no denominator.")
    print(f"{'Subset':32} {'N':>4}" + "".join(f"{k:>20}" for k in PRIMARY))
    for name, rows in out["results"].items():
        line = f"{name:32} {out['counts'][name]['n']:4}"
        for k in PRIMARY:
            m = rows[k]["metrics"]
            s = f"{m['fn']}/{m['n_same']}" if m["n_same"] else "-"
            d = f"{m['fp']}/{m['n_diff']}" if m["n_diff"] else "-"
            line += f"{s + ', ' + d:>20}"
        print(line)
    print("DFT proxy labels checked:", out["audit"]["proxy_labels_replayed"])
    for name, change in out["paired_changes"].items():
        print(name, {k: v["n"] for k, v in change.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=HERE)
    parser.add_argument("--check", action="store_true", help="compare JSON and CSV without overwriting")
    parser.add_argument("--figures", action="store_true", help="also draw both figures")
    args = parser.parse_args()
    if args.figures and args.check:
        parser.error("Use --check separately from --figures")
    raw = json.loads(BENCHMARK.read_text(encoding="utf-8"))
    output = evaluate(raw)
    csv_data = pair_csv(raw["pairs"])
    result_file = args.outdir / "eval_final.json"
    audit_file = args.outdir / "pair_decisions.csv"
    summary(output)
    if args.check:
        if json.loads(result_file.read_text(encoding="utf-8")) != output:
            raise SystemExit("eval_final.json differs from recalculation")
        if audit_file.read_text(encoding="utf-8") != csv_data:
            raise SystemExit("pair_decisions.csv differs from recalculation")
        print("Recalculation matches eval_final.json and pair_decisions.csv")
        return
    args.outdir.mkdir(parents=True, exist_ok=True)
    result_file.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    audit_file.write_text(csv_data, encoding="utf-8")
    if args.figures:
        from plot_results import plot
        plot(raw["pairs"], output, args.outdir, SCORES, roc)


if __name__ == "__main__":
    main()

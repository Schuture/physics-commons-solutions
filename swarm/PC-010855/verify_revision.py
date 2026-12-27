#!/usr/bin/env python3
"""Independent offline check of the PC-010855 counts, using only Python.

Run with python3 verify_revision.py. This does not import the decision rules
or the table generator. It uses exact decimal comparisons and sets of pair
identifiers. The COD comparison uses the named forms in cod_sources.csv.
"""
import csv
import hashlib
import json
import math
import struct
from collections import Counter
from decimal import Decimal as D
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "benchmark_postgeom_fixed.json"
DIGEST = "bbd1f2a697f0d368eda8edf1f9f21b3366a0f26837d20e5739c8928c0a924968"
GAL = "E_bt_xxi_xxi-vaneijck-1_vs_xxi-expt"


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def cod_check(rows, ids):
    """Check the two COD tiers without reading any geometry or energy."""
    with (HERE / "cod_sources.csv").open(encoding="utf-8") as f:
        records = list(csv.DictReader(f))
    sources = {r["cod_id"]: r for r in records}
    check(len(sources) == len(records) == 37, "COD sources")
    actual = set()
    for i in ids:
        p = rows[i]
        a, b = [Path(p["path_" + k]).stem for k in "ab"]
        u, v = sources[a], sources[b]
        check(u["compound"] == v["compound"] == p["compound"], i)
        check(D(u["temperature_K"]) == p["T_a"] and D(v["temperature_K"]) == p["T_b"], i)
        check((u["assigned_form"] == v["assigned_form"]) == p["label"], i)
        actual.add(frozenset((a, b)))
    expected = {frozenset((a, b)) for a, b in combinations(sources, 2)
                if sources[a]["compound"] == sources[b]["compound"]}
    check(expected == actual and len(actual) == len(ids), "COD within-compound comparisons")


def replay_check(rows, proxy):
    """Rebuild the E and F decisions as two disjoint sets of logical tests."""
    only_energy = set()
    for i in proxy:
        p = rows[i]
        ref = i.startswith("E_")
        d = p["dft_check"]
        gap = p["dE_dft_kj"]
        check(ref or gap <= D(".20"), i)
        low = all((d["nm"] == 20, d["rmsd"] < D(".35"), d["vc"] < D(".04")))
        high = any((d["nm"] < 20, d["rmsd"] > D(".55"), d["vc"] > D(".07")))
        same = low and gap < D(".25" if ref else ".15")
        distinct = high or (ref and gap > D(".40"))
        check(same != distinct and same == p["label"], f"DFT proxy {i}")
        if distinct and not high:
            only_energy.add(i)
    check(only_energy == {GAL}, "Distinct DFT label triggered solely by the gap")
    case = rows[GAL]
    check(case["geom"]["vc_pwdf"] == case["geom"]["vc_pwdf_super"] > D(".05"), GAL)
    check(case["dft_check"]["nm"] == 20 and case["dft_check"]["rmsd"] < D(".35")
          and case["dft_check"]["vc"] < D(".04"), GAL)


def resolution_check(case, audit):
    """Compute binary32 spacing from the exponent, independently of NumPy."""
    e = case["energy"]
    factor = D("96.48533212")
    z = case["Z_a"]
    check(z == case["Z_b"] == 8, "Component counts")
    atoms = int(round(z * e["dE_lat_kj"] / e["dE_atom_kj"]))
    check(atoms == 84, "Hydrate cell size")
    cells = [float(e[f"e_{side}_atom_kj"] * atoms / factor) for side in "ab"]
    cells = [struct.unpack("!f", struct.pack("!f", x))[0] for x in cells]
    check(cells == audit["cell_energies_eV"], "Binary32 cell totals")
    step = D(2) ** (math.floor(math.log2(abs(cells[1]))) - 23) * factor / z
    gap = D(abs(cells[0] - cells[1])) * factor / z
    check(abs(gap - e["dE_lat_kj"]) < D("1e-8"), "Reconstructed energy gap")
    check(abs(float(step) - audit["one_step_kj_per_mol"]) < 1e-10, "Energy spacing")
    check(abs(float(gap - step) - audit["gap_after_one_step_toward_other_cell_kj"]) < 1e-10,
          "One-step perturbation")
    check(gap > D("3.5"), "Gate margin")


def main():
    check(hashlib.sha256(DATA.read_bytes()).hexdigest() == DIGEST, "Input differs from posted benchmark")
    pairs = json.loads(DATA.read_text(encoding="utf-8"), parse_float=D)["pairs"]
    rows = {p["id"]: p for p in pairs}
    ids = set(rows)
    check(len(ids) == len(pairs) == 869, "Pair count or duplicate identifiers")
    same = {i for i in ids if rows[i]["label"] == 1}
    distinct = ids - same
    proxy = {i for i in ids if "dft_check" in rows[i]}
    check(proxy == {i for i in ids if i.startswith(("E_", "F_"))}, "Proxy membership")
    other = ids - proxy
    cod = {i for i in ids if i.startswith(("A_", "B_"))}
    pv = {i for i in ids if i.startswith("C_")}
    audit = {"C_pv18_PYRAZI", "C_pv18_BNZQUI"}
    external = cod | (pv - audit)
    linked = {i for i in ids if i.startswith(("D_", "G_"))}
    ref = {i for i in ids if i.startswith(("A_", "B_", "C_", "D_"))}
    check(other == external | linked | audit and same & pv == audit, "Reference strata")
    check(linked <= same, "Linked controls")
    cod_check(rows, cod)
    replay_check(rows, proxy)

    def satisfying(key, condition):
        return {i for i, p in rows.items() if condition(p[key])}

    def overlay(key):
        return satisfying(key, lambda g: g["n_match"] == 20 and g["rmsd_20"] < D(".50"))

    def powder(key):
        return satisfying(key, lambda g: g["vc_pwdf_super"] < D(".05"))

    raw = overlay("geom") & powder("geom")
    relaxed = overlay("post_geom") & powder("post_geom")
    gated = relaxed & satisfying("energy", lambda e: e["dE_lat_kj"] <= D("3.5"))
    predictions = {"R0": raw, "R1": relaxed, "R2": gated}
    near = distinct & (
        satisfying("geom", lambda g: g["pxs_raw"] > D(".90"))
        | satisfying("geom", lambda g: g["vc_pwdf_super"] < D(".08"))
        | satisfying("geom", lambda g: g["n_match"] >= 14 and g["rmsd_20"] < D(".80"))
    )
    hard = {
        "near_ident_diff": near,
        "disagree_pxs_cp05": overlay("geom") ^ satisfying("geom", lambda g: g["pxs_raw"] >= D(".965")),
        "disagree_vc_cp05": overlay("geom") ^ satisfying("geom", lambda g: g["vc_pwdf"] < D(".03")),
        "disagree_vcs05_cp05": overlay("geom") ^ powder("geom"),
    }
    sets = {
        "all_869": ids, "dft_proxy_680": proxy, "other_189": other, "cod_99": cod,
        "external_116": external, "controls_73": other - external, "linked_71": linked,
        "exp_pv18_x23_140": ref, "exp_pv18_x23_no_dupes_138": ref - audit,
        "no_pv18_dupes_867": ids - audit,
    }
    for tier in {p["tier"] for p in pairs}:
        sets["tier_" + tier] = {i for i in ids if rows[i]["tier"] == tier}
    for key, selection in hard.items():
        for suffix, part in [("", ids), ("_dft_proxy", proxy), ("_other", other),
                             ("_external", external), ("_cod", cod), ("_ref140", ref)]:
            sets[key + suffix] = selection & part
    max_force = {i: max(p["energy"]["fmax_a"], p["energy"]["fmax_b"]) for i, p in rows.items()}
    sets["any_fmax_gt_010"] = {i for i in ids if max_force[i] > D(".1")}
    sets["any_fmax_gt_005"] = {i for i in ids if max_force[i] > D(".05")}
    sets["both_fmax_le_005"] = ids - sets["any_fmax_gt_005"]
    sets["non_bt_ix_837"] = {i for i in ids if rows[i]["compound"] != "bt_ix"}
    sets["dft_proxy_le_005"] = proxy & sets["both_fmax_le_005"]
    sets["other_189_le_005"] = other & sets["both_fmax_le_005"]

    expected = json.loads((HERE / "eval_final.json").read_text(encoding="utf-8"))
    resolution_check(rows[GAL], expected["audit"]["gallic_acid_monohydrate"])
    check(set(sets) == set(expected["results"]), "Subset keys")
    print(f"{'Subset':32} {'same':>5} {'distinct':>8}   R0/R1/R2 splits   R0/R1/R2 merges")
    for name, subset in sets.items():
        s, d = subset & same, subset & distinct
        check(expected["counts"][name] == {
            "same": len(s), "diff": len(d), "n": len(subset),
            "compound_keys": len({rows[i]["compound"] for i in subset})}, name)
        split, merge = [], []
        for rule, pred in predictions.items():
            fn, fp = len(s - pred), len(d & pred)
            metrics = expected["results"][name][rule]["metrics"]
            check((fn, fp, len(s)-fn, len(d)-fp) == tuple(metrics[k] for k in ("fn", "fp", "tp", "tn")),
                  f"{name} {rule} confusion matrix")
            check(metrics["fsr"] == (fn / len(s) if s else None), f"{name} {rule} FSR")
            check(metrics["fmr"] == (fp / len(d) if d else None), f"{name} {rule} FMR")
            split.append(str(fn) if s else "-")
            merge.append(str(fp) if d else "-")
        if name in ("all_869", "other_189", "dft_proxy_680", "external_116", "cod_99",
                    "exp_pv18_x23_140", "tier_csp_init_vs_dft", *hard,
                    "near_ident_diff_dft_proxy", "near_ident_diff_other"):
            print(f"{name:32} {len(s):5} {len(d):8}   {'/'.join(split):>15}   {'/'.join(merge):>15}")
    with (HERE / "pair_decisions.csv").open(encoding="utf-8") as f:
        audit_rows = list(csv.DictReader(f))
    check(len(audit_rows) == len(ids) and {r["id"] for r in audit_rows} == ids, "Pair CSV coverage")
    for row in audit_rows:
        i = row["id"]
        for key, selection in {**hard, **predictions, "label": same,
                               "dft_proxy": proxy, "external_form": external}.items():
            check(int(row[key]) == (i in selection), f"CSV {i} {key}")
        check(row["dft_replayed_label"] == (row["label"] if i in proxy else ""), f"CSV replay {i}")

    # Check identities of the changed decisions, not just net errors.
    check(len(relaxed - raw) == 6 and len(raw - relaxed) == 3, "R0 to R1")
    check(distinct & relaxed == {GAL} and not (distinct & (raw | gated)), "Only R1 merges")
    check(Counter(i[0] for i in (relaxed - raw) & same) == {"D": 1, "F": 2, "G": 2}, "Recovered")
    check(Counter(i[0] for i in (raw - relaxed) & same) == {"F": 3}, "Added by relaxation")
    check(Counter(i[0] for i in (relaxed - gated) & same) == {"A": 1, "F": 18, "G": 4}, "Gate cost")
    check(len(gated - raw) == 4 and len(raw - gated) == 25, "R0 to R2")
    check(not ((raw ^ gated) & sets["tier_csp_vs_expt"]), "E decisions")
    check(Counter(i[0] for i in near) == {"B": 16, "C": 3, "E": 25, "F": 46}, "Near sources")
    check((len(proxy & same), len(proxy & distinct), len(near & proxy)) == (145, 535, 71), "Proxy counts")
    print(f"Verified {len(sets)} subsets, {len(ids)} pair rows and {len(proxy)} DFT proxy labels.")


if __name__ == "__main__":
    main()

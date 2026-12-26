"""Recompute P2B errors, SEMs and residual maxima from archived observations.

With --full-state, also evolve the full 2**N state once per distinct input.
The normal audit checks the complete archive. --input allows a rerun of
selected blocks (and --first allows one instance per cell).
"""
import argparse
import json
from itertools import combinations, product
from math import comb, dist, hypot, isclose, isfinite, sqrt
from pathlib import Path
from statistics import mean, stdev

import numpy as np

import bp_qa
from run_all_pc002932 import parse_p2a, pick_pairs
from run_p2bc import BIP, CAP, DT, EVOLUTION, LIMIT, MAIN, OLD, STRICT, TIGHT, graph

HERE = Path(__file__).resolve().parent


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def close(x, y, label):
    require(isfinite(x) and isclose(x, y, rel_tol=2.e-11, abs_tol=1.e-14),
            f"{label}: {x} vs {y}")


def check_stats(saved, values, label):
    n = len(values)
    require(saved["n"] == n, f"{label}: instance count")
    close(saved["mean"], mean(values), f"{label} mean")
    if n > 1:
        close(saved["sem"], stdev(values) / sqrt(n), f"{label} SEM")
    else:
        require(saved["sem"] is None, f"{label}: SEM for n=1")


def pins(pairs, kind):
    """Expected order of the single- and two-site BP solves."""
    for i in sorted({i for i, j in pairs}):
        yield [f"{i}u"]
        if kind == "loop":
            for a, j in pairs:
                if a == i:
                    yield [f"{i}u", f"{j}u"]
                    yield [f"{i}u", f"{j}d"]


def check_one(row, ref, pairs, kind, config, diagnostic):
    ordered = list(pins(pairs, kind))
    solves = row["solves"]
    require(ordered == [s["pins"] for s in solves], "missing or misordered solve")
    for s in solves:
        require(isinstance(s["iterations"], int)
                and 1 <= s["iterations"] <= config["bp_max_iter"], "iteration count")
        require(s["last_change"] < config["bp_tol"] or
                s["iterations"] == config["bp_max_iter"], "premature stop")
        for key in ("last_change", "residual"):
            require(isfinite(s[key]) and s[key] >= 0, f"invalid {key}")
    for key in ("last_change", "residual", "iterations"):
        close(row["max_" + key], max(s[key] for s in solves), key)
    ok = (row["max_last_change"] < config["bp_tol"] and row["max_residual"] < LIMIT)
    require(row["converged"] == ok and (ok or diagnostic), "unconverged revised value")
    values = {}
    require(len(ref) == len(pairs) and hypot(*ref) > 1.e-15, "reference norm")
    for name in (("c1",) if kind == "c1" else ("l0", "l4")):
        values["eps_" + name] = dist(row[name], ref) / hypot(*ref)
    if kind == "loop":
        values["delta"] = values["eps_l4"] - values["eps_l0"]
    for k, v in values.items():
        close(row[k], v, k)
    return values


def check_group(cell, alt=None):
    config = {None: cell.get("readout", MAIN), "capped_600": CAP,
              "superseded_45_steps": OLD}[alt]
    rows = cell["raw"]
    if alt is None:
        estimates, summary = rows, cell
    elif alt == "capped_600":
        require(all(("capped_600" in r) == (r["max_iterations"] > 600)
                    for r in rows), "missing 600-iteration diagnostic")
        estimates, summary = [r.get(alt, r) for r in rows], cell[alt]
    else:
        estimates, summary = [r[alt] for r in rows], cell[alt]
    vals = [check_one(m, r["reference"], cell["pairs"], cell["kind"], config,
                      alt is not None) for m, r in zip(estimates, rows)]
    for key in vals[0]:
        check_stats(summary[key], [v[key] for v in vals], key)
    for key in ("max_last_change", "max_residual", "max_iterations"):
        close(summary[key], max(r[key] for r in estimates), key)
    return vals, summary


def expected():
    return {
        "k55": {("K55", 4, "bimodal", 5., "loop")},
        "tight": {("K55", 4, "bimodal", 5., "loop")},
        "tolerance": {("K55", 4, "bimodal", 5., "loop")},
        "c1": set(product(("K66", BIP), (2, 3, 4), ("bimodal",), (3.5,), ("c1",))),
        "loops": set(product(("K66", BIP), (2, 3, 4), ("bimodal", "gauss_matched"),
                             (1.5,), ("loop",))),
        "controls": {(g, 4, "bimodal", 3.5, "c1")
                     for g in ("RRG12_d3_g4", "RRG16_d4_g4")},
        "loop_controls": set(product(("RRG12_d3_g4", "RRG16_d4_g4"), (4,),
                                    ("bimodal", "gauss_matched"), (1.5,), ("loop",))),
    }


def check_graph(cell):
    n, edges = graph(cell["graph"])
    require(cell["n"] == n and cell["edges"] == [list(e) for e in edges], "graph")
    adj = [set(x) for x in bp_qa.build_adj(n, edges)]
    require(all(len(nbs) == cell["degree"] for nbs in adj), "degree")
    require(cell["girth"] == bp_qa.graph_girth(n, edges) == 4, "girth")
    # Each pair of opposite vertices contributes one for every pair of
    # common neighbours. Every four-cycle has two pairs of opposite vertices.
    twice = sum(comb(len(a & b), 2) for a, b in combinations(adj, 2))
    require(twice == 2 * cell["n_4cycles"], "four-cycle count")
    selected = (list(combinations(range(n), 2)) if cell["kind"] == "c1"
                else pick_pairs(n, edges, 6, 90 + n))
    require(cell["pairs"] == [list(p) for p in selected], "pair sample")
    return n, edges


def check_inputs(cell, block, first, references, full_state):
    n, edges = check_graph(cell)
    require(cell["evolution"] == (TIGHT if block == "tight" else EVOLUTION),
            "evolution settings")
    require(cell.get("readout", MAIN) == (STRICT if block == "tolerance" else MAIN),
            "readout settings")
    count = 1 if first else (5 if cell["kind"] == "c1" else 4)
    require(len(cell["raw"]) == count, "missing instances")
    for i, row in enumerate(cell["raw"]):
        seed = (70000 if cell["ensemble"] == "bimodal" else 77000) + 61*i
        require(row["seed"] == seed, "seed")
        info = row["evolution"]
        close(info["h"], DT, "time step")
        close(info["n_steps"] * DT, cell["ta"], "annealing time")
        require(info["final_bp_diff"] < 1.e-11 and info["final_bp_iter"] <= 600, "norm BP")
        if info["final_bp_iter"] > 60 and block != "tight":
            require(info["norm_change_after_60"] >= 1.e-11, "unneeded continuation")
            if i == 0:
                check_one(row["before_norm_refinement"], row["reference"], cell["pairs"],
                          cell["kind"], OLD, True)
        if block == "tight":
            require(info["max_bp_diff"] < TIGHT["bp_tol"], "tight layer BP")
        key = cell["graph"], cell["ensemble"], seed, cell["ta"]
        if key not in references:
            if full_state:
                j = bp_qa.sample_couplings(len(edges), cell["ensemble"],
                                           np.random.default_rng(seed))
                _, exact = bp_qa.evolve_exact_trotter_full(n, edges, j, cell["ta"], DT)
                references[key] = [exact[a, b] for a, b in cell["pairs"]]
            else:
                references[key] = row["reference"]
        np.testing.assert_allclose(row["reference"], references[key],
                                   atol=2.e-12, rtol=0.)
    if block == "k55":
        require(cell["pairs"] == [[1, 3], [2, 6], [2, 8], [3, 4], [3, 5], [6, 8]],
                "original K55 pair set")


def describe(label, vals, s):
    parts = [label, f"n={len(vals)}"]
    for key in vals[0]:
        sem = f' ± {s[key]["sem"]:.6f}' if len(vals) > 1 else ""
        parts.append(f"{key}={s[key]['mean']:.6f}{sem} (first {vals[0][key]:.6f})")
    parts.append(f"d={s['max_last_change']:.4g}, r={s['max_residual']:.4g}, "
                 f"it={s['max_iterations']}")
    print("  ".join(parts), flush=True)


def measurement_summary(blocks):
    """Select the numerical entries in result.json from the audited archive."""
    k55, = blocks["k55"]
    fields = ("ensemble", "chi", "ta", "pairs", "eps_l0", "eps_l4", "delta",
              "max_last_change", "max_residual", "max_iterations")
    out = {"data": "p2bc_results.json", "K55": {k: k55[k] for k in fields}}
    out["C1_bimodal_t3.5"] = {
        g: {str(c["chi"]): c["eps_c1"] for c in blocks["c1"] if c["graph"] == g}
        for g in ("K66", BIP)
    }
    out["K66_six_pairs_t1.5"] = {
        law: {str(c["chi"]): {k: c[k] for k in ("eps_l0", "eps_l4", "delta")}
              for c in blocks["loops"] if c["ensemble"] == law and c["graph"] == "K66"}
        for law in ("bimodal", "gauss_matched")
    }
    return out


def check_data(data, *, complete=True, first=False, full_state=False, verbose=True):
    require(data["protocol"] == dict(dt=DT, readout=MAIN, residual_limit=LIMIT,
                                     capped_600=CAP, superseded_45_steps=OLD), "protocol")
    blocks, want = data["blocks"], expected()
    if complete:
        require(set(blocks) == set(want) | {"cubic_N14_18_20"}, "incomplete archive")
        result = json.loads((HERE / "result.json").read_text())
        require(result["measurements"] == measurement_summary(blocks), "result.json summary")
    references = {}
    nrows = nsolves = 0
    for block, cells in blocks.items():
        if block == "cubic_N14_18_20":
            continue
        keys = [(c["graph"], c["chi"], c["ensemble"], c["ta"], c["kind"]) for c in cells]
        require(len(keys) == len(set(keys)) and set(keys) == want[block], f"{block} design")
        for c in cells:
            check_inputs(c, block, first, references, full_state)
            vals, s = check_group(c)
            if verbose:
                describe(f"{block} {c['graph']} {c['ensemble']} chi={c['chi']}", vals, s)
            nrows += len(vals)
            nsolves += sum(len(r["solves"]) for r in c["raw"])
            if block == "k55":
                for alt in ("superseded_45_steps", "capped_600"):
                    av, a = check_group(c, alt)
                    if verbose:
                        describe("diagnostic " + alt, av, a)
                if verbose:
                    for r in c["raw"]:
                        print(f"  seed {r['seed']}: {r['eps_l0']:.7f}  {r['eps_l4']:.7f}  "
                              f"{r['delta']:+.7f}  {r['max_iterations']}  "
                              f"{r['max_last_change']:.5g}  {r['max_residual']:.5g}")
    require(nrows > 0 or set(blocks) == {"cubic_N14_18_20"}, "no P2B measurements")
    if "k55" in blocks:
        main, = blocks["k55"]
        for name in ("tight", "tolerance"):
            if name not in blocks:
                continue
            other, = blocks[name]
            require(main["pairs"] == other["pairs"], "K55 sensitivity pair sets")
            if verbose:
                print(f"K55 {name} changes in mean errors:",
                      *[f"{k} {other[k]['mean']-main[k]['mean']:+.5g}"
                        for k in ("eps_l0", "eps_l4")])
    print(f"P2B checks passed for {nrows} measurements, {nsolves} conditioned solves, "
          f"{len(references)} distinct reference inputs (full-state rerun: {full_state}).")


def compare_readouts(blocks):
    """Check the disputed K66 first draws with unbatched square-root updates."""
    from run_p2bc import cell

    worst = 0.
    for name, ta, kind in (("c1", 3.5, "c1"), ("loops", 1.5, "loop")):
        for chi in (3, 4):
            saved, = [c for c in blocks[name] if c["chi"] == chi
                      and c["graph"] == "K66" and c["ensemble"] == "bimodal"]
            repeat = cell("K66", chi, "bimodal", ta, 1, kind=kind, reference=True)
            require(not repeat["batched"], "reference mode")
            original, new = saved["raw"][0], repeat["raw"][0]
            require(original["seed"] == new["seed"] == 70000, "first draw")
            for key in (("c1",) if kind == "c1" else ("l0", "l4")):
                delta = np.max(np.abs(np.array(original[key]) - new[key]))
                require(delta < 1.e-8, f"BP implementations disagree: {name}, {chi}, {key}")
                worst = max(worst, delta)
                print(f"K66 chi={chi} {key}: maximum entry difference {delta:.4g}", flush=True)
    print(f"First-draw unbatched checks passed. Maximum entry difference {worst:.4g}.")


def check_archive():
    require(parse_p2a((HERE / "p2.log").read_text()) ==
            json.loads((HERE / "p2a_parsed.json").read_text()), "P2A transcription")
    p1 = json.loads((HERE / "p1_results.json").read_text())["blocks"]
    p3 = json.loads((HERE / "p3_results.json").read_text())["blocks"]
    for data in (p1["cyl3x4"]["data"], p1["rrg16_g4"]["data"],
                 p1["quad_cyl3x4"], p3["cyl4x4"]):
        for ensemble in data.values():
            for cell in ensemble.values():
                for k, result in cell.items():
                    if k != "raw":
                        check_stats(result, [r[k] for r in cell["raw"] if k in r], k)
    means = {e: ens["4.0"]["eps_c1"]["mean"] for e, ens in p1["cyl3x4"]["data"].items()}
    contrast = ((means["unif_matched"] - means["unif_128"]) /
                (means["bimodal"] - means["unif_128"]))
    print(f"P1 and P3B statistics and P2A transcription passed. "
          f"Cylinder contrast at t=4: {100 * contrast:.3f}%.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path, help="a partial or full P2B rerun")
    ap.add_argument("--first", action="store_true", help="expect one seed in each rerun cell")
    ap.add_argument("--full-state", action="store_true", help="recompute reference vectors with no parity reduction")
    ap.add_argument("--compare-readouts", action="store_true",
                    help="rerun four first-draw K66 cases with the unbatched solver (requires c1 and loops)")
    args = ap.parse_args()
    if not args.input:
        check_archive()
    path = args.input or HERE / "p2bc_results.json"
    data = json.loads(path.read_text())
    check_data(data, complete=not args.input, first=args.first, full_state=args.full_state)
    if args.compare_readouts:
        compare_readouts(data["blocks"])

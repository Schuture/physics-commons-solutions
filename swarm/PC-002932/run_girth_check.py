"""Repeat the N=16, t_a=2 bimodal comparison with monitored C1 readout.

The graph and coupling draws are those of P2A. Retain its evolution settings.
Check the finite-budget readout against its original four-place summary and
compare with the same damped residual test as the revised P2B measurements.
"""
from itertools import combinations
import argparse
import json
from math import dist, hypot, sqrt
from pathlib import Path
from statistics import mean, stdev

import numpy as np

from audit_results import check_one, check_stats, close, require
import bp_qa
from run_all_pc002932 import girth_graphs
from run_p2bc import MAIN, MonitoredTNS, readout

HERE = Path(__file__).resolve().parent
ORIGINAL = dict(bp_max_iter=35, bp_tol=1.e-6, damping=0.)
EVOLUTION = dict(bp_iter_per_step=4, bp_tol=1.e-6, bp_final_iter=50)
PAIRS = list(combinations(range(16), 2))


def edge_error(obs, ref, edges):
    ids = [PAIRS.index(e) for e in edges]
    a = [obs["c1"][i] for i in ids]
    b = [ref[i] for i in ids]
    return dist(a, b) / hypot(*b)


def one(g, i, n, edges):
    seed = 50000 + 43*i
    j = bp_qa.sample_couplings(len(edges), "bimodal", np.random.default_rng(seed))
    ref = bp_qa.evolve_exact_trotter_z2(n, edges, j, ta=2., dt=.1)
    tns = MonitoredTNS(n, edges)
    tns.batch = True
    info = tns.evolve_trotter_bp_su(j, ta=2., dt=.1, chi_max=8, **EVOLUTION)
    del info["elapsed_s"]
    row = dict(seed=seed, edges=edges, evolution=info,
               reference=[float(ref[a,b]) for a,b in PAIRS])
    for label, cfg in (("original", ORIGINAL), ("damped", MAIN)):
        d = readout(tns, ref, PAIRS, None, cfg, require_convergence=(label == "damped"))
        d["eps_edge"] = edge_error(d, row["reference"], edges)
        row[label] = d
    print(f"g={g} seed={seed} edge={row['damped']['eps_edge']:.8f}", flush=True)
    return row


def aggregate(rows, label):
    out = {}
    for key in ("eps_c1", "eps_edge"):
        vals = [r[label][key] for r in rows]
        out[key] = dict(n=len(vals), mean=mean(vals), sem=stdev(vals) / sqrt(len(vals)))
    for key in ("max_last_change", "max_residual", "max_iterations"):
        out[key] = max(r[label][key] for r in rows)
    return out


def compute(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    data = dict(n=16, degree=3, ta=2., h=.1, chi=8, ensemble="bimodal",
                original=ORIGINAL, damped=MAIN, evolution=EVOLUTION, groups={})
    for g, graphs in girth_graphs().items():
        rows = [one(g, i, n, e) for i, (n, e) in enumerate(graphs)]
        data["groups"][str(g)] = dict(original=aggregate(rows, "original"),
                                      damped=aggregate(rows, "damped"), raw=rows)
        path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def verify(path, full_state=False):
    data = json.loads(path.read_text())
    archive = json.loads((HERE / "p2a_parsed.json").read_text())["bimodal"]
    require(data["original"] == ORIGINAL and data["damped"] == MAIN and
            data["evolution"] == EVOLUTION, "P2A check settings")
    require((data["n"], data["degree"], data["ta"], data["h"], data["chi"],
             data["ensemble"]) == (16, 3, 2., .1, 8, "bimodal"), "P2A design")
    groups = girth_graphs()
    require(set(data["groups"]) == set(map(str, groups)), "P2A girth groups")
    changes = []
    count = 0
    for g, graphs in groups.items():
        c = data["groups"][str(g)]
        require(len(c["raw"]) == 8, "P2A count")
        for i, (n, edges) in enumerate(graphs):
            r = c["raw"][i]
            require(r["edges"] == [list(e) for e in edges]
                    and int(bp_qa.graph_girth(n, edges)) == g, "P2A graph")
            require(r["seed"] == 50000 + 43*i, "P2A seed")
            require(r["evolution"]["n_steps"] == 20 and r["evolution"]["h"] == .1,
                    "P2A time step")
            if full_state:
                j = bp_qa.sample_couplings(len(edges), "bimodal",
                                           np.random.default_rng(r["seed"]))
                _, ref = bp_qa.evolve_exact_trotter_full(n, edges, j, ta=2., dt=.1)
                np.testing.assert_allclose(r["reference"], [ref[a,b] for a,b in PAIRS],
                                           rtol=0., atol=2.e-12)
            for label, cfg in (("original", ORIGINAL), ("damped", MAIN)):
                d = r[label]
                check_one(d, r["reference"], PAIRS, "c1", cfg, label == "original")
                close(d["eps_edge"], edge_error(d, r["reference"], edges), "edge")
            count += len(r["damped"]["solves"])
        for label in ("original", "damped"):
            for metric in ("eps_edge", "eps_c1"):
                check_stats(c[label][metric], [r[label][metric] for r in c["raw"]], metric)
            for key in ("max_last_change", "max_residual", "max_iterations"):
                close(c[label][key], max(r[label][key] for r in c["raw"]), key)
        for metric, stat in (("eps_edge", "mean"), ("eps_c1", "mean"), ("eps_c1", "sem")):
            close(round(c["original"][metric][stat], 4),
                  archive[str(g)]["2.0"][metric+"_"+stat], "P2A log")
        a, b = c["original"], c["damped"]
        changes.append(abs(a["eps_edge"]["mean"] - b["eps_edge"]["mean"]))
        print(f"g={g} edge={b['eps_edge']['mean']:.6f} ± {b['eps_edge']['sem']:.6f}, "
              f"C1={b['eps_c1']['mean']:.6f} ± {b['eps_c1']['sem']:.6f}, "
              f"max r={b['max_residual']:.4g}", flush=True)
    print(f"P2A short-time audit passed for {count} damped solves. "
          f"Max change in mean edge error={max(changes):.5g} "
          f"(full-state rerun: {full_state}).")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=HERE/"rerun"/"girth_check.json")
    p.add_argument("--check", type=Path, help="check an existing file without running evolution")
    p.add_argument("--full-state", action="store_true", help="also rerun full circuit references")
    opts = p.parse_args()
    if not opts.check:
        compute(opts.output)
    verify(opts.check or opts.output, opts.full_state)

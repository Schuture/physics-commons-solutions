"""Sensitivity of t_a=3.5 C1 to the BP norm solves during evolution.

Repeat the same bimodal draws on both graphs. Apply a tighter, damped
stopping rule after *every* ZZ layer. No change is made to the gate order
or to the conditioned readout protocol in run_p2bc.py.
"""
import argparse
from itertools import combinations
import json
from math import sqrt
from pathlib import Path
from statistics import mean, stdev

import numpy as np

from audit_results import require, close, check_one, check_stats
import batched_bp
import bp_qa
from run_p2bc import BIP, LIMIT, MAIN, MonitoredTNS, graph, readout, summary

HERE = Path(__file__).resolve().parent
SEEDS = [70000 + 61*i for i in range(5)]
TA = 3.5
DT = 0.1
BUDGET = dict(bp_iter_per_step=6000, bp_tol=1.e-9, bp_final_iter=6000)
DAMPING = 0.5


class LayerMonitor(MonitoredTNS):
    """Solve norm BP with damping, independently checking each returned point."""

    def update_bp(self, max_iter=80, tol=1.e-10, damping=DAMPING):
        d = self.tensors[0].shape[1]
        shape = (2,) + (d,) * len(self.adj[0])
        if self.batch and all(a.shape == shape for a in self.tensors):
            m, it, change = batched_bp.solve(self, max_iter, tol, damping, {}, self.messages)
        else:
            m, it, change = super().run_bp(max_iter, tol, damping)
        fm, _, _ = bp_qa.GraphTNS.run_bp(self, 1, 0., 0., None, m)
        residual = max(float(np.linalg.norm(fm[k] - m[k])) for k in m)
        self.history.append(dict(iterations=it, last_change=change, residual=residual))
        if it > 200:
            print(f"  solve {len(self.history)} iterations={it} residual={residual:.3g}",
                  flush=True)
        if not (residual < LIMIT and change < tol):
            raise ArithmeticError(f"Norm solve {len(self.history)}: {self.history[-1]}")
        self.messages = m
        return it, change


def one(name, chi, seed, reference=False):
    n, edges = graph(name)
    j = bp_qa.sample_couplings(len(edges), "bimodal", np.random.default_rng(seed))
    pairs = list(combinations(range(n), 2))
    exact = bp_qa.evolve_exact_trotter_z2(n, edges, j, ta=TA, dt=DT)
    tns = LayerMonitor(n, edges)
    tns.batch = not reference
    tns.history = []
    print(f"Computing {name} chi={chi} seed={seed}", flush=True)
    info = tns.evolve_trotter_bp_su(j, ta=TA, dt=DT, chi_max=chi, **BUDGET)
    del info["elapsed_s"]
    result = readout(tns, exact, pairs, None, MAIN)
    print(f"  C1={result['eps_c1']:.8f}", flush=True)
    return dict(graph=name, chi=chi, seed=seed, history=tns.history, evolution=info,
                reference=[float(exact[a,b]) for a,b in pairs], **result)


def settings(reference):
    return dict(ta=TA, h=DT, ensemble="bimodal", budget=BUDGET, damping=DAMPING,
                readout=MAIN, residual_limit=LIMIT, batched=not reference)


def compute(path, reference, first, resume):
    path.parent.mkdir(parents=True, exist_ok=True)
    runs = {}
    if resume:
        saved = json.loads(path.read_text())
        require(all(saved[k] == v for k, v in settings(reference).items()),
                "resume settings")
        runs = {(r["graph"], r["chi"], r["seed"]): r for r in saved["runs"]}
    result = dict(**settings(reference), runs=[], groups=[])
    seeds = SEEDS[:1] if first else SEEDS

    def checkpoint():
        result["runs"] = list(runs.values())
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")

    for chi in (3, 4, 2):
        for seed in seeds:
            for name in ("K66", BIP):
                key = name, chi, seed
                if key not in runs:
                    runs[key] = one(*key, reference=reference)
                    checkpoint()
        for name in ("K66", BIP):
            rows = [runs[name, chi, s] for s in seeds]
            result["groups"].append(dict(graph=name, chi=chi, **summary(rows)))
            checkpoint()
    result["runs"].sort(key=lambda r: (r["chi"], r["seed"], r["graph"]))
    path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def verify(path, first=False):
    data = json.loads(path.read_text())
    parent = json.loads((HERE/"p2bc_results.json").read_text())["blocks"]["c1"]
    require(all(data[k] == v for k, v in settings(not data["batched"]).items()),
            "layer design")
    seeds = SEEDS[:1] if first else SEEDS
    keys = [(r["graph"], r["chi"], r["seed"]) for r in data["runs"]]
    table = {(c["graph"], c["chi"]): c for c in parent}
    want = {(g, d, s) for g, d in table for s in seeds}
    require(len(keys) == len(want) and set(keys) == want, "layer cases")
    observed = dict(zip(keys, data["runs"]))
    for k, row in zip(keys, data["runs"]):
        c = table[k[:2]]
        b = c["raw"][seeds.index(k[2])]
        require(row["seed"] == b["seed"] and c["ta"] == TA, "layer pairing")
        np.testing.assert_allclose(row["reference"], b["reference"], rtol=0, atol=2.e-12)
        check_one(row, row["reference"], c["pairs"], "c1", MAIN, False)
        info, hist = row["evolution"], row["history"]
        require(info["h"] == DT and len(hist) == info["n_steps"]+1 == int(TA/DT)+1,
                "layer count")
        close(info["max_bp_diff"], max(h["last_change"] for h in hist[:-1]), "layer d")
        close(info["final_bp_diff"], hist[-1]["last_change"], "final norm d")
        require(info["final_bp_iter"] == hist[-1]["iterations"], "final norm count")
        for i, h in enumerate(hist):
            last = i == len(hist)-1
            require(1 <= h["iterations"] <= BUDGET["bp_final_iter" if last else "bp_iter_per_step"]
                    and 0 <= h["last_change"] < (1.e-11 if last else BUDGET["bp_tol"])
                    and 0 <= h["residual"] < LIMIT, "layer convergence")
    groups = {(c["graph"], c["chi"]): c for c in data["groups"]}
    require(len(data["groups"]) == len(table) and set(groups) == set(table), "group keys")
    for k, group in sorted(groups.items()):
        rows = [observed[k+(s,)] for s in seeds]
        vals = [r["eps_c1"] for r in rows]
        check_stats(group["eps_c1"], vals, "damped evolution")
        for metric in ("max_last_change", "max_residual", "max_iterations"):
            close(group[metric], max(r[metric] for r in rows), metric)
        hist = [s for r in rows for s in r["history"]]
        sem = f" ± {stdev(vals)/sqrt(len(vals)):.6f}" if len(vals) > 1 else ""
        shifts = [r["eps_c1"] - b["eps_c1"] for r, b in zip(rows, table[k]["raw"])]
        print(f"{k[0]} chi={k[1]}: C1 {mean(vals):.6f}{sem} (first {vals[0]:.6f}), "
              f"max absolute shift={max(map(abs, shifts)):.4g}, "
              f"norm r={max(s['residual'] for s in hist):.3g}, "
              f"measurement r={group['max_residual']:.3g}, "
              f"max norm iterations={max(s['iterations'] for s in hist)}")


def compare_first(path):
    """Test sensitivity to contraction ordering in the most changed comparison."""
    data = json.loads(path.read_text())
    saved, = [r for r in data["runs"] if r["graph"] == "K66" and
              r["chi"] == 3 and r["seed"] == SEEDS[0]]
    other = one("K66", 3, SEEDS[0], reference=True)
    np.testing.assert_allclose(other["reference"], saved["reference"], rtol=0., atol=2.e-12)
    delta = np.max(np.abs(np.array(other["c1"]) - saved["c1"]))
    print(f"First K66 chi=3: saved C1 {saved['eps_c1']:.10f}, "
          f"unbatched C1 {other['eps_c1']:.10f}, max entry difference {delta:.4g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", action="store_true", help="unbatched solver")
    parser.add_argument("--first", action="store_true", help="only the first seed per case")
    parser.add_argument("--compare-first", action="store_true",
                        help="also repeat the first K66 chi=3 run without batching")
    parser.add_argument("--resume", action="store_true", help="continue from --output")
    parser.add_argument("--output", type=Path, default=HERE/"rerun"/"layer_check.json")
    parser.add_argument("--check", type=Path, help="audit an existing run, skipping evolution")
    args = parser.parse_args()
    if not args.check:
        compute(args.output, args.reference, args.first, args.resume)
    verify(args.check or args.output, args.first)
    if args.compare_first:
        compare_first(args.check or args.output)

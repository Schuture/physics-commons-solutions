"""Recompute the revised P2B measurements and the P2C named cubic controls.

Call with --help for subsets. Each readout uses the original bp_qa.py estimators.
The extra residual measurement is made on a copy of the returned messages.
"""
import argparse
from itertools import combinations
import json
from pathlib import Path
import time

import numpy as np

import bp_qa
import batched_bp
from run_all_pc002932 import stats, sub_rel_error, pick_pairs

HERE = Path(__file__).resolve().parent
BIP = "BIP12_d4_g4"
MAIN = dict(bp_max_iter=6000, bp_tol=1.e-9, damping=0.5)
STRICT = dict(MAIN, bp_tol=1.e-11)
CAP = dict(MAIN, bp_max_iter=600)
OLD = dict(bp_max_iter=45, bp_tol=1.e-6, damping=0.)
EVOLUTION = dict(bp_iter_per_step=5, bp_tol=1.e-6, bp_final_iter=60)
TIGHT = dict(bp_iter_per_step=600, bp_tol=1.e-10, bp_final_iter=600)
LIMIT = 1.e-8
DT = 0.1


def make_bipartite_d_reg(m, d):
    """Circulant bipartite graph with offsets 0,...,d-1 in each row."""
    edges = [(i, m + (i + off) % m) for i in range(m) for off in range(d)]
    return 2 * m, bp_qa.canonical_edges(2 * m, edges)


def graph(name):
    if name == BIP:
        return make_bipartite_d_reg(6, 4)
    if name in ("K55", "K66"):
        return bp_qa.make_biclique(int(name[1]))
    if name == "RRG12_d3_g4":
        return bp_qa.make_d_regular_random(12, 3, np.random.default_rng(903), exact_girth=4)
    if name == "RRG16_d4_g4":
        return bp_qa.make_d_regular_random(16, 4, np.random.default_rng(904),
                                            exact_girth=4, max_tries=20000)
    raise ValueError(name)


class MonitoredTNS(bp_qa.GraphTNS):
    """Inspect every one- and two-site conditioned solve, including warm starts."""

    batch = False

    def run_bp(self, max_iter=100, tol=1.e-10, damping=0., site_ops=None, init_msgs=None):
        if site_ops and self.batch:
            m, it, d = batched_bp.solve(self, max_iter, tol, damping, site_ops, init_msgs)
        else:
            m, it, d = super().run_bp(max_iter, tol, damping, site_ops, init_msgs)
        if site_ops:
            # F is one synchronous trace-normalized BP step, with *no* damping.
            fm, _, _ = super().run_bp(1, 0., 0., site_ops, m)
            r = max(float(np.linalg.norm(fm[k] - m[k])) for k in m)
            if not np.isfinite([r, d]).all():
                raise ArithmeticError("Nonfinite BP residual")
            projectors = [f"{i}{'u' if op[0] else 'd'}" for i, op in site_ops.items()]
            self.solves.append(dict(pins=projectors, iterations=it, last_change=d,
                                    residual=r))
        return m, it, d


def readout(tns, ref, pairs, loops, config, *, require_convergence=True):
    """Single-site C1 on all pairs OR both loop orders on the same six pairs."""
    tns.solves = []
    if loops is None:
        c1, diff = bp_qa.compute_zz_correlators_cond1_bp(tns, **config)
        estimates = {"c1": c1}
    else:
        cd, diff = bp_qa.compute_zz_correlators_loop_bp_multi(
            tns, *loops, [0, 4], pairs=pairs, **config)
        estimates = {"l0": cd[0], "l4": cd[4]}
    dmax = max(x["last_change"] for x in tns.solves)
    rmax = max(x["residual"] for x in tns.solves)
    imax = max(x["iterations"] for x in tns.solves)
    if diff != dmax:
        raise ArithmeticError("Mismatch in last change diagnostic")
    converged = dmax < config["bp_tol"] and rmax < LIMIT
    if require_convergence and not converged:
        raise ArithmeticError(f"Readout did not converge: {dmax=}, {rmax=}, {imax=}")
    out = dict(max_last_change=dmax, max_residual=rmax, max_iterations=imax,
               converged=converged, solves=tns.solves)
    for name, matrix in estimates.items():
        out[name] = [float(matrix[i, j]) for i, j in pairs]
        out["eps_" + name] = sub_rel_error(matrix, ref, pairs)
    if loops is not None:
        out["delta"] = out["eps_l4"] - out["eps_l0"]
    return out


def summary(rows):
    """Means and SEMs over instances, including the *paired* l4 - l0 error."""
    metrics = ("eps_c1",) if "eps_c1" in rows[0] else ("eps_l0", "eps_l4", "delta")
    ans = {}
    for key in metrics:
        vals = [row[key] for row in rows]
        if not np.isfinite(vals).all():
            raise ArithmeticError("Nonfinite measurement")
        ans[key] = {k: v for k, v in stats(vals).items() if k in ("n", "mean", "sem")}
        if len(vals) == 1:
            ans[key]["sem"] = None
    for key in ("max_last_change", "max_residual", "max_iterations"):
        ans[key] = max(row[key] for row in rows)
    return ans


def cell(name, chi, ens, ta, count, *, kind, tighten=False, legacy=False,
         strict_readout=False, reference=False):
    n, edges = graph(name)
    all_loops = bp_qa.precompute_loop_structures(n, edges, 4)
    loops = all_loops if kind == "loop" else None
    pairs = (pick_pairs(n, edges, 6, seed=90 + n) if loops is not None
             else list(combinations(range(n), 2)))
    rows = []
    for i in range(count):
        seed = 70000 + 61 * i + (7000 if ens == "gauss_matched" else 0)
        j = bp_qa.sample_couplings(len(edges), ens, np.random.default_rng(seed))
        ref = bp_qa.evolve_exact_trotter_z2(n, edges, j, ta=ta, dt=DT)
        tns = MonitoredTNS(n, edges)
        # Keep the original code for the main K55 cell and both diagnostic caps.
        # All residuals are independently evaluated by the original update.
        tns.batch = not reference and (name != "K55" or tighten or strict_readout)
        evolution = TIGHT if tighten else EVOLUTION
        info = tns.evolve_trotter_bp_su(j, ta=ta, dt=DT, chi_max=chi, **evolution)
        del info["elapsed_s"]
        if tighten and info["max_bp_diff"] >= evolution["bp_tol"]:
            raise ArithmeticError(f"Layer BP did not converge: {info}")
        row = dict(seed=seed, evolution=info,
                   reference=[float(ref[a, b]) for a, b in pairs])
        # The original 60 norm updates are occasionally insufficient. Extra
        # sweeps refine only the warm start, leaving the tensors untouched.
        if info["final_bp_diff"] >= 1.e-11 and not tighten:
            if i == 0:
                # Diagnostic for the reported first instance, at the original
                # 60/45 iteration budgets before any final-norm refinement.
                batch = tns.batch
                tns.batch = False
                row["before_norm_refinement"] = readout(
                    tns, ref, pairs, loops, OLD, require_convergence=False)
                tns.batch = batch
            info["norm_change_after_60"] = info["final_bp_diff"]
            extra, d = tns.update_bp(max_iter=540, tol=1.e-11)
            info["final_bp_iter"] += extra
            info["final_bp_diff"] = d
        if info["final_bp_diff"] >= 1.e-11:
            raise ArithmeticError(f"Norm BP did not converge: {info}")
        row.update(readout(tns, ref, pairs, loops, STRICT if strict_readout else MAIN))
        if legacy:
            # A run stopping before 600 is unchanged by imposing the 600-step cap.
            if row["max_iterations"] > CAP["bp_max_iter"]:
                row["capped_600"] = readout(tns, ref, pairs, loops, CAP,
                                             require_convergence=False)
            # For diagnosis only. No legacy results enter the revised estimates.
            row["superseded_45_steps"] = readout(tns, ref, pairs, loops, OLD,
                                                require_convergence=False)
        rows.append(row)
        print(f"{name:12s} t={ta:g} chi={chi} {ens} seed={seed} "
              f"err={[round(v,7) for k,v in row.items() if k.startswith('eps_')]} "
              f"r={row['max_residual']:.3g} it={row['max_iterations']} "
              f"layer={info['max_bp_diff']:.3g}", flush=True)
    result = dict(graph=name, n=n, edges=edges, degree=len(edges)*2//n,
                  girth=int(bp_qa.graph_girth(n, edges)), n_4cycles=len(all_loops[0]),
                  chi=chi, ensemble=ens, ta=ta, kind=kind, pairs=pairs,
                  evolution=evolution, batched=tns.batch, raw=rows, **summary(rows))
    if strict_readout:
        result["readout"] = STRICT
    if legacy:
        result["capped_600"] = summary([r.get("capped_600", r) for r in rows])
        result["superseded_45_steps"] = summary([r["superseded_45_steps"] for r in rows])
    print("    ", summary(rows), flush=True)
    return result


def jobs(block):
    """The four original loop instances, five common C1 seeds and selected controls."""
    if block == "k55":
        yield ("K55", 4, "bimodal", 5., 4), dict(kind="loop", legacy=True)
    elif block == "c1":
        for chi in (4, 3, 2):
            for name in ("K66", BIP):
                yield (name, chi, "bimodal", 3.5, 5), dict(kind="c1")
    elif block == "loops":
        for ens in ("bimodal", "gauss_matched"):
            for chi in (4, 3, 2):
                for name in ("K66", BIP):
                    yield (name, chi, ens, 1.5, 4), dict(kind="loop")
    elif block == "controls":
        for name in ("RRG12_d3_g4", "RRG16_d4_g4"):
            yield (name, 4, "bimodal", 3.5, 5), dict(kind="c1")
    elif block == "loop_controls":
        for ens in ("bimodal", "gauss_matched"):
            for name in ("RRG12_d3_g4", "RRG16_d4_g4"):
                yield (name, 4, ens, 1.5, 4), dict(kind="loop")
    elif block == "tight":
        yield ("K55", 4, "bimodal", 5., 4), dict(kind="loop", tighten=True)
    elif block == "tolerance":
        yield ("K55", 4, "bimodal", 5., 4), dict(kind="loop", strict_readout=True)
    else:
        raise ValueError(block)


def run_p2c():
    """Original P2C protocol. These separate finite-iteration runs are unchanged."""
    p2c = {}
    for name, (n, edges), g, n_inst in [
        ("Heawood_N14_g6", bp_qa.make_heawood(), 6, 4),
        ("RRG_N14_g4", bp_qa.make_d_regular_random(14, 3, np.random.default_rng(801), exact_girth=4), 4, 4),
        ("Pappus_N18_g6", bp_qa.make_pappus(), 6, 3),
        ("RRG_N18_g4", bp_qa.make_d_regular_random(18, 3, np.random.default_rng(802), exact_girth=4), 4, 3),
        ("Desargues_N20_g6", bp_qa.make_desargues(), 6, 2),
        ("RRG_N20_g4", bp_qa.make_d_regular_random(20, 3, np.random.default_rng(803), exact_girth=4), 4, 2),
    ]:
        p2c[name] = {"n": n, "girth": g, "data": {}}
        for ta in [2.0, 4.0, 6.0]:
            rows = []
            for inst in range(n_inst):
                J = bp_qa.sample_couplings(len(edges), "bimodal", np.random.default_rng(60000 + inst * 53))
                c_ed = bp_qa.evolve_exact_trotter_z2(n, edges, J, ta=ta, dt=0.10)
                tns = bp_qa.GraphTNS(n, edges)
                info = tns.evolve_trotter_bp_su(J, ta=ta, dt=0.10, chi_max=8, bp_iter_per_step=4, bp_tol=1e-6, bp_final_iter=50)
                c_c1, _ = bp_qa.compute_zz_correlators_cond1_bp(tns, bp_max_iter=35, bp_tol=1e-6)
                rows.append({"eps_c1": bp_qa.corr_rel_error(c_c1, c_ed), "eps_edge": bp_qa.corr_edge_error(c_c1, c_ed, edges), "eps_g": info["eps_g_mean"]})
            s = {k: stats([r[k] for r in rows]) for k in ["eps_c1", "eps_edge", "eps_g"]}
            p2c[name]["data"][str(ta)] = s
            print(f"  {name:18s} ta={ta:3.1f}: C1={s['eps_c1']['mean']:.4f}±{s['eps_c1']['sem']:.4f} edge={s['eps_edge']['mean']:.4f}", flush=True)
    return p2c


BLOCKS = ("k55", "c1", "loops", "controls", "loop_controls", "tight", "tolerance",
          "cubic_N14_18_20")


def run_p2bc(out_path, blocks=BLOCKS, first=False, reference=False):
    """Recreate selected blocks in a fresh file, checkpointing by cell."""
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    res = dict(protocol=dict(dt=DT, readout=MAIN, capped_600=CAP, residual_limit=LIMIT,
                             superseded_45_steps=OLD), blocks={})
    start = time.perf_counter()
    for block in blocks:
        if block == "cubic_N14_18_20":
            res["blocks"][block] = run_p2c()
        else:
            cells = res["blocks"][block] = []
            for args, kw in jobs(block):
                if first:
                    args = (*args[:-1], 1)
                cells.append(cell(*args, **kw, reference=reference))
                out_path.write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
        out_path.write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    print(f"Wrote {out_path} in {time.perf_counter()-start:.1f}s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--block", choices=BLOCKS, action="append", help="repeatable, default all")
    parser.add_argument("--reference", action="store_true", help="unbatched square-root BP throughout")
    parser.add_argument("--first", action="store_true", help="diagnostic, first seed per P2B cell")
    parser.add_argument("--output", type=Path, default=HERE/"rerun"/"p2bc_results.json")
    args = parser.parse_args()
    run_p2bc(args.output, args.block or BLOCKS, args.first, args.reference)

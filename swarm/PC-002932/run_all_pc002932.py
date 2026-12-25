"""
Master reproducible benchmark runner for PC-002932 (parts 1, 2, 3, and unit).
Runs cleanly on 1 CPU core per part (OMP/OPENBLAS/MKL/NUMEXPR=1).
"""
import argparse
import json
import math
import os
import sys
import time
from typing import Dict, List

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bp_qa


def stats(vals: List[float]) -> Dict[str, float]:
    a = np.asarray(vals, dtype=float)
    a = a[np.isfinite(a)]
    if a.size == 0:
        return {"n": 0, "mean": float("nan"), "sem": float("nan"),
                "median": float("nan"), "q25": float("nan"), "q75": float("nan"),
                "p90": float("nan"), "max": float("nan")}
    return {
        "n": int(a.size),
        "mean": float(np.mean(a)),
        "sem": float(np.std(a, ddof=1) / math.sqrt(a.size)) if a.size > 1 else 0.0,
        "median": float(np.median(a)),
        "q25": float(np.percentile(a, 25)),
        "q75": float(np.percentile(a, 75)),
        "p90": float(np.percentile(a, 90)),
        "max": float(np.max(a)),
    }


def sub_rel_error(ca: np.ndarray, cref: np.ndarray, pairs) -> float:
    d = np.array([ca[i, j] - cref[i, j] for i, j in pairs])
    r = np.array([cref[i, j] for i, j in pairs])
    den = float(np.linalg.norm(r))
    return float(np.linalg.norm(d) / den) if den > 1e-15 else float(np.linalg.norm(d))


def pick_pairs(n: int, edges, max_pairs: int, seed: int) -> List[tuple]:
    rng = np.random.default_rng(seed)
    dmat = bp_qa.graph_distances(n, edges)
    all_p = [(i, j) for i in range(n) for j in range(i + 1, n)]
    if len(all_p) <= max_pairs:
        return all_p
    by_d: Dict[int, List[tuple]] = {}
    for i, j in all_p:
        by_d.setdefault(int(dmat[i, j]), []).append((i, j))
    for k in by_d:
        rng.shuffle(by_d[k])
    out = []
    keys = sorted(by_d.keys())
    pos = {k: 0 for k in keys}
    while len(out) < max_pairs:
        prog = False
        for k in keys:
            if pos[k] < len(by_d[k]):
                out.append(by_d[k][pos[k]])
                pos[k] += 1
                prog = True
                if len(out) >= max_pairs:
                    break
        if not prog:
            break
    return sorted(out)


def quad_schedule(s: float):
    return s * s, 2.0 * (1.0 - s) ** 2


def ising_stats(n: int, edges, J: np.ndarray):
    dim = 1 << n
    idx = np.arange(dim, dtype=np.uint32)
    en = np.zeros(dim, dtype=np.float64)
    for (u, v), j_uv in zip(edges, J):
        bu = (idx >> u) & 1
        bv = (idx >> v) & 1
        en += j_uv * (1.0 - 2.0 * (bu ^ bv).astype(np.float64))
    emin = float(np.min(en))
    gs_deg = int(np.sum(np.abs(en - emin) < 1e-9)) // 2
    x0 = int(np.argmin(en))
    adj = bp_qa.build_adj(n, edges)
    jmap = {(u, v): float(jv) for (u, v), jv in zip(edges, J)}
    zf = 0
    for u in range(n):
        h = 0.0
        for v in adj[u]:
            sv = 1.0 - 2.0 * ((x0 >> v) & 1)
            a, b = (u, v) if u < v else (v, u)
            h += jmap[(a, b)] * sv
        if abs(h) < 1e-9:
            zf += 1
    return emin, gs_deg, zf / n


def count_cycles_len(n: int, edges, length: int) -> int:
    info, _ = bp_qa.precompute_loop_structures(n, edges, length)
    return sum(1 for kind, ce, *_ in info if kind == "cycle" and len(ce) == length)


def run_part1(out_path: str) -> None:
    t0 = time.perf_counter()
    res: Dict = {"meta": {"part": 1, "dt": 0.10, "chi": 8}, "blocks": {}}
    ensembles = ["bimodal", "unif_128", "unif_matched", "gauss_matched"]

    # 1A: cyl3x4 (N=12, g=4, chi=8, dt=0.10) -- exact eps_evo & eps_read separation
    print("=== P1A: cyl3x4 (N=12, g=4, chi=8, dt=0.10) ===", flush=True)
    n, edges = bp_qa.make_grid_2d(3, 4, periodic_y=True)
    li4, lc4 = bp_qa.precompute_loop_structures(n, edges, 4)
    pairs = pick_pairs(n, edges, 6, seed=11)
    p1a = {}
    for ens in ensembles:
        p1a[ens] = {}
        for ta in [2.0, 4.0, 6.0, 8.0]:
            rows = []
            for inst in range(10):
                rng = np.random.default_rng(10000 + inst * 31 + ensembles.index(ens) * 1000)
                J = bp_qa.sample_couplings(len(edges), ens, rng)
                _, gs_deg, zf = ising_stats(n, edges, J)
                c_ed = bp_qa.evolve_exact_trotter_z2(n, edges, J, ta=ta, dt=0.10)
                q2 = float(np.mean(c_ed[np.triu_indices(n, 1)] ** 2))
                tns = bp_qa.GraphTNS(n, edges)
                info = tns.evolve_trotter_bp_su(J, ta=ta, dt=0.10, chi_max=8, bp_iter_per_step=4, bp_tol=1e-6, bp_final_iter=50)
                c_tns = bp_qa.exact_tns_zz(tns)
                c_c1, d1 = bp_qa.compute_zz_correlators_cond1_bp(tns, bp_max_iter=35, bp_tol=1e-6)
                row = {
                    "eps_c1": bp_qa.corr_rel_error(c_c1, c_ed),
                    "eps_evo": bp_qa.corr_rel_error(c_tns, c_ed),
                    "eps_read_c1": bp_qa.corr_rel_error(c_c1, c_tns),
                    "eps_g": info["eps_g_mean"],
                    "q2": q2, "gs_deg": gs_deg, "zf": zf,
                }
                if inst < 6:
                    cd, _ = bp_qa.compute_zz_correlators_loop_bp_multi(tns, li4, lc4, [0, 4], pairs=pairs, bp_max_iter=35, bp_tol=1e-6)
                    row["eps_l0"] = sub_rel_error(cd[0], c_ed, pairs)
                    row["eps_l4"] = sub_rel_error(cd[4], c_ed, pairs)
                    row["eps_read_l0"] = sub_rel_error(cd[0], c_tns, pairs)
                    row["eps_read_l4"] = sub_rel_error(cd[4], c_tns, pairs)
                rows.append(row)
            s = {k: stats([r[k] for r in rows if k in r]) for k in ["eps_c1", "eps_evo", "eps_read_c1", "eps_l0", "eps_l4", "eps_read_l0", "eps_read_l4", "eps_g", "q2", "gs_deg", "zf"]}
            s["raw"] = rows
            p1a[ens][str(ta)] = s
            print(f"  cyl3x4 {ens:13s} ta={ta:3.1f}: C1={s['eps_c1']['mean']:.4f}±{s['eps_c1']['sem']:.4f} (max {s['eps_c1']['max']:.4f}) evo={s['eps_evo']['mean']:.4f}±{s['eps_evo']['sem']:.4f} l0={s['eps_l0']['mean']:.4f} l4={s['eps_l4']['mean']:.4f} q2={s['q2']['mean']:.3f} deg={s['gs_deg']['mean']:.1f} zf={s['zf']['mean']:.2f}", flush=True)
    res["blocks"]["cyl3x4"] = {"n": n, "girth": 4, "data": p1a}

    # 1B: rrg16_g4 paired coupling discreteness (N=16, d=3, g=4, chi=8, dt=0.10)
    print("=== P1B: rrg16_g4 (N=16, d=3, g=4, chi=8, dt=0.10) ===", flush=True)
    graphs = [bp_qa.make_d_regular_random(16, 3, np.random.default_rng(3000 + i), exact_girth=4) for i in range(8)]
    p1b = {}
    for ens in ensembles:
        p1b[ens] = {}
        for ta in [2.0, 4.0, 8.0]:
            rows = []
            for inst, (n, edges) in enumerate(graphs):
                rng = np.random.default_rng(30000 + inst * 41 + ensembles.index(ens) * 1000)
                J = bp_qa.sample_couplings(len(edges), ens, rng)
                c_ed = bp_qa.evolve_exact_trotter_z2(n, edges, J, ta=ta, dt=0.10)
                q2 = float(np.mean(c_ed[np.triu_indices(n, 1)] ** 2))
                tns = bp_qa.GraphTNS(n, edges)
                info = tns.evolve_trotter_bp_su(J, ta=ta, dt=0.10, chi_max=8, bp_iter_per_step=4, bp_tol=1e-6, bp_final_iter=50)
                c_c1, _ = bp_qa.compute_zz_correlators_cond1_bp(tns, bp_max_iter=35, bp_tol=1e-6)
                row = {"eps_c1": bp_qa.corr_rel_error(c_c1, c_ed), "eps_edge": bp_qa.corr_edge_error(c_c1, c_ed, edges), "eps_g": info["eps_g_mean"], "q2": q2}
                if inst < 4:
                    li4, lc4 = bp_qa.precompute_loop_structures(n, edges, 4)
                    pc = pick_pairs(n, edges, 6, seed=33 + inst)
                    cd, _ = bp_qa.compute_zz_correlators_loop_bp_multi(tns, li4, lc4, [0, 4], pairs=pc, bp_max_iter=35, bp_tol=1e-6)
                    row["eps_l0"] = sub_rel_error(cd[0], c_ed, pc)
                    row["eps_l4"] = sub_rel_error(cd[4], c_ed, pc)
                rows.append(row)
            s = {k: stats([r[k] for r in rows if k in r]) for k in ["eps_c1", "eps_edge", "eps_l0", "eps_l4", "eps_g", "q2"]}
            s["raw"] = rows
            p1b[ens][str(ta)] = s
            print(f"  rrg16g4 {ens:13s} ta={ta:3.1f}: C1={s['eps_c1']['mean']:.4f}±{s['eps_c1']['sem']:.4f} (max {s['eps_c1']['max']:.4f}) l0={s['eps_l0']['mean']:.4f} l4={s['eps_l4']['mean']:.4f} q2={s['q2']['mean']:.3f}", flush=True)
    res["blocks"]["rrg16_g4"] = {"n": 16, "d": 3, "girth": 4, "data": p1b}

    # 1C: Quadratic schedule check on cyl3x4
    print("=== P1C: Quadratic schedule cyl3x4 (J=s^2, Gamma=2(1-s)^2) ===", flush=True)
    n, edges = bp_qa.make_grid_2d(3, 4, periodic_y=True)
    li4, lc4 = bp_qa.precompute_loop_structures(n, edges, 4)
    pairs = pick_pairs(n, edges, 6, seed=44)
    p1c = {}
    for ens in ["bimodal", "unif_matched", "gauss_matched"]:
        p1c[ens] = {}
        for ta in [4.0, 8.0]:
            rows = []
            for inst in range(8):
                rng = np.random.default_rng(40000 + inst * 29 + ensembles.index(ens) * 1000)
                J = bp_qa.sample_couplings(len(edges), ens, rng)
                c_ed = bp_qa.evolve_exact_trotter_z2(n, edges, J, ta=ta, dt=0.10, schedule=quad_schedule)
                tns = bp_qa.GraphTNS(n, edges)
                tns.evolve_trotter_bp_su(J, ta=ta, dt=0.10, chi_max=8, schedule=quad_schedule, bp_iter_per_step=4, bp_tol=1e-6, bp_final_iter=50)
                c_tns = bp_qa.exact_tns_zz(tns)
                c_c1, _ = bp_qa.compute_zz_correlators_cond1_bp(tns, bp_max_iter=35, bp_tol=1e-6)
                row = {"eps_c1": bp_qa.corr_rel_error(c_c1, c_ed), "eps_evo": bp_qa.corr_rel_error(c_tns, c_ed)}
                if inst < 4:
                    cd, _ = bp_qa.compute_zz_correlators_loop_bp_multi(tns, li4, lc4, [0, 4], pairs=pairs, bp_max_iter=35, bp_tol=1e-6)
                    row["eps_l0"] = sub_rel_error(cd[0], c_ed, pairs)
                    row["eps_l4"] = sub_rel_error(cd[4], c_ed, pairs)
                rows.append(row)
            s = {k: stats([r[k] for r in rows if k in r]) for k in ["eps_c1", "eps_evo", "eps_l0", "eps_l4"]}
            s["raw"] = rows
            p1c[ens][str(ta)] = s
            print(f"  quad cyl3x4 {ens:13s} ta={ta:3.1f}: C1={s['eps_c1']['mean']:.4f}±{s['eps_c1']['sem']:.4f} evo={s['eps_evo']['mean']:.4f} l4={s['eps_l4']['mean']:.4f}", flush=True)
    res["blocks"]["quad_cyl3x4"] = p1c

    res["elapsed_s"] = time.perf_counter() - t0
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"Saved {out_path} in {res['elapsed_s']:.1f}s", flush=True)


def run_part2(out_path: str) -> None:
    t0 = time.perf_counter()
    res: Dict = {"meta": {"part": 2, "dt": 0.10}, "blocks": {}}

    # 2A: Pure girth isolation (N=16, d=3, g=3,4,5,6=GP(8,3), chi=8, dt=0.10)
    print("=== P2A: Pure girth control (N=16, d=3, g=3,4,5,6) ===", flush=True)
    g_graphs = {
        3: [bp_qa.make_d_regular_random(16, 3, np.random.default_rng(500 + i), exact_girth=3) for i in range(8)],
        4: [bp_qa.make_d_regular_random(16, 3, np.random.default_rng(600 + i), exact_girth=4) for i in range(8)],
        5: [bp_qa.make_d_regular_random(16, 3, np.random.default_rng(700 + i), exact_girth=5, max_tries=20000) for i in range(8)],
        6: [bp_qa.make_generalized_petersen(8, 3)] * 8,
    }
    p2a_meta = {}
    for g, gl in g_graphs.items():
        cs = [count_cycles_len(n, e, g) for n, e in gl]
        p2a_meta[str(g)] = {"mean_g_cycles": float(np.mean(cs))}
    p2a = {"meta": p2a_meta, "data": {}}
    for ens in ["bimodal", "gauss_matched"]:
        p2a["data"][ens] = {}
        for g in [3, 4, 5, 6]:
            p2a["data"][ens][str(g)] = {}
            for ta in [2.0, 4.0, 6.0, 8.0]:
                rows = []
                for inst in range(8):
                    n, edges = g_graphs[g][inst]
                    J = bp_qa.sample_couplings(len(edges), ens, np.random.default_rng(50000 + inst * 43 + (0 if ens == "bimodal" else 5000)))
                    c_ed = bp_qa.evolve_exact_trotter_z2(n, edges, J, ta=ta, dt=0.10)
                    tns = bp_qa.GraphTNS(n, edges)
                    info = tns.evolve_trotter_bp_su(J, ta=ta, dt=0.10, chi_max=8, bp_iter_per_step=4, bp_tol=1e-6, bp_final_iter=50)
                    c_c1, _ = bp_qa.compute_zz_correlators_cond1_bp(tns, bp_max_iter=35, bp_tol=1e-6)
                    row = {"eps_c1": bp_qa.corr_rel_error(c_c1, c_ed), "eps_edge": bp_qa.corr_edge_error(c_c1, c_ed, edges), "eps_g": info["eps_g_mean"]}
                    if inst < 4:
                        li, lc = bp_qa.precompute_loop_structures(n, edges, g)
                        pairs = pick_pairs(n, edges, 6, seed=70 + g * 100 + inst)
                        cd, _ = bp_qa.compute_zz_correlators_loop_bp_multi(tns, li, lc, [0, g], pairs=pairs, bp_max_iter=35, bp_tol=1e-6)
                        row["eps_l0"] = sub_rel_error(cd[0], c_ed, pairs)
                        row["eps_lg"] = sub_rel_error(cd[g], c_ed, pairs)
                    rows.append(row)
                s = {k: stats([r[k] for r in rows if k in r]) for k in ["eps_c1", "eps_edge", "eps_l0", "eps_lg", "eps_g"]}
                s["raw"] = rows
                p2a["data"][ens][str(g)][str(ta)] = s
                print(f"  N16d3 {ens:13s} g={g} ta={ta:3.1f}: C1={s['eps_c1']['mean']:.4f}±{s['eps_c1']['sem']:.4f} edge={s['eps_edge']['mean']:.4f} l0={s['eps_l0']['mean']:.4f} lg={s['eps_lg']['mean']:.4f}", flush=True)
    res["blocks"]["girth_N16_d3"] = p2a

    # 2B: Bicliques K_{m,m} (m=3,4,5,6) vs RRG(12, d=3/4, g=4)
    print("=== P2B: Bicliques K_{m,m} vs RRG12 (g=4) ===", flush=True)
    bic_configs = [
        ("K33", bp_qa.make_biclique(3, 3), 4, True, 8),
        ("K44", bp_qa.make_biclique(4, 4), 4, True, 8),
        ("K55", bp_qa.make_biclique(5, 5), 4, False, 6),
        ("K66", bp_qa.make_biclique(6, 6), 3, False, 5),
        ("RRG12_d4_g4", bp_qa.make_d_regular_random(12, 4, np.random.default_rng(904), exact_girth=4), 4, False, 6),
        ("RRG12_d3_g4", bp_qa.make_d_regular_random(12, 3, np.random.default_rng(903), exact_girth=4), 4, False, 6),
    ]
    p2b = {}
    for name, (n, edges), chi, do_ex, n_inst in bic_configs:
        c4 = count_cycles_len(n, edges, 4)
        deg = len(bp_qa.build_adj(n, edges)[0])
        p2b[name] = {"n": n, "deg": deg, "girth": int(bp_qa.graph_girth(n, edges)), "n_4cycles": c4, "chi": chi, "data": {}}
        li4, lc4 = bp_qa.precompute_loop_structures(n, edges, 4)
        pairs = pick_pairs(n, edges, 6, seed=90 + n)
        for ens in ["bimodal", "gauss_matched"]:
            p2b[name]["data"][ens] = {}
            for ta in [1.5, 2.5, 3.5, 5.0]:
                rows = []
                for inst in range(n_inst):
                    J = bp_qa.sample_couplings(len(edges), ens, np.random.default_rng(70000 + inst * 61 + (0 if ens == "bimodal" else 7000)))
                    c_ed = bp_qa.evolve_exact_trotter_z2(n, edges, J, ta=ta, dt=0.10)
                    tns = bp_qa.GraphTNS(n, edges)
                    info = tns.evolve_trotter_bp_su(J, ta=ta, dt=0.10, chi_max=chi, bp_iter_per_step=5, bp_tol=1e-6, bp_final_iter=60)
                    c_c1, d1 = bp_qa.compute_zz_correlators_cond1_bp(tns, bp_max_iter=45, bp_tol=1e-6)
                    row = {"eps_c1": bp_qa.corr_rel_error(c_c1, c_ed), "eps_g": info["eps_g_mean"], "a0_norm": float(np.linalg.norm(tns.tensors[0]))}
                    if do_ex:
                        c_tns = bp_qa.exact_tns_zz(tns)
                        row["eps_evo"] = bp_qa.corr_rel_error(c_tns, c_ed)
                    if inst < 4:
                        cd, d2 = bp_qa.compute_zz_correlators_loop_bp_multi(tns, li4, lc4, [0, 4], pairs=pairs, bp_max_iter=45, bp_tol=1e-6)
                        l0v = np.array([cd[0][i, j] for i, j in pairs])
                        edv = np.array([c_ed[i, j] for i, j in pairs])
                        row["eps_l0"] = sub_rel_error(cd[0], c_ed, pairs)
                        row["eps_l4"] = sub_rel_error(cd[4], c_ed, pairs)
                        row["overpol_l0"] = float(np.mean(l0v ** 2) / max(float(np.mean(edv ** 2)), 1e-12))
                        row["l0_sat"] = int(np.mean(np.abs(l0v) > 0.99) > 0.25)
                    rows.append(row)
                keys = ["eps_c1", "eps_l0", "eps_l4", "overpol_l0", "eps_g", "a0_norm"] + (["eps_evo"] if do_ex else [])
                s = {k: stats([r[k] for r in rows if k in r]) for k in keys}
                s["l0_sat_frac"] = float(np.mean([r["l0_sat"] for r in rows if "l0_sat" in r]))
                s["raw"] = rows
                p2b[name]["data"][ens][str(ta)] = s
                ev = f" evo={s['eps_evo']['mean']:.3f}" if do_ex else ""
                print(f"  {name:11s} (z={deg},#C4={c4:3d}) {ens:13s} ta={ta:3.1f}: C1={s['eps_c1']['mean']:.4f}±{s['eps_c1']['sem']:.4f} l0={s['eps_l0']['mean']:.4f} l4={s['eps_l4']['mean']:.4f}{ev} sat={s['l0_sat_frac']:.2f}", flush=True)
    res["blocks"]["bicliques_vs_rrg"] = p2b

    # 2C: Named cubic g=6 vs g=4 (N=14, 18, 20)
    print("=== P2C: Named cubic g=6 vs g=4 (N=14, 18, 20) ===", flush=True)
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
    res["blocks"]["cubic_N14_18_20"] = p2c

    res["elapsed_s"] = time.perf_counter() - t0
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"Saved {out_path} in {res['elapsed_s']:.1f}s", flush=True)


def run_part3(out_path: str) -> None:
    t0 = time.perf_counter()
    res: Dict = {"meta": {"part": 3}, "blocks": {}}

    # 3A: Exact Trotter dt convergence vs Krylov expm_multiply (dt=0.01, ta=6.0)
    print("=== P3A: Trotter dt convergence vs Krylov (ta=6.0) ===", flush=True)
    p3a = {}
    for name, (n, edges) in [
        ("cyl4x4", bp_qa.make_grid_2d(4, 4, periodic_y=True)),
        ("rrg16_g4", bp_qa.make_d_regular_random(16, 3, np.random.default_rng(3000), exact_girth=4)),
        ("K44", bp_qa.make_biclique(4, 4)),
    ]:
        p3a[name] = {}
        for ens in ["bimodal", "gauss_matched"]:
            J = bp_qa.sample_couplings(len(edges), ens, np.random.default_rng(81000 + len(edges)))
            c_kry = bp_qa.evolve_exact_krylov_z2(n, edges, J, ta=6.0, dt=0.01)
            c_kry2 = bp_qa.evolve_exact_krylov_z2(n, edges, J, ta=6.0, dt=0.02)
            rows = []
            for dt in [0.2, 0.1, 0.05, 0.025, 0.0125]:
                ct = bp_qa.evolve_exact_trotter_z2(n, edges, J, ta=6.0, dt=dt)
                rows.append({"dt": dt, "eps_vs_krylov": bp_qa.corr_rel_error(ct, c_kry), "max_vs_krylov": bp_qa.corr_max_error(ct, c_kry)})
            p3a[name][ens] = {"kry_002_vs_001": bp_qa.corr_rel_error(c_kry2, c_kry), "rows": rows}
            print(f"  {name:9s} {ens:13s} (kry2={p3a[name][ens]['kry_002_vs_001']:.1e}): " +
                  " ".join(f"{r['dt']}:{r['eps_vs_krylov']:.2e}" for r in rows), flush=True)
    res["blocks"]["trotter_dt"] = p3a

    # 3B: cyl4x4 coupling discreteness (matches 2503.05693 Table I size N=16!)
    print("=== P3B: cyl4x4 coupling discreteness (N=16, chi=8, dt=0.10) ===", flush=True)
    n, edges = bp_qa.make_grid_2d(4, 4, periodic_y=True)
    li4, lc4 = bp_qa.precompute_loop_structures(n, edges, 4)
    pairs = pick_pairs(n, edges, 6, seed=22)
    ensembles = ["bimodal", "unif_128", "unif_matched", "gauss_matched"]
    p3b = {}
    for ens in ensembles:
        p3b[ens] = {}
        for ta in [2.0, 4.0, 8.0]:
            rows = []
            for inst in range(6):
                J = bp_qa.sample_couplings(len(edges), ens, np.random.default_rng(20000 + inst * 37 + ensembles.index(ens) * 1000))
                c_ed = bp_qa.evolve_exact_trotter_z2(n, edges, J, ta=ta, dt=0.10)
                q2 = float(np.mean(c_ed[np.triu_indices(n, 1)] ** 2))
                tns = bp_qa.GraphTNS(n, edges)
                info = tns.evolve_trotter_bp_su(J, ta=ta, dt=0.10, chi_max=8, bp_iter_per_step=4, bp_tol=1e-6, bp_final_iter=50)
                c_c1, _ = bp_qa.compute_zz_correlators_cond1_bp(tns, bp_max_iter=35, bp_tol=1e-6)
                row = {"eps_c1": bp_qa.corr_rel_error(c_c1, c_ed), "eps_g": info["eps_g_mean"], "q2": q2}
                if inst < 3:
                    cd, _ = bp_qa.compute_zz_correlators_loop_bp_multi(tns, li4, lc4, [0, 4], pairs=pairs, bp_max_iter=35, bp_tol=1e-6)
                    row["eps_l0"] = sub_rel_error(cd[0], c_ed, pairs)
                    row["eps_l4"] = sub_rel_error(cd[4], c_ed, pairs)
                rows.append(row)
            s = {k: stats([r[k] for r in rows if k in r]) for k in ["eps_c1", "eps_l0", "eps_l4", "eps_g", "q2"]}
            s["raw"] = rows
            p3b[ens][str(ta)] = s
            print(f"  cyl4x4 {ens:13s} ta={ta:3.1f}: C1={s['eps_c1']['mean']:.4f}±{s['eps_c1']['sem']:.4f} (max {s['eps_c1']['max']:.4f}) l0={s['eps_l0']['mean']:.4f} l4={s['eps_l4']['mean']:.4f} q2={s['q2']['mean']:.3f}", flush=True)
    res["blocks"]["cyl4x4"] = p3b

    # 3C: Bond-dim chi convergence (chi=2,4,8,12, and 16 on d=3!)
    print("=== P3C: Bond-dim chi convergence vs ED (dt=0.10) ===", flush=True)
    p3c = {}
    for name, (n, edges), chis in [
        ("cyl4x4", bp_qa.make_grid_2d(4, 4, periodic_y=True), [2, 4, 8, 12]),
        ("rrg16_g4", bp_qa.make_d_regular_random(16, 3, np.random.default_rng(3001), exact_girth=4), [2, 4, 8, 12, 16]),
    ]:
        p3c[name] = {}
        for ta in [4.0, 8.0]:
            p3c[name][str(ta)] = {}
            for ens in ["bimodal", "gauss_matched"]:
                per_chi = {str(c): [] for c in chis}
                for inst in range(3):
                    J = bp_qa.sample_couplings(len(edges), ens, np.random.default_rng(82000 + inst * 17 + (0 if ens == "bimodal" else 500)))
                    c_ed = bp_qa.evolve_exact_trotter_z2(n, edges, J, ta=ta, dt=0.10)
                    for chi in chis:
                        tns = bp_qa.GraphTNS(n, edges)
                        info = tns.evolve_trotter_bp_su(J, ta=ta, dt=0.10, chi_max=chi, bp_iter_per_step=4, bp_tol=1e-6, bp_final_iter=50)
                        c_c1, _ = bp_qa.compute_zz_correlators_cond1_bp(tns, bp_max_iter=35, bp_tol=1e-6)
                        per_chi[str(chi)].append({"eps_c1": bp_qa.corr_rel_error(c_c1, c_ed), "eps_g": info["eps_g_mean"], "eps_g_max": info["eps_g_max"], "elapsed_s": info["elapsed_s"]})
                p3c[name][str(ta)][ens] = {str(c): {k: stats([r[k] for r in per_chi[str(c)]]) for k in ["eps_c1", "eps_g", "eps_g_max", "elapsed_s"]} for c in chis}
                line = " ".join(f"c{c}:{p3c[name][str(ta)][ens][str(c)]['eps_c1']['mean']:.4f}({p3c[name][str(ta)][ens][str(c)]['eps_g']['mean']:.1e})" for c in chis)
                print(f"  {name:9s} ta={ta:3.1f} {ens:13s}: {line}", flush=True)
    res["blocks"]["chi_conv"] = p3c

    # 3D: Loop-order l_max convergence (ta=4.0, bimodal, chi=8, dt=0.10)
    print("=== P3D: Loop-order l_max convergence (ta=4.0, bimodal) ===", flush=True)
    p3d = {}
    for name, (n, edges), llist, do_ex in [
        ("cyl3x4", bp_qa.make_grid_2d(3, 4, periodic_y=True), [0, 4, 6], True),
        ("rrg16_g3", bp_qa.make_d_regular_random(16, 3, np.random.default_rng(500), exact_girth=3), [0, 3, 4, 5, 6], False),
        ("rrg16_g4", bp_qa.make_d_regular_random(16, 3, np.random.default_rng(600), exact_girth=4), [0, 4, 5, 6], False),
        ("rrg16_g5", bp_qa.make_d_regular_random(16, 3, np.random.default_rng(700), exact_girth=5, max_tries=20000), [0, 5, 6], False),
        ("GP83_g6", bp_qa.make_generalized_petersen(8, 3), [0, 6], False),
    ]:
        li, lc = bp_qa.precompute_loop_structures(n, edges, max(llist))
        pr = list(edges[:8])
        by_l = {str(l): [] for l in llist}
        ev = []
        for inst in range(4):
            J = bp_qa.sample_couplings(len(edges), "bimodal", np.random.default_rng(83000 + inst * 23))
            c_ed = bp_qa.evolve_exact_trotter_z2(n, edges, J, ta=4.0, dt=0.10)
            tns = bp_qa.GraphTNS(n, edges)
            tns.evolve_trotter_bp_su(J, ta=4.0, dt=0.10, chi_max=8, bp_iter_per_step=5, bp_tol=1e-7, bp_final_iter=60)
            c_tns = bp_qa.exact_tns_zz(tns) if do_ex else None
            if do_ex:
                ev.append(sub_rel_error(c_tns, c_ed, pr))
            cd, _ = bp_qa.compute_zz_correlators_loop_bp_multi(tns, li, lc, llist, pairs=pr, bp_max_iter=40, bp_tol=1e-7)
            for l in llist:
                d = {"vs_ed": sub_rel_error(cd[l], c_ed, pr)}
                if do_ex:
                    d["vs_tns"] = sub_rel_error(cd[l], c_tns, pr)
                by_l[str(l)].append(d)
        p3d[name] = {
            "n_conn": len(li),
            "evo_sub": stats(ev) if do_ex else None,
            "by_lmax": {str(l): {"vs_ed": stats([r["vs_ed"] for r in by_l[str(l)]]), **({"vs_tns": stats([r["vs_tns"] for r in by_l[str(l)]])} if do_ex else {})} for l in llist},
        }
        ls = " ".join(f"l{l}={p3d[name]['by_lmax'][str(l)]['vs_ed']['mean']:.4f}" for l in llist)
        evs = f" (evo={p3d[name]['evo_sub']['mean']:.4f})" if do_ex else ""
        print(f"  {name:10s} (#c={len(li):3d}){evs}: {ls}", flush=True)
    res["blocks"]["lmax_conv"] = p3d

    # 3E: N=20 cyl4x5 exact Z2 ED push
    print("=== P3E: N=20 cyl4x5 exact Z2 ED push ===", flush=True)
    n, edges = bp_qa.make_grid_2d(4, 5, periodic_y=True)
    p3e = {}
    for ta in [2.0, 4.0, 6.0]:
        rows = []
        for inst in range(2):
            J = bp_qa.sample_couplings(len(edges), "bimodal", np.random.default_rng(84000 + inst * 31))
            t_ed0 = time.perf_counter()
            c_ed = bp_qa.evolve_exact_trotter_z2(n, edges, J, ta=ta, dt=0.10)
            ted = time.perf_counter() - t_ed0
            tns = bp_qa.GraphTNS(n, edges)
            info = tns.evolve_trotter_bp_su(J, ta=ta, dt=0.10, chi_max=8, bp_iter_per_step=4, bp_tol=1e-6, bp_final_iter=50)
            c_c1, _ = bp_qa.compute_zz_correlators_cond1_bp(tns, bp_max_iter=35, bp_tol=1e-6)
            rows.append({"eps_c1": bp_qa.corr_rel_error(c_c1, c_ed), "eps_edge": bp_qa.corr_edge_error(c_c1, c_ed, edges), "eps_g": info["eps_g_mean"], "ed_s": ted})
        s = {k: stats([r[k] for r in rows]) for k in ["eps_c1", "eps_edge", "eps_g", "ed_s"]}
        p3e[str(ta)] = s
        print(f"  cyl4x5 (N=20) ta={ta:3.1f}: C1={s['eps_c1']['mean']:.4f}±{s['eps_c1']['sem']:.4f} edge={s['eps_edge']['mean']:.4f} ED={s['ed_s']['mean']:.1f}s", flush=True)
    res["blocks"]["N20_cyl4x5"] = p3e

    # 3F: Large-N self-consistency (N=16, 24, 32, 48, 64, ta=4.0, dt=0.10, chi=4 vs 8)
    print("=== P3F: Large-N self-consistency (N=16..64, ta=4.0, bimodal) ===", flush=True)
    p3f = {"rrg3": {}, "cyl2d": {}, "diamond3d": {}}
    for n_r, min_g in [(16, 4), (24, 5), (32, 5), (48, 6), (64, 6)]:
        rows = []
        gs = []
        for inst in range(2):
            try:
                n, edges = bp_qa.make_d_regular_random(n_r, 3, np.random.default_rng(9000 + n_r * 10 + inst), min_girth=min_g, max_tries=25000)
            except RuntimeError:
                n, edges = bp_qa.make_d_regular_random(n_r, 3, np.random.default_rng(9000 + n_r * 10 + inst), min_girth=max(3, min_g - 1), max_tries=25000)
            g = int(bp_qa.graph_girth(n, edges))
            gs.append(g)
            J = bp_qa.sample_couplings(len(edges), "bimodal", np.random.default_rng(91000 + n_r * 100 + inst))
            t4 = bp_qa.GraphTNS(n, edges)
            i4 = t4.evolve_trotter_bp_su(J, ta=4.0, dt=0.10, chi_max=4, bp_iter_per_step=4, bp_tol=1e-6, bp_final_iter=40)
            c4, _ = bp_qa.compute_zz_correlators_cond1_bp(t4, bp_max_iter=30, bp_tol=1e-6)
            t8 = bp_qa.GraphTNS(n, edges)
            i8 = t8.evolve_trotter_bp_su(J, ta=4.0, dt=0.10, chi_max=8, bp_iter_per_step=4, bp_tol=1e-6, bp_final_iter=40)
            c8, _ = bp_qa.compute_zz_correlators_cond1_bp(t8, bp_max_iter=30, bp_tol=1e-6)
            lm = min(g, 6)
            li, lc = bp_qa.precompute_loop_structures(n, edges, lm)
            se = edges[:6]
            cd, _ = bp_qa.compute_zz_correlators_loop_bp_multi(t8, li, lc, [0, lm], pairs=se, bp_max_iter=30, bp_tol=1e-6)
            cyc_e = {edges[ei] for _, ce, *_ in li for ei in ce}
            rows.append({"girth": g, "n_cores": len(li), "f_cyc": float(np.mean([e in cyc_e for e in se])),
                         "eps_g4": i4["eps_g_mean"], "eps_g8": i8["eps_g_mean"],
                         "d_chi48": bp_qa.corr_rel_error(c4, c8), "eps_bp": sub_rel_error(cd[0], cd[lm], se)})
        s = {k: stats([r[k] for r in rows]) for k in ["girth", "n_cores", "f_cyc", "eps_g4", "eps_g8", "d_chi48", "eps_bp"]}
        p3f["rrg3"][str(n_r)] = s
        print(f"  RRG3 N={n_r:2d} g={gs} (#c={s['n_cores']['mean']:.1f}, f_cyc={s['f_cyc']['mean']:.2f}): d_chi48={s['d_chi48']['mean']:.2e} eps_BP={s['eps_bp']['mean']:.4f}±{s['eps_bp']['sem']:.4f} eps_g8={s['eps_g8']['mean']:.1e}", flush=True)

    for lx, ly in [(4, 4), (4, 6), (4, 8), (6, 8), (8, 8)]:
        n, edges = bp_qa.make_grid_2d(lx, ly, periodic_y=True)
        g = int(bp_qa.graph_girth(n, edges))
        li, lc = bp_qa.precompute_loop_structures(n, edges, 4)
        se = edges[:6]
        rows = []
        for inst in range(2 if lx * ly <= 32 else 1):
            J = bp_qa.sample_couplings(len(edges), "bimodal", np.random.default_rng(92000 + n * 100 + inst))
            t4 = bp_qa.GraphTNS(n, edges)
            i4 = t4.evolve_trotter_bp_su(J, ta=4.0, dt=0.10, chi_max=4, bp_iter_per_step=4, bp_tol=1e-6, bp_final_iter=40)
            c4, _ = bp_qa.compute_zz_correlators_cond1_bp(t4, bp_max_iter=30, bp_tol=1e-6)
            t8 = bp_qa.GraphTNS(n, edges)
            i8 = t8.evolve_trotter_bp_su(J, ta=4.0, dt=0.10, chi_max=8, bp_iter_per_step=4, bp_tol=1e-6, bp_final_iter=40)
            c8, _ = bp_qa.compute_zz_correlators_cond1_bp(t8, bp_max_iter=30, bp_tol=1e-6)
            cd, _ = bp_qa.compute_zz_correlators_loop_bp_multi(t8, li, lc, [0, 4], pairs=se, bp_max_iter=30, bp_tol=1e-6)
            rows.append({"girth": g, "n_cores": len(li), "eps_g4": i4["eps_g_mean"], "eps_g8": i8["eps_g_mean"],
                         "d_chi48": bp_qa.corr_rel_error(c4, c8), "eps_bp": sub_rel_error(cd[0], cd[4], se)})
        s = {k: stats([r[k] for r in rows]) for k in ["girth", "n_cores", "eps_g4", "eps_g8", "d_chi48", "eps_bp"]}
        p3f["cyl2d"][f"{lx}x{ly}"] = s
        print(f"  CYL2D {lx}x{ly} (N={n:2d}, g={g}, #c={len(li):3d}): d_chi48={s['d_chi48']['mean']:.2e} eps_BP={s['eps_bp']['mean']:.4f}±{s['eps_bp']['sem']:.4f} eps_g8={s['eps_g8']['mean']:.1e}", flush=True)

    for n_d in [16, 32, 64]:
        n, edges = bp_qa.make_diamond_cell(n_d)
        g = int(bp_qa.graph_girth(n, edges))
        lm = min(g, 6)
        li, lc = bp_qa.precompute_loop_structures(n, edges, lm)
        se = edges[:6]
        rows = []
        for inst in range(2 if n_d <= 32 else 1):
            J = bp_qa.sample_couplings(len(edges), "bimodal", np.random.default_rng(93000 + n_d * 100 + inst))
            t4 = bp_qa.GraphTNS(n, edges)
            i4 = t4.evolve_trotter_bp_su(J, ta=4.0, dt=0.10, chi_max=4, bp_iter_per_step=4, bp_tol=1e-6, bp_final_iter=40)
            c4, _ = bp_qa.compute_zz_correlators_cond1_bp(t4, bp_max_iter=30, bp_tol=1e-6)
            t8 = bp_qa.GraphTNS(n, edges)
            i8 = t8.evolve_trotter_bp_su(J, ta=4.0, dt=0.10, chi_max=8, bp_iter_per_step=4, bp_tol=1e-6, bp_final_iter=40)
            c8, _ = bp_qa.compute_zz_correlators_cond1_bp(t8, bp_max_iter=30, bp_tol=1e-6)
            cd, _ = bp_qa.compute_zz_correlators_loop_bp_multi(t8, li, lc, [0, lm], pairs=se, bp_max_iter=30, bp_tol=1e-6)
            rows.append({"girth": g, "n_cores": len(li), "eps_g4": i4["eps_g_mean"], "eps_g8": i8["eps_g_mean"],
                         "d_chi48": bp_qa.corr_rel_error(c4, c8), "eps_bp": sub_rel_error(cd[0], cd[lm], se)})
        s = {k: stats([r[k] for r in rows]) for k in ["girth", "n_cores", "eps_g4", "eps_g8", "d_chi48", "eps_bp"]}
        p3f["diamond3d"][str(n_d)] = s
        print(f"  DIAM3D N={n_d:2d} (g={g}, #c={len(li):3d}): d_chi48={s['d_chi48']['mean']:.2e} eps_BP={s['eps_bp']['mean']:.4f}±{s['eps_bp']['sem']:.4f} eps_g8={s['eps_g8']['mean']:.1e}", flush=True)

    res["blocks"]["large_N_scaling"] = p3f
    res["elapsed_s"] = time.perf_counter() - t0
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"Saved {out_path} in {res['elapsed_s']:.1f}s", flush=True)


def run_unit(out_path: str) -> None:
    rng = np.random.default_rng(42)
    out = {}
    # 1. Z2 vs full Trotter
    n, e = bp_qa.make_grid_2d(2, 3, periodic_y=False)
    J = bp_qa.sample_couplings(len(e), "gauss_matched", rng)
    _, c_full = bp_qa.evolve_exact_trotter_full(n, e, J, ta=1.5, dt=0.02)
    c_z2 = bp_qa.evolve_exact_trotter_z2(n, e, J, ta=1.5, dt=0.02)
    c_kry = bp_qa.evolve_exact_krylov_z2(n, e, J, ta=1.5, dt=0.02)
    out["z2_vs_full"] = float(np.max(np.abs(c_full - c_z2)))
    out["trotter_vs_krylov_002"] = float(np.max(np.abs(c_z2 - c_kry)))
    assert out["z2_vs_full"] < 1e-13

    # 2. Tree exactness
    nt, et = bp_qa.make_tree_example(8)
    Jt = bp_qa.sample_couplings(len(et), "bimodal", rng)
    c_ted = bp_qa.evolve_exact_trotter_z2(nt, et, Jt, ta=2.5, dt=0.05)
    tns_t = bp_qa.GraphTNS(nt, et)
    it = tns_t.evolve_trotter_bp_su(Jt, ta=2.5, dt=0.05, chi_max=16)
    li0, lc0 = bp_qa.precompute_loop_structures(nt, et, 0)
    c_tbp, _ = bp_qa.compute_zz_correlators_loop_bp(tns_t, li0, lc0, bp_max_iter=100, bp_tol=1e-12)
    c_tc1, _ = bp_qa.compute_zz_correlators_cond1_bp(tns_t, bp_max_iter=100, bp_tol=1e-12)
    out["tree_loop0_vs_ed"] = float(np.max(np.abs(c_tbp - c_ted)))
    out["tree_cond1_vs_ed"] = float(np.max(np.abs(c_tc1 - c_ted)))
    out["tree_eps_g_max"] = it["eps_g_max"]
    assert out["tree_loop0_vs_ed"] < 1e-11 and out["tree_cond1_vs_ed"] < 1e-11

    # 3. Exact loop-BP identity sum_{S<=|E|} W_S == <psi|O|psi> on C4 and K33 (chi=3)
    p_up, p_dn = np.array([1.0, 0.0]), np.array([0.0, 1.0])
    for name, (ng, eg), lm in [("C4", bp_qa.make_cycle(4), 4), ("K33", bp_qa.make_biclique(3, 3), 9)]:
        Jg = bp_qa.sample_couplings(len(eg), "gauss_matched", rng)
        tg = bp_qa.GraphTNS(ng, eg)
        tg.evolve_trotter_bp_su(Jg, ta=1.2, dt=0.1, chi_max=3)
        li, lc = bp_qa.precompute_loop_structures(ng, eg, lm)
        for lbl, ops in [("norm", None), ("P0uP1d", {0: p_up, 1: p_dn})]:
            ex = float(np.real(bp_qa.contract_tns_exact(tg, ops)))
            mo, _, _ = tg.run_bp(max_iter=200, tol=1e-13, site_ops=ops, init_msgs=tg.messages)
            lw, rat, _ = bp_qa.evaluate_loop_bp(tg, mo, ops, li, lc)
            val = math.exp(lw) * rat
            rel = abs(val - ex) / max(abs(ex), 1e-15)
            out[f"{name}_{lbl}_rel"] = rel
            assert rel < 1e-11

    # 4. K33 l_max progression vs exact TNS (chi=3, fast!)
    nk, ek = bp_qa.make_biclique(3, 3)
    Jk = bp_qa.sample_couplings(len(ek), "bimodal", rng)
    c_ked = bp_qa.evolve_exact_trotter_z2(nk, ek, Jk, ta=1.5, dt=0.05)
    tk = bp_qa.GraphTNS(nk, ek)
    tk.evolve_trotter_bp_su(Jk, ta=1.5, dt=0.05, chi_max=3)
    c_ktns = bp_qa.exact_tns_zz(tk)
    out["k33_chi3_evo_vs_ed"] = bp_qa.corr_rel_error(c_ktns, c_ked)
    li9, lc9 = bp_qa.precompute_loop_structures(nk, ek, 9)
    mk, _ = bp_qa.compute_zz_correlators_loop_bp_multi(tk, li9, lc9, [0, 4, 6, 8, 9], bp_max_iter=150, bp_tol=1e-12)
    out["k33_lmax_vs_tns"] = {str(l): bp_qa.corr_rel_error(mk[l], c_ktns) for l in [0, 4, 6, 8, 9]}
    out["k33_lmax_vs_ed"] = {str(l): bp_qa.corr_rel_error(mk[l], c_ked) for l in [0, 4, 6, 8, 9]}
    assert out["k33_lmax_vs_tns"]["9"] < 1e-11

    # 5. Elementary TFIM girth Lieb-Robinson bound check on C8 vs B2(edge)
    nc, ec = bp_qa.make_cycle(8)
    sub_e = [(0, 1), (1, 2), (2, 3), (0, 7), (7, 6)]
    remap = {6: 0, 7: 1, 0: 2, 1: 3, 2: 4, 3: 5}
    tree_e = bp_qa.canonical_edges(6, [(remap[u], remap[v]) for u, v in sub_e])
    lr = []
    for ta in [0.5, 1.0, 2.0, 4.0]:
        cc = bp_qa.evolve_exact_krylov_z2(8, ec, np.ones(8), ta=ta, dt=0.02)
        ct = bp_qa.evolve_exact_krylov_z2(6, tree_e, np.ones(5), ta=ta, dt=0.02)
        a = ta / 2.0
        bnd = 2 * 2 * 1.0 * 2 * a * math.exp((1.0 + math.e) * 4.0 * a - 2.0)
        diff = float(abs(cc[0, 1] - ct[2, 3]))
        assert diff <= bnd
        lr.append({"ta": ta, "diff": diff, "bound": bnd})
    out["c8_lr_check"] = lr

    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["1", "2", "3", "unit"], required=True)
    args = ap.parse_args()
    if args.part == "1":
        run_part1(".tmp/PC-002932/p1_results.json")
    elif args.part == "2":
        run_part2(".tmp/PC-002932/p2_results.json")
    elif args.part == "3":
        run_part3(".tmp/PC-002932/p3_results.json")
    else:
        run_unit(".tmp/PC-002932/unit_results.json")

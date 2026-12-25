"""Standalone P2B (bicliques vs regular g=4) + P2C (N=14,18,20 g=6 vs g=4)."""
import json
import math
import os
import sys
import time
from typing import Dict, List

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bp_qa
from run_all_pc002932 import stats, sub_rel_error, pick_pairs, count_cycles_len


def make_bipartite_d_reg(m: int, d: int) -> tuple:
    """Bipartite d-regular graph on N=2m vertices (guaranteed exact girth 4 for d>=2)."""
    edges = []
    for i in range(m):
        for off in range(d):
            edges.append((i, m + (i + off) % m))
    return 2 * m, bp_qa.canonical_edges(2 * m, edges)


def run_p2bc(out_path: str) -> None:
    t0 = time.perf_counter()
    res: Dict = {"blocks": {}}

    print("=== P2B: Bicliques K_{m,m} vs BIP12_d4/RRG12_d3 (g=4) ===", flush=True)
    # Note: make_d_regular_random(12, 4, exact_girth=4) is rare in pairing model;
    # use exact bipartite 4-regular on 12 vertices (g=4, z=4, #C4 much lower than K66!)
    # PLUS cube2x2x3? Check #C4 of make_bipartite_d_reg(6, 4) and 3-cube / prism!
    bip12_4 = make_bipartite_d_reg(6, 4)
    bip12_3 = make_bipartite_d_reg(6, 3)  # N=12, z=3, g=4, #C4=?
    # Also try make_d_regular_random(14, 4, exact_girth=4) or (16, 4, exact_girth=4) for non-biclique comparison
    rrg16_d4 = bp_qa.make_d_regular_random(16, 4, np.random.default_rng(904), exact_girth=4, max_tries=20000)
    rrg12_d3 = bp_qa.make_d_regular_random(12, 3, np.random.default_rng(903), exact_girth=4)
    bic_configs = [
        ("K33", bp_qa.make_biclique(3, 3), 4, True, 8),
        ("K44", bp_qa.make_biclique(4, 4), 4, True, 8),
        ("K55", bp_qa.make_biclique(5, 5), 4, False, 6),
        ("K66", bp_qa.make_biclique(6, 6), 3, False, 5),
        ("BIP12_d4_g4", bip12_4, 4, False, 6),
        ("RRG16_d4_g4", rrg16_d4, 4, False, 6),
        ("RRG12_d3_g4", rrg12_d3, 4, False, 6),
    ]
    p2b = {}
    for name, (n, edges), chi, do_ex, n_inst in bic_configs:
        c4 = count_cycles_len(n, edges, 4)
        g = int(bp_qa.graph_girth(n, edges))
        deg = len(bp_qa.build_adj(n, edges)[0])
        print(f"  [setup] {name:11s}: N={n:2d}, |E|={len(edges):2d}, z={deg}, g={g}, #C4={c4}", flush=True)
        p2b[name] = {"n": n, "edges_count": len(edges), "deg": deg, "girth": g, "n_4cycles": c4, "chi": chi, "data": {}}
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
                    row = {"eps_c1": bp_qa.corr_rel_error(c_c1, c_ed), "eps_g": info["eps_g_mean"], "a0_norm": float(np.linalg.norm(tns.tensors[0])), "d1": d1}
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
                        row["d2"] = d2
                    rows.append(row)
                keys = ["eps_c1", "eps_l0", "eps_l4", "overpol_l0", "eps_g", "a0_norm"] + (["eps_evo"] if do_ex else [])
                s = {k: stats([r[k] for r in rows if k in r]) for k in keys}
                s["l0_sat_frac"] = float(np.mean([r["l0_sat"] for r in rows if "l0_sat" in r]))
                s["raw"] = rows
                p2b[name]["data"][ens][str(ta)] = s
                ev = f" evo={s['eps_evo']['mean']:.3f}" if do_ex else ""
                print(f"  {name:11s} (z={deg},#C4={c4:3d}) {ens:13s} ta={ta:3.1f}: C1={s['eps_c1']['mean']:.4f}±{s['eps_c1']['sem']:.4f} l0={s['eps_l0']['mean']:.4f} l4={s['eps_l4']['mean']:.4f}{ev} q2r={s['overpol_l0']['mean']:.2f} sat={s['l0_sat_frac']:.2f}", flush=True)
        res["blocks"]["bicliques_vs_rrg"] = p2b
        with open(out_path, "w") as f:
            json.dump(res, f, indent=2)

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


if __name__ == "__main__":
    run_p2bc(".tmp/PC-002932/p2bc_results.json")

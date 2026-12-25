"""
Fast standalone verification script for PC-002932 (1 core, single-threaded BLAS, ~20-30s).
Verifies:
  1. Exact Z2-symmetric ED vs full 2^N ED (N=6).
  2. Exactness of BP-SU + BP_obs(l_max=0) and cond1_bp on an 8-site binary tree.
  3. Exact loop-BP identity sum_{S<=|E|} W_S == <psi|O|psi> on C_4 and K_{3,3} (chi=3).
  4. Elementary TFIM girth Lieb-Robinson bound on C_8 vs B_2({0,1}) tree.
  5. Second-order Trotter O(dt^2) scaling vs Krylov expm_multiply on K_{4,4}.
  6. Spot-check of K_{6,6} spurious Z2-breaking BP fixed point at ta=4.0 vs ta=1.0.
  7. Consistency checks across archived JSON data (p1, p2a, p2bc, p3, unit).
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bp_qa


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(42)
    print("=== PC-002932 Verification Script ===", flush=True)

    # 1. Z2 vs full Trotter
    n, e = bp_qa.make_grid_2d(2, 3, periodic_y=False)
    J = bp_qa.sample_couplings(len(e), "gauss_matched", rng)
    _, c_full = bp_qa.evolve_exact_trotter_full(n, e, J, ta=1.5, dt=0.02)
    c_z2 = bp_qa.evolve_exact_trotter_z2(n, e, J, ta=1.5, dt=0.02)
    err_z2 = float(np.max(np.abs(c_full - c_z2)))
    print(f"[1] Z2 vs full Trotter (N=6): {err_z2:.2e}")
    assert err_z2 < 1e-13

    # 2. Tree exactness
    nt, et = bp_qa.make_tree_example(8)
    Jt = bp_qa.sample_couplings(len(et), "bimodal", rng)
    c_ted = bp_qa.evolve_exact_trotter_z2(nt, et, Jt, ta=2.5, dt=0.05)
    tns_t = bp_qa.GraphTNS(nt, et)
    it = tns_t.evolve_trotter_bp_su(Jt, ta=2.5, dt=0.05, chi_max=16)
    li0, lc0 = bp_qa.precompute_loop_structures(nt, et, 0)
    c_tbp, _ = bp_qa.compute_zz_correlators_loop_bp(tns_t, li0, lc0, bp_max_iter=100, bp_tol=1e-12)
    c_tc1, _ = bp_qa.compute_zz_correlators_cond1_bp(tns_t, bp_max_iter=100, bp_tol=1e-12)
    et1 = float(np.max(np.abs(c_tbp - c_ted)))
    et2 = float(np.max(np.abs(c_tc1 - c_ted)))
    print(f"[2] Tree (N=8) exactness: loop0={et1:.2e}, cond1={et2:.2e}, eps_g_max={it['eps_g_max']:.2e}")
    assert et1 < 1e-11 and et2 < 1e-11

    # 3. Exact loop-BP identity on C4 and K33 (chi=3)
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
            print(f"[3] {name} ({lbl}, l_max={lm}): rel={rel:.2e}")
            assert rel < 1e-11

    # 4. Graph girths & exact 4-cycle counts
    g_checks = [
        ("K33", bp_qa.make_biclique(3, 3), 4, 9),
        ("K44", bp_qa.make_biclique(4, 4), 4, 36),
        ("K55", bp_qa.make_biclique(5, 5), 4, 100),
        ("K66", bp_qa.make_biclique(6, 6), 4, 225),
        ("Heawood", bp_qa.make_heawood(), 6, 0),
        ("GP(8,3)", bp_qa.make_generalized_petersen(8, 3), 6, 0),
        ("Pappus", bp_qa.make_pappus(), 6, 0),
        ("Desargues", bp_qa.make_desargues(), 6, 0),
        ("diam16", bp_qa.make_diamond_cell(16), 4, None),
        ("diam64", bp_qa.make_diamond_cell(64), 6, None),
    ]
    for gname, (gn, ge), exp_g, exp_c4 in g_checks:
        gg = int(bp_qa.graph_girth(gn, ge))
        assert gg == exp_g, f"{gname}: got g={gg}, expected {exp_g}"
        if exp_c4 is not None:
            info, _ = bp_qa.precompute_loop_structures(gn, ge, 4)
            nc4 = sum(1 for kind, ce, *_ in info if kind == "cycle" and len(ce) == 4)
            assert nc4 == exp_c4, f"{gname}: got #C4={nc4}, expected {exp_c4}"
    print("[4] All named graph girths & #C4 counts verified.")

    # 5. Elementary TFIM girth Lieb-Robinson bound on C8 vs B2({0,1})
    _, ec = bp_qa.make_cycle(8)
    sub_e = [(0, 1), (1, 2), (2, 3), (0, 7), (7, 6)]
    remap = {6: 0, 7: 1, 0: 2, 1: 3, 2: 4, 3: 5}
    tree_e = bp_qa.canonical_edges(6, [(remap[u], remap[v]) for u, v in sub_e])
    for ta in [0.5, 1.0, 2.0, 4.0]:
        cc = bp_qa.evolve_exact_krylov_z2(8, ec, np.ones(8), ta=ta, dt=0.02)
        ct = bp_qa.evolve_exact_krylov_z2(6, tree_e, np.ones(5), ta=ta, dt=0.02)
        a = ta / 2.0
        bnd = 2 * 2 * 1.0 * 2 * a * math.exp((1.0 + math.e) * 4.0 * a - 2.0)
        diff = float(abs(cc[0, 1] - ct[2, 3]))
        assert diff <= bnd
    print("[5] Elementary TFIM girth LR bound verified on C8 vs B2({0,1}) for ta=0.5..4.0.")

    # 6. Trotter O(dt^2) check on K44
    nk4, ek4 = bp_qa.make_biclique(4, 4)
    Jk4 = bp_qa.sample_couplings(len(ek4), "bimodal", np.random.default_rng(81016))
    ckry = bp_qa.evolve_exact_krylov_z2(nk4, ek4, Jk4, ta=6.0, dt=0.01)
    c02 = bp_qa.evolve_exact_trotter_z2(nk4, ek4, Jk4, ta=6.0, dt=0.2)
    c10 = bp_qa.evolve_exact_trotter_z2(nk4, ek4, Jk4, ta=6.0, dt=0.1)
    e02 = bp_qa.corr_rel_error(c02, ckry)
    e10 = bp_qa.corr_rel_error(c10, ckry)
    print(f"[6] K44 Trotter O(dt^2): dt=0.2 -> {e02:.3e}, dt=0.1 -> {e10:.3e}, ratio={e02/e10:.3f}")
    assert 3.8 < e02 / e10 < 4.2

    # 7. Spot-check K66 spurious Z2-breaking BP fixed point (seed 100, ta=1.0 vs ta=4.0)
    nk6, ek6 = bp_qa.make_biclique(6, 6)
    Jk6 = bp_qa.sample_couplings(len(ek6), "bimodal", np.random.default_rng(100))
    for ta in [1.0, 4.0]:
        tk = bp_qa.GraphTNS(nk6, ek6)
        tk.evolve_trotter_bp_su(Jk6, ta=ta, dt=0.05, chi_max=3, bp_iter_per_step=10)
        m0, _, _ = tk.run_bp(max_iter=80, tol=1e-8, site_ops={0: p_up})
        muu, _, _ = tk.run_bp(max_iter=80, tol=1e-8, site_ops={0: p_up, 1: p_up}, init_msgs=m0)
        mud, _, _ = tk.run_bp(max_iter=80, tol=1e-8, site_ops={0: p_up, 1: p_dn}, init_msgs=m0)
        li0k, lc0k = bp_qa.precompute_loop_structures(nk6, ek6, 0)
        luu, _ = bp_qa.evaluate_loop_bp_multi(tk, muu, {0: p_up, 1: p_up}, li0k, lc0k, [0])
        lud, _ = bp_qa.evaluate_loop_bp_multi(tk, mud, {0: p_up, 1: p_dn}, li0k, lc0k, [0])
        dl = luu - lud
        print(f"[7] K66 seed=100 ta={ta:.1f}: log(Z_uu/Z_ud) = {dl:+.4f}, tanh(dl/2) = {math.tanh(0.5*dl):+.4f}")
        if ta == 1.0:
            assert abs(dl) < 0.5
        else:
            assert dl > 20.0

    # 8. Archived JSON consistency checks
    with open(os.path.join(HERE, "p1_results.json")) as f:
        p1 = json.load(f)
    with open(os.path.join(HERE, "p2a_parsed.json")) as f:
        p2a = json.load(f)
    with open(os.path.join(HERE, "p2bc_results.json")) as f:
        p2bc = json.load(f)
    with open(os.path.join(HERE, "p3_results.json")) as f:
        p3 = json.load(f)
    # Key checks
    assert p1["blocks"]["cyl3x4"]["data"]["bimodal"]["4.0"]["eps_c1"]["mean"] > p1["blocks"]["cyl3x4"]["data"]["unif_128"]["4.0"]["eps_c1"]["mean"] * 3.0
    assert p2a["bimodal"]["6"]["2.0"]["eps_edge_mean"] < p2a["bimodal"]["3"]["2.0"]["eps_edge_mean"] / 50.0
    assert p2bc["blocks"]["bicliques_vs_rrg"]["K66"]["data"]["bimodal"]["5.0"]["l0_sat_frac"] == 1.0
    assert abs(p3["blocks"]["chi_conv"]["rrg16_g4"]["4.0"]["bimodal"]["16"]["eps_c1"]["mean"] - p3["blocks"]["chi_conv"]["rrg16_g4"]["4.0"]["bimodal"]["8"]["eps_c1"]["mean"]) < 1e-3
    print(f"[8] Archived JSON assertions passed. Elapsed: {time.perf_counter()-t0:.2f}s")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()

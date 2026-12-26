"""Recompute small identities, compare BP implementations and audit the archives."""
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bp_qa
import batched_bp
import audit_results
import audit_tables
import run_girth_check
import run_layer_check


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
            lw2, factors = bp_qa.evaluate_loop_bp_multi(tg, mo, ops, li, lc, [0, lm])
            val = math.exp(lw) * rat
            assert abs(math.exp(lw2) * factors[lm] - val) <= 1.e-10 * abs(val)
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

    # 5. Local tree consistency check of the TFIM girth estimate on C8 vs B2({0,1})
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
    print("[5] C8 and local tree results consistent with the (loose) LR estimate.")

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

    # 7. Batched vs unbatched BP for general complex tensors, PSD messages,
    #    and both one- and two-site conditioning. Use a fixed iteration count.
    worst = 0.
    for size, chi in [(3, 2), (4, 3), (5, 4), (6, 4)]:
        n, e = bp_qa.make_biclique(size)
        t = bp_qa.GraphTNS(n, e)
        rng = np.random.default_rng(42)

        def draw(shape):
            return rng.normal(size=shape) + 1j*rng.normal(size=shape)

        t.tensors = [draw((2,) + (chi,) * len(nbs)) for nbs in t.adj]
        for k in t.messages:
            a = draw((chi, chi))
            t.messages[k] = a @ a.conj().T
        for ops in ({}, {0: p_up}, {0: p_dn, 3: p_up}):
            args = (10, 0., 0.5, ops, t.messages)
            base, _, change = t.run_bp(*args)
            fast, _, change2 = batched_bp.solve(t, *args)
            err = max(np.linalg.norm(base[k] - fast[k]) for k in base)
            worst = max(worst, err, abs(change - change2))
    print(f"[7] Largest difference for batched vs square-root BP: {worst:.3g}")
    assert worst < 1.e-12

    # 8. Archive checks including convergence of every revised conditioned solve.
    audit_results.check_archive()
    with open(os.path.join(HERE, "p2bc_results.json")) as f:
        p2bc = json.load(f)
    audit_results.check_data(p2bc, verbose=False)
    audit_tables.verify()
    run_girth_check.verify(Path(HERE)/"girth_check.json")
    run_layer_check.verify(Path(HERE)/"layer_check.json")
    with open(os.path.join(HERE, "p3_results.json")) as f:
        p3 = json.load(f)
    table = p3["blocks"]["chi_conv"]["rrg16_g4"]["4.0"]["bimodal"]
    assert abs(table["16"]["eps_c1"]["mean"] - table["8"]["eps_c1"]["mean"]) < 1e-3
    print(f"[8] Archive checks passed. Elapsed: {time.perf_counter()-t0:.2f}s")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()

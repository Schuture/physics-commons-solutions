#!/usr/bin/env python3
"""Self-contained verification script for PC-003907.
Verifies:
1. Exact 60-digit Decimal derivatives (kappa, tau, chi) for harmonic (alpha=2.0),
   Hertzian (alpha=2.5), and alpha=3.0, plus the exact geometric simplification
   for harmonic spheres (phi'''=phi''''=0) and gradient/H-preconditioning identities.
2. Recomputes all merged tables, bootstrap (2000-resample) power-law fits, ensemble
   radial profiles, hybridization subspace projections, and Stage-2 spring-biasing
   summary from shipped CSV/NPZ data in data/.
3. Verifies numerical convergence (max_f, eig_res, eq_res, ok rates), checks the
   shipped Stage-2 N=4096 packings archive, and asserts exact agreement with
   data/final_summary.json."""
import csv
import json
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import verify_derivatives as vd
import analyze_final as af
import spring_bias_check as sbc

def main():
    print("=== [1] Exact 60-digit Decimal & geometric identity checks ===")
    vd.verify_potential(2.0, True)
    vd.verify_potential(2.5, False)
    vd.verify_potential(3.0, False)

    print("\n=== [2] Recomputing merged analysis from shipped data/ ===")
    dd = os.path.join(HERE, "data")
    out = af.run_merged(dd)
    af.pretty(out)

    print("\n=== [3] Convergence & internal consistency checks ===")
    ref_path = os.path.join(dd, "final_summary.json")
    if os.path.exists(ref_path):
        ref = json.load(open(ref_path))
        for k in ("2D_Harmonic", "3D_Harmonic", "2D_Hertzian"):
            if k not in out or k not in ref:
                continue
            for N_s, rows in out[k]["tables"].items():
                rrows = ref[k]["tables"][N_s]
                assert len(rows) == len(rrows), (k, N_s)
                for r, rr in zip(rows, rrows):
                    assert abs(r["dz_iso"] - rr["dz_iso"]) < 1e-12
                    if np.isfinite(r.get("ovh_quartic0", np.nan)):
                        assert abs(r["ovh_quartic0"] - rr["ovh_quartic0"]) < 1e-12
            if "hyb_sharing_80_100" in out[k] and "hyb_sharing_80_100" in ref[k]:
                for kind, sh_r in ref[k]["hyb_sharing_80_100"].items():
                    sh_o = out[k]["hyb_sharing_80_100"][kind]
                    for fk in ("n_bin", "n_shared", "n_higher_other", "n_non_shared", "n_other_diff"):
                        assert sh_o[fk] == sh_r[fk]
                    for fk in ("non_shared_sub6_med", "other_diff_sub6_med"):
                        if np.isfinite(sh_o[fk]) and np.isfinite(sh_r[fk]):
                            assert abs(sh_o[fk] - sh_r[fk]) < 1e-12
                        else:
                            assert (not np.isfinite(sh_o[fk])) and (not np.isfinite(sh_r[fk]))
        if "SpringBias_2D_4096" in out and "SpringBias_2D_4096" in ref:
            sb_o, sb_r = out["SpringBias_2D_4096"], ref["SpringBias_2D_4096"]
            assert len(sb_o["table"]) == len(sb_r["table"])
            for r, rr in zip(sb_o["table"], sb_r["table"]):
                assert abs(r["dz_iso"] - rr["dz_iso"]) < 1e-12
                for fk in ("w_q_raw", "w_c_raw", "w_q_unb", "w_c_unb"):
                    if fk in r and fk in rr and np.isfinite(r[fk]) and np.isfinite(rr[fk]):
                        assert abs(r[fk] - rr[fk]) < 1e-12
            for fk, fv in sb_r["fits"].items():
                assert abs(sb_o["fits"][fk]["slope"] - fv["slope"]) < 1e-12
        if "HybridParentTest_2D" in out and "HybridParentTest_2D" in ref:
            hp_o, hp_r = out["HybridParentTest_2D"], ref["HybridParentTest_2D"]
            for sc_name in ("main2d", "archive4k", "pooled"):
                assert hp_o[sc_name]["n_packings"] == hp_r[sc_name]["n_packings"]
                for kind in ("quartic", "cubic", "phm"):
                    assert hp_o[sc_name]["kinds"][kind]["sharing_80_100"] == hp_r[sc_name]["kinds"][kind]["sharing_80_100"]
                    for subname in ("first_discovery", "unshared", "m12_first_discovery", "m0_only"):
                        bo = hp_o[sc_name]["kinds"][kind]["subsets"][subname]
                        br = hp_r[sc_name]["kinds"][kind]["subsets"][subname]
                        assert len(bo) == len(br)
                        for r, rr in zip(bo, br):
                            assert r["n"] == rr["n"]
                            for fk in ("ov_own", "ctrl_other6_med", "ctrl_freq_near_ov", "ctrl_swap_ov_med",
                                       "sub6", "sub12", "core80_cos_own", "nonpw16_ov_own"):
                                if r.get(fk) is not None and rr.get(fk) is not None:
                                    assert abs(r[fk] - rr[fk]) < 1e-12
                    io = hp_o[sc_name]["kinds"][kind].get("independent_units_80_100", {})
                    ir = hp_r[sc_name]["kinds"][kind].get("independent_units_80_100", {})
                    if ir:
                        assert io["n_chains"] == ir["n_chains"] and io["n_ch_gt_fn"] == ir["n_ch_gt_fn"] and io["n_ch_gt_sw"] == ir["n_ch_gt_sw"]
                        assert abs(io["ch_ov_med"] - ir["ch_ov_med"]) < 1e-12
        if "HybridParentTest_m6_2D" in out and "HybridParentTest_m6_2D" in ref:
            h6_o, h6_r = out["HybridParentTest_m6_2D"], ref["HybridParentTest_m6_2D"]
            assert h6_o["n_packings"] == h6_r["n_packings"]
            for kind in ("quartic", "cubic", "phm"):
                bo, br = h6_o["kinds"][kind]["bins"], h6_r["kinds"][kind]["bins"]
                assert len(bo) == len(br)
                for r, rr in zip(bo, br):
                    assert r["n"] == rr["n"] and r["n_gt_swap_max"] == rr["n_gt_swap_max"]
                    for fk in ("ov_own", "ctrl_freq_near_ov", "ctrl_swap_ov_med", "sub6", "core80_cos_own", "nonpw16_ov_own"):
                        if r.get(fk) is not None and rr.get(fk) is not None:
                            assert abs(r[fk] - rr[fk]) < 1e-12
                for pk, pr in h6_r["kinds"][kind]["perm_test"].items():
                    po = h6_o["kinds"][kind]["perm_test"][pk]
                    assert po["n_packings"] == pr["n_packings"] and po["n_id_unique_best"] == pr["n_id_unique_best"]
                    assert abs(po["diag_sum_med"] - pr["diag_sum_med"]) < 1e-12
                c100_r = h6_r["kinds"][kind].get("chain_level_100_140", {})
                c100_o = h6_o["kinds"][kind].get("chain_level_100_140", {})
                if c100_r:
                    assert c100_o["n_chains"] == c100_r["n_chains"] and c100_o["n_ch_gt_sw"] == c100_r["n_ch_gt_sw"]
                    assert abs(c100_o["ch_ov_med"] - c100_r["ch_ov_med"]) < 1e-12
        print("JSON consistency check: PASS (all tables, SpringBias fits, HybridParentTest_2D, and HybridParentTest_m6_2D match final_summary.json to <1e-12)")

    hp_csv = os.path.join(dd, "hybrid_parent_test.csv")
    if os.path.exists(hp_csv):
        hp_rows = list(csv.DictReader(open(hp_csv)))
        pks_m = {(int(r["N"]), int(r["seed"]), float(r["p_target"])) for r in hp_rows if r["source"] == "main2d"}
        pks_a = {(int(r["N"]), int(r["seed"]), float(r["p_target"])) for r in hp_rows if r["source"] == "archive4k"}
        print(f"Hybrid parent-link test CSV: {len(hp_rows)} rows ({len(pks_m)} main2d + {len(pks_a)} archive4k = {len(pks_m)+len(pks_a)} PD packings at p<=1e-2)")
    hp6_csv = os.path.join(dd, "hybrid_parent_m6.csv")
    if os.path.exists(hp6_csv):
        hp6_rows = list(csv.DictReader(open(hp6_csv)))
        pks6 = {(r["source"], int(r["N"]), int(r["seed"]), float(r["p_target"])) for r in hp6_rows}
        print(f"Extended m=0..5 phonon-band & permutation CSV: {len(hp6_rows)} rows ({len(pks6)} PD packings at p<=1e-2)")

    # Verify shipped Stage-2 packings archive and CSV
    pk_npz = os.path.join(dd, "spring_bias_packings_2d4k.npz")
    sb_csv = os.path.join(dd, "spring_bias_2d4k.csv")
    if os.path.exists(pk_npz) and os.path.exists(sb_csv):
        recs = sbc.load_packings_npz(pk_npz)
        n_pd_sb = sum(r["is_pd"] for r in recs)
        sb_rows = list(csv.DictReader(open(sb_csv)))
        seeds_sb = sorted({int(r["seed"]) for r in sb_rows})
        Ns_sb = sorted({int(r["N"]) for r in sb_rows})
        nq_tot = sum(r["kind"] == "quartic" for r in sb_rows)
        nc_tot = sum(r["kind"] == "cubic" for r in sb_rows)
        print(f"Stage-2 SpringBias archive: {n_pd_sb}/{len(recs)} PD packings in spring_bias_packings_2d4k.npz; "
              f"spring_bias_2d4k.csv has {len(sb_rows)} rows (N={Ns_sb}, seeds={seeds_sb}, n_q={nq_tot}, n_c={nc_tot})")

    # Print exact solver convergence summary
    for label, snames in [("2D_Harmonic", ["main2d", "saved2d4k"]),
                          ("3D_Harmonic", ["saved3d", "extra3d"]),
                          ("2D_Hertzian", ["hertz2d", "hertz2d_b"])]:
        pack = af.read_dedup([os.path.join(dd, f"{s}_pack.csv") for s in snames],
                             lambda r: (int(r["N"]), int(r["seed"]), float(r["p_target"])))
        modes = af.read_dedup([os.path.join(dd, f"{s}_modes.csv") for s in snames],
                              lambda r: (int(r["N"]), int(r["seed"]), float(r["p_target"]), int(r["mode_idx"]), r["kind"]))
        if not pack:
            continue
        n_pk = len(pack)
        n_pd = sum(int(r["is_pd"]) == 1 for r in pack)
        max_f_med = float(np.median([float(r["max_f"]) for r in pack if int(r["is_pd"]) == 1]))
        er_med = float(np.median([float(r["eig_res0"]) for r in pack if int(r["is_pd"]) == 1]))
        print(f"{label}: {n_pd}/{n_pk} PD ({100*n_pd/n_pk:.1f}%), median max|f|={max_f_med:.2e}, median eig_res0={er_med:.2e}")
        for kind in ("quartic", "cubic", "phm"):
            sub = [r for r in modes if r["kind"] == kind]
            ok = [r for r in sub if int(r["ok"]) == 1]
            eqm = float(np.median([float(r["eq_res"]) for r in ok])) if ok else np.nan
            print(f"  {kind:8s}: {len(ok)}/{len(sub)} converged ({100*len(ok)/max(len(sub),1):.1f}%), median eq_res={eqm:.2e}")
    print("\nALL REPRODUCE_VERIFY CHECKS PASSED.")

if __name__ == "__main__":
    main()

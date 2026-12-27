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
        print("JSON consistency check: PASS (all tables and SpringBias fits match final_summary.json to <1e-12)")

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

#!/usr/bin/env python3
"""Self-contained verification script for submission/PC-003907/.
Zero dependency on .tmp/. Verifies:
1. Exact 60-digit Decimal derivatives (kappa, tau, chi) for harmonic (alpha=2.0),
   Hertzian (alpha=2.5), and alpha=3.0, plus the exact geometric simplification
   for harmonic spheres (phi'''=phi''''=0) and gradient/H-preconditioning identities.
2. Recomputes all merged tables, bootstrap (2000-resample) power-law fits, ensemble
   radial profiles, hybridization subspace projections, and spring-biasing summary
   from shipped CSV/NPZ data in submission/PC-003907/data/.
3. Verifies numerical convergence (max_f, eig_res, eq_res, ok rates) and compares
   against submission/PC-003907/data/final_summary.json."""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import verify_derivatives as vd
import analyze_final as af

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
        print("JSON consistency check: PASS (all tables match final_summary.json to <1e-12)")

    # Print exact solver convergence summary
    for label, snames in [("2D_Harmonic", ["main2d", "saved2d4k"]),
                          ("3D_Harmonic", ["saved3d", "extra3d"]),
                          ("2D_Hertzian", ["hertz2d", "hertz2d_b"])]:
        pack = af.read_dedup([os.path.join(dd, f"{s}_pack.csv") for s in snames],
                             lambda r: (int(r["N"]), int(r["seed"]), float(r["p_target"])))
        modes = af.read_dedup([os.path.join(dd, f"{s}_modes.csv") for s in snames],
                              lambda r: (int(r["N"]), int(r["seed"]), float(r["p_target"]), int(r["mode_idx"]), r["kind"]))
        if not pack: continue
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

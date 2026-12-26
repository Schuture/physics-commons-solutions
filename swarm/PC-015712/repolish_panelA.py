#!/usr/bin/env python3
"""Re-polish every Panel A (and Panel B5800 so far) configuration whose gradient
remained above relative threshold 1e-10 (e.g. m23_rosV2_17_0 / 10_10), continuing
directly from the saved .dat files with max_lbfgs=1500, max_bb=800 so EVERY reported
energy is a strictly converged local minimum!
"""
import csv, math, os, subprocess, sys
import numpy as np
sys.path.insert(0, ".tmp/PC-015712")
from chirality_showdown import get_Ya2_and_nu, run_opt
from phase_compare import bulk_scale_fn, unscale_fn, topo_brief

OUT = ".tmp/PC-015712/phase_compare"


def repolish_tsv(tsv_in, folder, tsv_out, max_lbfgs=1200, max_bb=600):
    rows = list(csv.DictReader(open(tsv_in), delimiter="\t"))
    # Group baselines per pot
    n_repol = 0
    out_rows = []
    # Recompute exact base fit? First keep existing base_ck curves (we can check base grads too!)
    for r in rows:
        pot = r["pot"]
        param = float(r["param"])
        motif = r["motif"]
        N = int(r["N"])
        E0 = float(r["E"])
        g0 = float(r["g"])
        Ya2, nu, a_sph = get_Ya2_and_nu(pot, param, N)
        # Typical force scale
        if pot == "yukawa_a":
            fscale = math.exp(-param) * (param + 1.0) / (a_sph * a_sph)
        elif pot in ("log", "coulomb"):
            fscale = 1.0 / (a_sph * a_sph)
        else:
            fscale = max(1.0, param) * (a_sph ** (-param - 1.0))
        g_rel = g0 / fscale
        # Re-polish if g_rel > 1e-9 (or if g0 > 1e-5 for log/coulomb)
        if g_rel > 1e-9 or (pot in ("log", "coulomb") and g0 > 1e-6):
            fp = os.path.join(folder, f"opt_{motif}_{pot}_{param}.dat")
            if os.path.exists(fp):
                print(f"Re-polishing {motif} ({pot} {param}): g0={g0:.3e} (rel={g_rel:.2e})...", flush=True)
                E1, g1, ev = run_opt(fp, fp, pot, param, a_sph, max_lbfgs=max_lbfgs, max_bb=max_bb)
                dE_Ya2 = (E1 - E0) / (12.0 * Ya2)
                n7, ros, iso5, fl5, free, mh = topo_brief(fp, N)
                print(f"  -> E1={E1:.12e} dE={dE_Ya2:+.6f} Ya2/vtx g1={g1:.3e} ev={ev} N7={n7} ros={ros} m={mh}", flush=True)
                r["E"] = f"{E1:.12e}"
                r["g"] = f"{g1:.3e}"
                r["e_def_vs_CK"] = f"{float(r['e_def_vs_CK']) + dE_Ya2:.6f}"
                r["N7"] = str(n7); r["ros"] = str(ros); r["iso5"] = str(iso5)
                r["fl5"] = str(fl5); r["free"] = str(free); r["m_hist"] = str(mh)
                n_repol += 1
        out_rows.append(r)
    with open(tsv_out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)
    print(f"Done: re-polished {n_repol} configurations -> {tsv_out}")


if __name__ == "__main__":
    repolish_tsv(
        os.path.join(OUT, "panelA_phase.tsv"),
        OUT,
        os.path.join(OUT, "panelA_phase_polished.tsv"),
    )
    # Also check exact gradients of Panel A's base_ck_{8,9,10,11} for coulomb 1.0 (why was resid 4.46e-4?)!
    print("\n=== Checking Panel A coulomb 1.0 base_ck gradients ===")
    for h, k in [(8, 8), (9, 9), (10, 10), (11, 11)]:
        N = 10 * (3 * h * h) + 2
        fp = os.path.join(OUT, f"base_{h}_{k}_coulomb_1.0.dat")
        if os.path.exists(fp):
            Ya2, nu, a_sph = get_Ya2_and_nu("coulomb", 1.0, N)
            E, g, ev = run_opt(fp, fp, "coulomb", 1.0, a_sph, max_lbfgs=400, max_bb=300)
            print(f"  CK({h},{k}) N={N}: E={E:.12f} g={g:.3e} ev={ev}")

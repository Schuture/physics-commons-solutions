#!/usr/bin/env python3
"""Polish the 5 unconverged PANEL_B9900 rows (g_rel > 5e-4) and regenerate exact table."""
import csv, math, os, sys
sys.path.insert(0, ".tmp/PC-015712")
from chirality_showdown import get_Ya2_and_nu, run_opt
from phase_compare import topo_brief

OUT = ".tmp/PC-015712/phase_compare_B9900"
targets = [
    ("coulomb", 1.0, "rosV2_18_18_a30"),
    ("riesz", 3.0, "rosV2_18_18_a30"),
    ("riesz", 12.0, "rosV2_18_18_a30"),
    ("riesz", 12.0, "rosV2_23_13_a21"),
    ("riesz", 12.0, "CCD9912_m5_2ring"),
]
for pot, param, tag in targets:
    tsv = os.path.join(OUT, f"panelB9900_{pot}_{param}.tsv")
    rows = list(csv.DictReader(open(tsv), delimiter="\t"))
    for r in rows:
        if r["motif"] == tag:
            N = int(r["N"]); E0 = float(r["E"])
            Ya2, nu, a_sph = get_Ya2_and_nu(pot, param, N)
            fp = os.path.join(OUT, f"opt_{tag}_{pot}_{param}.dat")
            print(f"Polish {tag} ({pot} {param}): g0={float(r['g']):.2e}...", flush=True)
            E1, g1, ev = run_opt(fp, fp, pot, param, a_sph, max_lbfgs=450, max_bb=180)
            dE = (E1 - E0) / (12.0 * Ya2)
            n7, ros, iso5, fl5, free, mh = topo_brief(fp, N)
            print(f"  -> E1={E1:.12e} dE={dE:+.5f} Ya2/vtx g1={g1:.2e} ev={ev} N7={n7} ros={ros} m={mh}", flush=True)
            r["E"] = f"{E1:.12e}"; r["g"] = f"{g1:.3e}"
            r["e_def_vs_CK"] = f"{float(r['e_def_vs_CK']) + dE:.6f}"
            r["N7"], r["ros"], r["iso5"], r["fl5"], r["free"], r["m_hist"] = str(n7), str(ros), str(iso5), str(fl5), str(free), str(mh)
    with open(tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)
print("Done polishing 5 B9900 rows.")

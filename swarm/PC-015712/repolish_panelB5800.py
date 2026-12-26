#!/usr/bin/env python3
"""Re-polish unconverged PANEL_B5800 rows (g_rel > 1e-6) from saved .dat files."""
import csv, math, os, sys
sys.path.insert(0, ".tmp/PC-015712")
from chirality_showdown import get_Ya2_and_nu, run_opt
from phase_compare import topo_brief

OUT = ".tmp/PC-015712/phase_compare_B"


def fscale(pot, param, N):
    a_sph = math.sqrt(8.0 * math.pi / (math.sqrt(3.0) * N))
    if pot == "yukawa_a":
        return math.exp(-param) * (param + 1.0) / (a_sph * a_sph)
    if pot in ("log", "coulomb"):
        return 1.0 / (a_sph * a_sph)
    return max(1.0, param) * (a_sph ** (-param - 1.0))


def main():
    tsv_in = os.path.join(OUT, "panelB5800.tsv")
    tsv_out = os.path.join(OUT, "panelB5800_polished.tsv")
    rows = list(csv.DictReader(open(tsv_in), delimiter="\t"))
    out_rows = []
    n_rep = 0
    for r in rows:
        pot, param, motif, N = r["pot"], float(r["param"]), r["motif"], int(r["N"])
        E0, g0 = float(r["E"]), float(r["g"])
        gr = g0 / fscale(pot, param, N)
        if gr > 1e-6 or (pot in ("log", "coulomb") and g0 > 1e-4):
            fp = os.path.join(OUT, f"opt_{motif}_{pot}_{param}.dat")
            if os.path.exists(fp):
                Ya2, nu, a_sph = get_Ya2_and_nu(pot, param, N)
                print(f"Re-polish {motif} ({pot} {param}): g0={g0:.2e} rel={gr:.2e}", flush=True)
                E1, g1, ev = run_opt(fp, fp, pot, param, a_sph, max_lbfgs=900, max_bb=400)
                dE = (E1 - E0) / (12.0 * Ya2)
                n7, ros, iso5, fl5, free, mh = topo_brief(fp, N)
                print(f"  -> dE={dE:+.6f} Ya2/vtx g1={g1:.2e} (rel={g1/fscale(pot,param,N):.2e}) ev={ev} N7={n7} m={mh}", flush=True)
                r["E"] = f"{E1:.12e}"
                r["g"] = f"{g1:.3e}"
                r["e_def_vs_CK"] = f"{float(r['e_def_vs_CK']) + dE:.6f}"
                r["N7"], r["ros"], r["iso5"], r["fl5"], r["free"], r["m_hist"] = str(n7), str(ros), str(iso5), str(fl5), str(free), str(mh)
                n_rep += 1
        out_rows.append(r)
    with open(tsv_out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)
    print(f"Done: re-polished {n_rep} rows -> {tsv_out}")


if __name__ == "__main__":
    main()

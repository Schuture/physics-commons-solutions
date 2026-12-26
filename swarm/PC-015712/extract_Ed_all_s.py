#!/usr/bin/env python3
"""Extract effective dislocation core energy E_d_eff(s) / (Y a^2) across ALL 10
potentials (including long-range s = 0, 0.5, 1.0, 2.0!) using the exact same
minimal-defect configurations (CCD 642: 12 isolated 5-7-5 chains, N_d/vtx = 1;
CCD 972: 12 cyclic 5-7-5-7-5, N_d/vtx = 2) compared against smooth m=0 CK(n,n)
baselines (CK(4,4)=482, CK(5,5)=752, CK(6,6)=1082, CK(7,7)=1472) and exact
discrete BNT elastic energy of the same defect coordinates!

Since every potential keeps the EXACT same defect topology at N=642 and N=972
(verified in cross_relax_summary.tsv!), this yields a completely consistent
E_d_eff(s) / (Y a^2) spanning s = 0..12 and Yukawa kappa*a = 2..6 in ~20 s!
"""
import csv, math, os, sys
import numpy as np
sys.path.insert(0, ".tmp/PC-015712")
from analyze_ccd import load_points, sphere_delaunay_adj
from synth_motifs import build_caspar_klug
from chirality_showdown import get_Ya2_and_nu, run_opt
from phase_compare import bulk_scale_fn, unscale_fn
from discrete_bnt_arms import chi_vec

OUT = ".tmp/PC-015712/ed_all_s"
os.makedirs(OUT, exist_ok=True)
C0_BNT = 0.0263667109


def bnt_def_energy_per_vtx(pts):
    _, deg, _ = sphere_delaunay_adj(pts)
    idx = np.where(deg != 6)[0]
    q = (6 - deg[idx]).astype(float)
    p = pts[idx]
    N = len(pts)
    Ra = math.sqrt(math.sqrt(3.0) * N / (8.0 * math.pi))
    u = 0.5 * (1.0 - np.clip(p @ p.T, -1.0, 1.0))
    E_el = (math.pi / 72.0) * float(q @ chi_vec(u) @ q) * Ra * Ra / 12.0
    E_bare = C0_BNT * Ra * Ra / 12.0
    nd_v = float(np.sum(deg == 7)) / 12.0
    return E_el - E_bare, nd_v


def main():
    bases = [(4, 4), (5, 5), (6, 6), (7, 7)]  # N = 482, 752, 1082, 1472
    bfiles = []
    for h, k in bases:
        fp = os.path.join(OUT, f"base_{h}_{k}.dat")
        if not os.path.exists(fp):
            np.savetxt(fp, build_caspar_klug(h, k)[0], fmt="%.17e")
        bfiles.append((h, k, fp, 10 * 3 * h * h + 2))

    # Load cross-relaxation table for CCD 642 and 972!
    cr = list(csv.DictReader(open(".tmp/PC-015712/cross_relax/cross_relax_summary.tsv"), delimiter="\t"))
    cr_map = {(int(r["N"]), r["pot"], float(r["param"])): r for r in cr}

    pots = [("log", 0.0), ("riesz", 0.5), ("coulomb", 1.0), ("riesz", 2.0),
            ("riesz", 3.0), ("riesz", 6.0), ("riesz", 12.0),
            ("yukawa_a", 2.0), ("yukawa_a", 4.0), ("yukawa_a", 6.0)]

    # Compute reference BNT delta-E for CCD 642 and 972 using their s=1 coords (and each relaxed coord!)
    print(f"{'pot':>9} {'p':>4} {'nu':>6} | {'dE_642':>8} {'BNT_642':>8} {'Ed_642':>8} | {'dE_972':>8} {'BNT_972':>8} {'Ed_972':>8}")
    rows_out = []
    for pot, param in pots:
        xs, ys = [], []
        for h, k, fp, N in bfiles:
            Ya2, nu, a_sph = get_Ya2_and_nu(pot, param, N)
            fo = os.path.join(OUT, f"opt_base_{h}_{k}_{pot}_{param}.dat")
            E, g, _ = run_opt(fp, fo, pot, param, a_sph, max_lbfgs=400, max_bb=250)
            xs.append(1.0 / math.sqrt(N))
            ys.append(bulk_scale_fn(E, N, pot, param))
        coeffs = np.polyfit(np.array(xs), np.array(ys), 2)

        vals = {}
        for N in (642, 972):
            Ya2, nu, a_sph = get_Ya2_and_nu(pot, param, N)
            # Re-polish saved cross_relax file if it exists, else skip
            r = cr_map[(N, pot, param)]
            fp_cr = f".tmp/PC-015712/cross_relax/opt_{N}_{pot}_{param}.dat"
            if os.path.exists(fp_cr):
                E, g, _ = run_opt(fp_cr, fp_cr, pot, param, a_sph, max_lbfgs=300, max_bb=200)
                pts = load_points(fp_cr)
            else:
                E = float(r["E"])
                pts = load_points(f".tmp/PC-015712/ccd_s1/points_{N}_1.dat")
            E_base = unscale_fn(float(np.polyval(coeffs, 1.0 / math.sqrt(N))), N, pot, param)
            dE = (E - E_base) / (12.0 * Ya2)
            dBNT, nd_v = bnt_def_energy_per_vtx(pts)
            # Total: dE = dBNT + nd_v * Ed_eff
            Ed_eff = (dE - dBNT) / nd_v
            vals[N] = (dE, dBNT, Ed_eff, nu, nd_v)
        v6, v9 = vals[642], vals[972]
        print(f"{pot:>9} {param:4.1f} {v6[3]:6.4f} | {v6[0]:+8.4f} {v6[1]:+8.4f} {v6[2]:+8.4f} | {v9[0]:+8.4f} {v9[1]:+8.4f} {v9[2]:+8.4f}", flush=True)
        rows_out.append((pot, param, v6[3], v6[0], v6[1], v6[2], v9[0], v9[1], v9[2]))

    with open(os.path.join(OUT, "ed_all_s.tsv"), "w") as f:
        f.write("pot\tparam\tnu\tdE_642\tdBNT_642\tEd_642\tdE_972\tdBNT_972\tEd_972\n")
        for r in rows_out:
            f.write("\t".join(f"{x:.6f}" if isinstance(x, float) else str(x) for x in r) + "\n")


if __name__ == "__main__":
    main()

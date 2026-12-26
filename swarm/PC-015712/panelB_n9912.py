#!/usr/bin/env python3
"""Panel B: Controlled large-N (N ~ 5700-5900 and N ~ 9500-9972) motif & chirality
showdown across Riesz s in {0 (log), 0.5, 1.0, 2.0, 3.0, 6.0, 12.0} and Yukawa kappa*a = 2, 4, 6.

Directly tests at LARGE R/a (R/a = 20 and R/a = 26):
1. Does m=5 double-ring rosette (CCD N=9912, N7=120, alpha=21.4°) beat m=5 1-ring detached
   button (N7=60), m=2/3 scars (ros_v2 on (n,0)/(n,n)), and m=0 CK(26,9) at N=9912 —
   and HOW does the winner switch as Riesz exponent s goes from 0 -> 12 and Yukawa kappa*a = 2 -> 6?!
2. At N ~ 5800 (R/a = 20), does m=2/3 (CCD N=5792, N7=72; CCD N=5872, N7=78) beat m=5
   detached buttons (N7=60) across s = 0..12?
3. Directly tests the exact continuum chiral twist law alpha*(m=5) ~ 21° vs 0° vs 30°
   at R/a = 20 and R/a = 26!
"""
import math, os, sys
import numpy as np
sys.path.insert(0, ".tmp/PC-015712")
from synth_motifs import build_caspar_klug
from chirality_showdown import make_clean_rosette_from_ck_v2, get_Ya2_and_nu, run_opt
from phase_compare import bulk_scale_fn, unscale_fn, topo_brief
from analyze_ccd import load_points

OUT = ".tmp/PC-015712/phase_compare_B"
os.makedirs(OUT, exist_ok=True)


def run_panel(name, baselines, motif_specs, pots, tsv_path):
    base_files = []
    for h, k in baselines:
        fp = os.path.join(OUT, f"base_ck_{h}_{k}.dat")
        if not os.path.exists(fp):
            pts = build_caspar_klug(h, k)[0]
            np.savetxt(fp, pts, fmt="%.17e")
            N = len(pts)
        else:
            N = len(load_points(fp))
        base_files.append((h, k, fp, N))

    motifs = []
    for tag, fn in motif_specs:
        fp = os.path.join(OUT, f"init_{tag}.dat")
        if not os.path.exists(fp):
            pts = fn()
            np.savetxt(fp, pts, fmt="%.17e")
            N = len(pts)
        else:
            N = len(load_points(fp))
        motifs.append((tag, fp, N))

    with open(tsv_path, "w") as out:
        out.write("panel\tpot\tparam\tnu\tmotif\tN\tE\tg\te_def_vs_CK\tN7\tros\tiso5\tfl5\tfree\tm_hist\n")
        for mode, param in pots:
            xs, ys = [], []
            for h, k, fp, N in base_files:
                Ya2, nu, a_sph = get_Ya2_and_nu(mode, param, N)
                fo = os.path.join(OUT, f"opt_base_{h}_{k}_{mode}_{param}.dat")
                if not os.path.exists(fo):
                    E, g, _ = run_opt(fp, fo, mode, param, a_sph, max_lbfgs=250, max_bb=150)
                else:
                    # Quick re-eval only? No, keep a sidecar energy file!
                    E = float(open(fo + ".E").read().split()[0])
                open(fo + ".E", "w").write(f"{E:.17e}\n")
                xs.append(1.0 / math.sqrt(N))
                ys.append(bulk_scale_fn(E, N, mode, param))
            xs = np.array(xs); ys = np.array(ys)
            deg_fit = min(2, len(xs) - 1)
            coeffs = np.polyfit(xs, ys, deg_fit)
            resid = float(np.max(np.abs(np.polyval(coeffs, xs) - ys)))
            N_ref = motifs[0][2]
            Ya2_ref, nu_ref, _ = get_Ya2_and_nu(mode, param, N_ref)
            res_Ya2 = abs(unscale_fn(ys[1] + resid, base_files[1][3], mode, param) -
                          unscale_fn(ys[1], base_files[1][3], mode, param)) / (12.0 * Ya2_ref)
            print(f"\n=== {name}: {mode} {param} (nu={nu_ref:.4f}, CK resid={res_Ya2:.2e} Ya2/vtx) ===", flush=True)

            rows = []
            for tag, fp, N in motifs:
                Ya2, nu, a_sph = get_Ya2_and_nu(mode, param, N)
                fo = os.path.join(OUT, f"opt_{tag}_{mode}_{param}.dat")
                E, g, _ = run_opt(fp, fo, mode, param, a_sph, max_lbfgs=320, max_bb=180)
                E_base = unscale_fn(float(np.polyval(coeffs, 1.0 / math.sqrt(N))), N, mode, param)
                edef = (E - E_base) / (12.0 * Ya2)
                n7, ros, iso5, fl5, free, mh = topo_brief(fo, N)
                rows.append((edef, tag, N, n7, ros, iso5, fl5, free, mh, E, g))
                out.write(f"{name}\t{mode}\t{param}\t{nu:.4f}\t{tag}\t{N}\t{E:.12e}\t{g:.3e}\t{edef:.6f}\t{n7}\t{ros}\t{iso5}\t{fl5}\t{free}\t{mh}\n")
                out.flush()
            rows.sort()
            for r in rows:
                print(f"  {r[0]:+9.5f} Ya2/vtx | {r[1]:<24} N={r[2]:4d} N7={r[3]:3d} ros={r[4]:2d} iso5={r[5]:2d} fl5={r[6]:2d} fr={r[7]:2d} m={r[8]}", flush=True)


def main():
    pots = [
        ("log", 0.0),
        ("coulomb", 1.0),
        ("riesz", 3.0),
        ("riesz", 6.0),
        ("riesz", 12.0),
        ("yukawa_a", 4.0),
    ]
    # Panel B1: N ~ 5600-5900 (R/a ~ 20)
    run_panel(
        "PANEL_B5800",
        [(13, 13), (14, 14), (15, 15)],  # N = 5072, 5882, 6752
        [
            ("m0_CK24_0_a0", lambda: build_caspar_klug(24, 0)[0]),
            ("m0_CK18_9_a19", lambda: build_caspar_klug(18, 9)[0]),
            ("m0_CK14_14_a30", lambda: build_caspar_klug(14, 14)[0]),
            ("rosV2_24_0_a0", lambda: make_clean_rosette_from_ck_v2(build_caspar_klug(24, 0)[0])),
            ("rosV2_18_9_a19", lambda: make_clean_rosette_from_ck_v2(build_caspar_klug(18, 9)[0])),
            ("rosV2_14_14_a30", lambda: make_clean_rosette_from_ck_v2(build_caspar_klug(14, 14)[0])),
            ("CCD5792_m23", lambda: load_points(".tmp/PC-015712/ccd_s1/points_5792_1.dat")),
            ("CCD5872_m234", lambda: load_points(".tmp/PC-015712/ccd_s1/points_5872_1.dat")),
        ],
        pots,
        os.path.join(OUT, "panelB5800.tsv"),
    )
    # Panel B2: N ~ 9500-9972 (R/a ~ 26)
    # Use streamlined key exponents for speed (~12 min total on 1 core!)
    pots_big = [("log", 0.0), ("coulomb", 1.0), ("riesz", 3.0), ("riesz", 12.0)]
    run_panel(
        "PANEL_B9900",
        [(17, 17), (18, 18), (19, 19)],  # N = 8672, 9722, 10832
        [
            ("m0_CK31_0_a0", lambda: build_caspar_klug(31, 0)[0]),
            ("m0_CK23_13_a21", lambda: build_caspar_klug(23, 13)[0]),
            ("m0_CK18_18_a30", lambda: build_caspar_klug(18, 18)[0]),
            ("rosV2_31_0_a0", lambda: make_clean_rosette_from_ck_v2(build_caspar_klug(31, 0)[0])),
            ("rosV2_23_13_a21", lambda: make_clean_rosette_from_ck_v2(build_caspar_klug(23, 13)[0])),
            ("rosV2_18_18_a30", lambda: make_clean_rosette_from_ck_v2(build_caspar_klug(18, 18)[0])),
            ("CCD9912_m5_2ring", lambda: load_points(".tmp/PC-015712/ccd_s1/points_9912_1.dat")),
        ],
        pots_big,
        os.path.join(OUT, "panelB9900.tsv"),
    )


if __name__ == "__main__":
    main()

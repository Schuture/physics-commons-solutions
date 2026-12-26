#!/usr/bin/env python3
"""Parallelizable, streamlined Panel B9900 runner (one potential per CLI invocation).
Tests at N ~ 9600-9972 (R/a ~ 26):
  - m0_CK31_0_a0     (N=9612, alpha= 0.0°)
  - m0_CK18_18_a30   (N=9722, alpha=30.0°)
  - m0_CK23_13_a21   (N=9972, alpha=20.9°)
  - rosV2_23_13_a21  (N=9852, alpha=20.9°, m=5 1-ring detached button, N7=60)
  - rosV2_18_18_a30  (N=9602, alpha=30.0°, m=3/4 scars, N7=48)
  - CCD9912_m5_2ring (N=9912, alpha=21.4°, m=5 2-ring star, N7=120)
Relative to exact smooth m=0 CK(17,17)=8672, CK(18,18)=9722, CK(19,19)=10832 baseline.
Usage: python3 run_panelB9900_fast.py coulomb 1.0
"""
import math, os, sys
import numpy as np
sys.path.insert(0, ".tmp/PC-015712")
from synth_motifs import build_caspar_klug
from chirality_showdown import make_clean_rosette_from_ck_v2, get_Ya2_and_nu, run_opt
from phase_compare import bulk_scale_fn, unscale_fn, topo_brief
from analyze_ccd import load_points

OUT = ".tmp/PC-015712/phase_compare_B9900"
os.makedirs(OUT, exist_ok=True)


def main():
    mode = sys.argv[1]
    param = float(sys.argv[2])
    max_lbfgs = int(sys.argv[3]) if len(sys.argv) >= 4 else 160
    max_bb = int(sys.argv[4]) if len(sys.argv) >= 5 else 60

    baselines = [(17, 17), (18, 18), (19, 19)]
    motif_specs = [
        ("m0_CK31_0_a0", lambda: build_caspar_klug(31, 0)[0]),
        ("m0_CK18_18_a30", lambda: build_caspar_klug(18, 18)[0]),
        ("m0_CK23_13_a21", lambda: build_caspar_klug(23, 13)[0]),
        ("rosV2_23_13_a21", lambda: make_clean_rosette_from_ck_v2(build_caspar_klug(23, 13)[0])),
        ("rosV2_18_18_a30", lambda: make_clean_rosette_from_ck_v2(build_caspar_klug(18, 18)[0])),
        ("CCD9912_m5_2ring", lambda: load_points(".tmp/PC-015712/ccd_s1/points_9912_1.dat")),
    ]

    xs, ys = [], []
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
        Ya2, nu, a_sph = get_Ya2_and_nu(mode, param, N)
        fo = os.path.join(OUT, f"opt_base_{h}_{k}_{mode}_{param}.dat")
        E, g, ev = run_opt(fp, fo, mode, param, a_sph, max_lbfgs=max_lbfgs, max_bb=max_bb)
        print(f"  BASE CK({h},{k}) N={N} {mode} {param}: E={E:.12e} g={g:.3e} ev={ev}", flush=True)
        xs.append(1.0 / math.sqrt(N))
        ys.append(bulk_scale_fn(E, N, mode, param))
    coeffs = np.polyfit(np.array(xs), np.array(ys), 2)

    tsv = os.path.join(OUT, f"panelB9900_{mode}_{param}.tsv")
    rows = []
    with open(tsv, "w") as out:
        out.write("pot\tparam\tnu\tmotif\tN\tE\tg\te_def_vs_CK\teta\tN7\tros\tiso5\tfl5\tfree\tm_hist\n")
        for tag, fn in motif_specs:
            fp = os.path.join(OUT, f"init_{tag}.dat")
            if not os.path.exists(fp):
                pts = fn()
                np.savetxt(fp, pts, fmt="%.17e")
                N = len(pts)
            else:
                N = len(load_points(fp))
            Ya2, nu, a_sph = get_Ya2_and_nu(mode, param, N)
            fo = os.path.join(OUT, f"opt_{tag}_{mode}_{param}.dat")
            E, g, ev = run_opt(fp, fo, mode, param, a_sph, max_lbfgs=max_lbfgs, max_bb=max_bb)
            E_base = unscale_fn(float(np.polyval(coeffs, 1.0 / math.sqrt(N))), N, mode, param)
            edef = (E - E_base) / (12.0 * Ya2)
            Ra2 = math.sqrt(3.0) * N / (8.0 * math.pi)
            eta = -edef / (0.0263667109 * Ra2 / 12.0)
            n7, ros, iso5, fl5, free, mh = topo_brief(fo, N)
            rows.append((edef, eta, tag, N, n7, ros, iso5, fl5, free, mh, E, g, ev))
            out.write(f"{mode}\t{param}\t{nu:.4f}\t{tag}\t{N}\t{E:.12e}\t{g:.3e}\t{edef:.6f}\t{eta:.5f}\t{n7}\t{ros}\t{iso5}\t{fl5}\t{free}\t{mh}\n")
            out.flush()
            print(f"  {tag:<20} N={N} {mode} {param}: dE={edef:+.5f} eta={eta:.4f} g={g:.2e} ev={ev} N7={n7} ros={ros} m={mh}", flush=True)
    rows.sort()
    print(f"\n=== SUMMARY PANEL_B9900 {mode} {param} ===")
    for r in rows:
        print(f"  {r[0]:+9.5f} Ya2/vtx (eta={r[1]:.4f}) | {r[2]:<20} N={r[3]} N7={r[4]:3d} ros={r[5]:2d} m={r[9]} g={r[11]:.2e}")


if __name__ == "__main__":
    main()

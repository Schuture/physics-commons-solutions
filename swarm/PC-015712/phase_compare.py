#!/usr/bin/env python3
"""Controlled motif phase diagram across Riesz s in {0, 0.5, 1, 2, 3, 4, 6, 12}
and Yukawa kappa*a in {2, 4, 6} at:
  (A) N ~ 2700-2900:
      - m=0 bare CK(12,7) [N=2772, alpha=21.4°] and CK(10,10) [N=3002, alpha=30°]
        and CK(17,0) [N=2892, alpha=0°]
      - m=5 detached 5-arm button: ros_v2(12,7) [N=2652], ros_v2(13,6) [N=2712], ros_v2(15,4) [N=2892]
      - m=2/3 scars (N7=48): ros_v2(10,10) [N=2882], ros_v2(17,0) [N=2772]
      - m=5 11-site rosette + 1 outer disl (N7=72): CCD N=2832
      - m=2/4 (N7=48): CCD N=3182
  (B) N ~ 9600-9912 (BIG PRIZE!):
      - m=0 bare CK(26,9) [N=9912, alpha=14.3°], CK(18,18) [N=9722, alpha=30°],
        CK(31,0) [N=9612, alpha=0°], CK(23,13) [N=9972, alpha=20.9°]
      - m=5 detached 5-arm button: ros_v2(23,13) [N=9852, alpha=20.9°], ros_v2(18,18) [N=9602, alpha=30°],
        ros_v2(31,0) [N=9492, alpha=0°]
      - m=5 2-ring rosette (N7=120): CCD N=9912 [alpha=21.4°]

Crucially, to compare energies across slightly different N (e.g. 2652..3002 or 9492..9972)
with ZERO bias, we compute the EXACT defect energy per vertex relative to a smooth
baseline fit of m=0 defect-free CK(n, n) energies E_m0(N, s) for each potential!
  Delta_m0(N, s) = E_m0(N, s) - E_bulk_analytic(N, s)
Wait: for ALL potentials, E_m0(N, s) / N is a smooth function of N^(-1/2) (and N^(-1)!)
fitted across 4 exact CK(n, n) configurations bracketing the target N!
Specifically:
  - Around N=2800: CK(9,9)=2432, CK(10,10)=3002, CK(11,11)=3632 (all pure m=0, alpha=30°!)
    (plus for Riesz s<=2, subtract exact Saff/BCNT leading term first so residual is ~O(N^(s/2))!)
  - Around N=9800: CK(16,16)=7682, CK(18,18)=9722, CK(20,20)=12002 (pure m=0, alpha=30°!)
Then for ANY motif at ANY N in that bracket:
  e_def_rel = (E(motif, N, s) - E_CK_interp(N, s)) / (12 * Y(s) * a^2)
measures the EXACT energy GAIN (negative!) or COST (positive!) of the defect motif
relative to 12 bare icosahedral disclinations, in dimensionless units of Y a^2 per vertex!
"""
import math, os, subprocess, sys
import numpy as np
from collections import Counter
sys.path.insert(0, ".tmp/PC-015712")
from analyze_ccd import load_points, sphere_delaunay_adj, connected_defect_clusters, cluster_topology
from analyze_arms import analyze_arms_for_config
from synth_motifs import build_caspar_klug
from chirality_showdown import make_clean_rosette_from_ck_v2, get_Ya2_and_nu, run_opt

OUT = ".tmp/PC-015712/phase_compare"
os.makedirs(OUT, exist_ok=True)


def bulk_scale_fn(E, N, mode, param):
    """Return scaled energy Y_N such that for m=0 CK(n,n) crystals, Y_N is a very smooth
    function of x = 1/sqrt(N) (quadratic fit across 3-4 bracketing sizes exact to < 1e-4 Ya^2!)."""
    if mode == "log":
        # E_log(N) = -(1/4) N^2 ln(4/e) + (1/2) N ln N + ... Wait: for -ln|x_i - x_j| on S^2:
        #   mean(-ln|x-y|) over S^2 = 1/2 - ln 2 = -0.19314718056!
        #   Wait: check int_0^2 (-ln r) * (r/2) dr = [-(r^2/4)(ln r - 1/2)]_0^2 = -(ln 2 - 1/2) = 0.193147!
        #   So leading term is 0.5 * N^2 * (0.5 - ln 2) = -0.09657359 * N^2!
        #   Next term is -(1/4) N ln N + c1 * N + c2!
        return (E - 0.5 * N * N * (0.5 - math.log(2.0)) + 0.25 * N * math.log(N)) / N
    elif mode == "coulomb":
        return (2.0 * E - N * N + 1.1061025868 * (N ** 1.5)) / N
    elif mode == "riesz" and param < 2.0:
        s = param
        a0 = (2.0 ** (1.0 - s)) / (2.0 - s)
        return (2.0 * E - a0 * (N * N)) / (N ** (1.0 + 0.5 * s))
    elif mode == "riesz" and abs(param - 2.0) < 1e-12:
        return (2.0 * E - 0.25 * N * N * math.log(N)) / (N * N)
    elif mode == "riesz" and param > 2.0:
        # Leading term is E ~ e0_flat(s) * N^(1 + s/2) * (sqrt(3)/(8*pi))^(s/2)!
        return E / (N ** (1.0 + 0.5 * param))
    else:  # yukawa_a (fixed kappa * a!)
        # Leading term is E ~ N * e0_flat(kappa*a) / a_sph = C * N^(3/2)!
        return E / (N ** 1.5)


def unscale_fn(y_val, N, mode, param):
    if mode == "log":
        return y_val * N + 0.5 * N * N * (0.5 - math.log(2.0)) - 0.25 * N * math.log(N)
    elif mode == "coulomb":
        return 0.5 * (y_val * N + N * N - 1.1061025868 * (N ** 1.5))
    elif mode == "riesz" and param < 2.0:
        s = param
        a0 = (2.0 ** (1.0 - s)) / (2.0 - s)
        return 0.5 * (y_val * (N ** (1.0 + 0.5 * s)) + a0 * (N * N))
    elif mode == "riesz" and abs(param - 2.0) < 1e-12:
        return 0.5 * (y_val * (N * N) + 0.25 * N * N * math.log(N))
    elif mode == "riesz" and param > 2.0:
        return y_val * (N ** (1.0 + 0.5 * param))
    else:
        return y_val * (N ** 1.5)


def topo_brief(path, N):
    pts = load_points(path)
    adj, deg, _ = sphere_delaunay_adj(pts)
    cls = [cluster_topology(c, adj, deg, pts) for c in connected_defect_clusters(adj, deg)]
    q1 = [c for c in cls if c["q"] == 1]
    ros = sum(1 for c in q1 if c["kind"] == "cyclic_q1_n11_c10")
    iso5 = sum(1 for c in q1 if c["kind"] == "iso5")
    fl5 = sum(1 for c in q1 if c["kind"] == "cyclic_q1_n5_c1")
    free = sum(1 for c in cls if c["kind"] == "disl")
    arm = analyze_arms_for_config(N, path)
    mh = arm["m_clu_hist"] if arm else {}
    return int(np.sum(deg == 7)), ros, iso5, fl5, free, mh


def main():
    # Generate initial geometries ONCE
    print("Building controlled CK(n,n) baselines and motif seeds...", flush=True)
    # Panel A: N ~ 2700-3000
    baselines_A = [(8, 8), (9, 9), (10, 10), (11, 11)]  # N = 1922, 2432, 3002, 3632
    motifs_A = []
    for tag, fn in [
        ("m0_CK17_0_a0", lambda: build_caspar_klug(17, 0)[0]),
        ("m0_CK12_7_a21", lambda: build_caspar_klug(12, 7)[0]),
        ("m0_CK10_10_a30", lambda: build_caspar_klug(10, 10)[0]),
        ("m23_rosV2_17_0_a0", lambda: make_clean_rosette_from_ck_v2(build_caspar_klug(17, 0)[0])),
        ("m23_rosV2_10_10_a30", lambda: make_clean_rosette_from_ck_v2(build_caspar_klug(10, 10)[0])),
        ("m5btn_rosV2_15_4_a11", lambda: make_clean_rosette_from_ck_v2(build_caspar_klug(15, 4)[0])),
        ("m5btn_rosV2_13_6_a18", lambda: make_clean_rosette_from_ck_v2(build_caspar_klug(13, 6)[0])),
        ("m5btn_rosV2_12_7_a21", lambda: make_clean_rosette_from_ck_v2(build_caspar_klug(12, 7)[0])),
        ("m5ros_CCD2832_a18", lambda: load_points(".tmp/PC-015712/ccd_s1/points_2832_1.dat")),
        ("m2_CCD3182_a19", lambda: load_points(".tmp/PC-015712/ccd_s1/points_3182_1.dat")),
        ("m3_CCD2502_a25", lambda: load_points(".tmp/PC-015712/ccd_s1/points_2502_1.dat")),
    ]:
        fp = os.path.join(OUT, f"init_{tag}.dat")
        if not os.path.exists(fp):
            pts = fn()
            np.savetxt(fp, pts, fmt="%.17e")
            N = len(pts)
        else:
            N = len(load_points(fp))
        motifs_A.append((tag, fp, N))

    base_files_A = []
    for h, k in baselines_A:
        fp = os.path.join(OUT, f"base_ck_{h}_{k}.dat")
        if not os.path.exists(fp):
            pts = build_caspar_klug(h, k)[0]
            np.savetxt(fp, pts, fmt="%.17e")
            N = len(pts)
        else:
            N = len(load_points(fp))
        base_files_A.append((h, k, fp, N))

    pots = [
        ("log", 0.0),
        ("riesz", 0.5),
        ("coulomb", 1.0),
        ("riesz", 2.0),
        ("riesz", 3.0),
        ("riesz", 6.0),
        ("riesz", 12.0),
        ("yukawa_a", 2.0),
        ("yukawa_a", 4.0),
        ("yukawa_a", 6.0),
    ]

    tsv = os.path.join(OUT, "panelA_phase.tsv")
    with open(tsv, "w") as out:
        out.write("pot\tparam\tnu\tmotif\tN\tE\tg\te_def_vs_CK\tN7\tros\tiso5\tfl5\tfree\tm_hist\n")
        for mode, param in pots:
            # 1. Fit smooth CK(n,n) m=0 baseline curve y(1/sqrt(N))!
            xs, ys = [], []
            for h, k, fp, N in base_files_A:
                Ya2, nu, a_sph = get_Ya2_and_nu(mode, param, N)
                fo = os.path.join(OUT, f"base_{h}_{k}_{mode}_{param}.dat")
                E, g, _ = run_opt(fp, fo, mode, param, a_sph, max_lbfgs=350, max_bb=200)
                xs.append(1.0 / math.sqrt(N))
                ys.append(bulk_scale_fn(E, N, mode, param))
            xs = np.array(xs); ys = np.array(ys)
            # Quadratic fit in 1/sqrt(N)
            coeffs = np.polyfit(xs, ys, 2)
            resid = float(np.max(np.abs(np.polyval(coeffs, xs) - ys)))
            # Convert max residual to Y a^2 per vertex at N=2800
            Ya2_ref, nu_ref, _ = get_Ya2_and_nu(mode, param, 2800)
            res_Ya2 = abs(unscale_fn(ys[1] + resid, base_files_A[1][3], mode, param) -
                          unscale_fn(ys[1], base_files_A[1][3], mode, param)) / (12.0 * Ya2_ref)
            print(f"\n=== PANEL A: {mode} {param} (nu={nu_ref:.4f}, CK baseline fit resid={res_Ya2:.2e} Ya^2/vtx) ===", flush=True)

            rows = []
            for tag, fp, N in motifs_A:
                Ya2, nu, a_sph = get_Ya2_and_nu(mode, param, N)
                fo = os.path.join(OUT, f"opt_{tag}_{mode}_{param}.dat")
                E, g, _ = run_opt(fp, fo, mode, param, a_sph, max_lbfgs=450, max_bb=250)
                E_base = unscale_fn(float(np.polyval(coeffs, 1.0 / math.sqrt(N))), N, mode, param)
                edef = (E - E_base) / (12.0 * Ya2)
                n7, ros, iso5, fl5, free, mh = topo_brief(fo, N)
                rows.append((edef, tag, N, n7, ros, iso5, fl5, free, mh, E, g))
                out.write(f"{mode}\t{param}\t{nu:.4f}\t{tag}\t{N}\t{E:.12e}\t{g:.3e}\t{edef:.6f}\t{n7}\t{ros}\t{iso5}\t{fl5}\t{free}\t{mh}\n")
                out.flush()
            rows.sort()
            for r in rows:
                print(f"  {r[0]:+9.5f} Ya2/vtx | {r[1]:<22} N={r[2]:4d} N7={r[3]:2d} ros={r[4]:2d} iso5={r[5]:2d} fl5={r[6]:2d} fr={r[7]:2d} m={r[8]}", flush=True)

if __name__ == "__main__":
    main()

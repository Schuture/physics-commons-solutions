#!/usr/bin/env python3
"""Cross-relax selected CCD s=1 configurations across Riesz exponents
s in {0 (log), 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 12.0} and Yukawa kappa*a in {2.0, 4.0, 6.0},
and classify the resulting defect motifs (arms, rosette count, free disl, angles)
to measure directly how scar motif stability depends on the microscopic potential!

Also compares competing CCD-derived seed topologies at the SAME N (e.g. N=2502, 2832, 4352, 5792, 9912)!
"""
import math, os, subprocess, sys
import numpy as np
from collections import Counter
sys.path.insert(0, ".tmp/PC-015712")
from analyze_ccd import load_points, sphere_delaunay_adj, connected_defect_clusters, cluster_topology
from analyze_arms import analyze_arms_for_config

BIN = ".tmp/PC-015712/sphere_opt"
OUT_DIR = ".tmp/PC-015712/cross_relax"
os.makedirs(OUT_DIR, exist_ok=True)


def run_opt(in_path, out_path, mode, param, max_lbfgs=400, max_bb=300, gtol=1e-7, rcut=0.0):
    cmd = [BIN, in_path, out_path, mode, str(param), str(max_lbfgs), str(max_bb), str(gtol)]
    if rcut > 0:
        cmd.append(str(rcut))
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    line = res.stdout.strip()
    kv = {}
    for tok in line.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            kv[k] = v
    return float(kv["E"]), float(kv["g"]), int(kv["evals"])


def summarize_topology(path, N):
    pts = load_points(path)
    adj, deg, _ = sphere_delaunay_adj(pts)
    n5 = int(np.sum(deg == 5))
    n7 = int(np.sum(deg == 7))
    n_oth = int(np.sum((deg != 5) & (deg != 6) & (deg != 7)))
    raw = connected_defect_clusters(adj, deg)
    cls = [cluster_topology(c, adj, deg, pts) for c in raw]
    q1 = [c for c in cls if c["q"] == 1]
    n_rosette = sum(1 for c in q1 if c["kind"] == "cyclic_q1_n11_c10")
    n_flat5 = sum(1 for c in q1 if c["kind"] == "cyclic_q1_n5_c1")
    n_chain3 = sum(1 for c in q1 if c["kind"] == "chain_len3")
    n_chain5p = sum(1 for c in q1 if c["kind"].startswith("chain_len") and c["size"] >= 5)
    n_Y = sum(1 for c in q1 if c["kind"].startswith("Y_arm"))
    n_free = sum(1 for c in cls if c["kind"] == "disl")
    arm = analyze_arms_for_config(N, path)
    m_hist = arm["m_clu_hist"] if arm else {}
    return {
        "n5": n5, "n7": n7, "n_oth": n_oth,
        "rosette": n_rosette, "flat5": n_flat5, "ch3": n_chain3, "ch5p": n_chain5p, "Y": n_Y,
        "free": n_free, "m_hist": m_hist, "medV": arm["med_v"] if arm else float("nan"),
        "maxR": arm["max_r"] if arm else float("nan"),
    }


def main():
    # First: relax key CCD configs across s = 0, 0.5, 1, 2, 3, 6, 12 and Yukawa (kappa*a = 2, 4, 6)
    # Note: for Yukawa, kappa on unit sphere is kappa_a / a = kappa_a * R/a / R = kappa_a * sqrt(sqrt(3)*N/(8*pi))!
    # Check: a = sqrt(8*pi / (sqrt(3)*N)) on the unit sphere (since R=1)!
    Ns = [642, 972, 1382, 2000, 2192, 2502, 2832, 3182, 4352]
    pot_specs = [
        ("log", 0.0, 0.0),
        ("riesz", 0.5, 0.0),
        ("coulomb", 1.0, 0.0),
        ("riesz", 2.0, 0.0),
        ("riesz", 3.0, 0.0),
        ("riesz", 6.0, 0.0),
        ("riesz", 12.0, 0.0),
        ("yukawa_a", 2.0, 0.0),
        ("yukawa_a", 4.0, 0.0),
        ("yukawa_a", 6.0, 0.0),
    ]
    out_tsv = os.path.join(OUT_DIR, "cross_relax_summary.tsv")
    with open(out_tsv, "w") as f:
        f.write("N\tpot\tparam\tE\tg\tevals\tn5\tn7\tn_oth\trosette\tflat5\tch3\tch5p\tY\tfree\tmedV\tmaxR\tm_hist\n")
        for N in Ns:
            a_sph = math.sqrt(8.0 * math.pi / (math.sqrt(3.0) * N))
            src = f".tmp/PC-015712/ccd_s1/points_{N}_1.dat"
            print(f"\n=== N={N} (a={a_sph:.5f}, R/a={1/a_sph:.2f}) ===", flush=True)
            for mode, param, _ in pot_specs:
                if mode == "yukawa_a":
                    kap = param / a_sph
                    rcut = min(2.0, 14.0 / kap)  # exp(-14) = 8e-7
                    rmode, rparam = "yukawa", kap
                else:
                    rmode, rparam, rcut = mode, param, 0.0
                dst = os.path.join(OUT_DIR, f"N{N}_{mode}_{param}.dat")
                # Tighter tolerance for softer potentials, moderate for s=12 where forces are huge
                # Scale gtol by typical force scale (s * a^(-s-1))!
                gtol = 1e-7 if rmode in ("log", "coulomb") or (rmode == "riesz" and rparam <= 2.0) else 1e-5
                if rmode == "riesz" and rparam >= 6.0:
                    gtol = 1e-4 * (a_sph ** (-rparam - 1)) * 1e-6  # relative ~ 1e-10!
                E, g, ev = run_opt(src, dst, rmode, rparam, max_lbfgs=450, max_bb=250, gtol=gtol, rcut=rcut)
                top = summarize_topology(dst, N)
                f.write(f"{N}\t{mode}\t{param}\t{E:.12e}\t{g:.3e}\t{ev}\t{top['n5']}\t{top['n7']}\t{top['n_oth']}\t"
                        f"{top['rosette']}\t{top['flat5']}\t{top['ch3']}\t{top['ch5p']}\t{top['Y']}\t{top['free']}\t"
                        f"{top['medV']:.2f}\t{top['maxR']:.2f}\t{top['m_hist']}\n")
                f.flush()
                print(f"  {mode:>8} {param:4.1f}: E={E:16.8e} g={g:.2e} ev={ev:3d} | N7={top['n7']:2d} ros={top['rosette']:2d} fl5={top['flat5']:2d} ch3={top['ch3']:2d} ch5+={top['ch5p']:2d} free={top['free']:2d} medV={top['medV']:4.1f} m={top['m_hist']}", flush=True)

if __name__ == "__main__":
    main()

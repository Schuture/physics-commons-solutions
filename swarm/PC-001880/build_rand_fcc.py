#!/usr/bin/env python3
"""Generate a random-assigned (unfractionated) Jin-Yoshino polydisperse FCC config and a slice-sorted FCC config."""
import math, sys
import numpy as np

C_RATIO = 0.45

def jy_d(N, seed=0):
    dmin = (1.0 + C_RATIO) / 2.0
    u = (np.arange(N) + 0.5) / N
    d = dmin / np.sqrt(1.0 - u * (1.0 - C_RATIO**2))
    d /= np.mean(d)
    return d

def make_fcc_pos(nc):
    basis = np.array([[0,0,0], [0.5,0.5,0], [0.5,0,0.5], [0,0.5,0.5]], dtype=np.float64)
    pts = []
    for iz in range(nc):
        for iy in range(nc):
            for ix in range(nc):
                for b in basis:
                    pts.append((np.array([ix, iy, iz]) + b) / nc)
    return np.array(pts)

def write_cfg(path, pos, d, L, gamma=0.0):
    phi = (math.pi / 6.0) * np.sum(d**3) / (L**3)
    with open(path, "w") as f:
        f.write(f"# {path}\n# N={len(d)} L={L:.17g} gamma={gamma:.17g} phi={phi:.17g}\n")
        f.write(f"{len(d)} {L:.17g} {gamma:.17g}\n")
        for p, di in zip(pos, d):
            f.write(f"{p[0]:.17g} {p[1]:.17g} {p[2]:.17g} {di:.17g}\n")

if __name__ == "__main__":
    nc = int(sys.argv[1]) if len(sys.argv) > 1 else 6  # 4*6^3 = 864
    out_rand = sys.argv[2] if len(sys.argv) > 2 else "fcc_rand.cfg"
    out_sort = sys.argv[3] if len(sys.argv) > 3 else "fcc_sorted.cfg"
    pos = make_fcc_pos(nc)
    N = len(pos)
    d = jy_d(N)
    rng = np.random.default_rng(123)
    d_rand = rng.permutation(d)
    # Place at dilute phi = 0.45 first so aqs_jam arc_bisect can relax and find exact jamming
    L = ((math.pi / 6.0) * np.sum(d**3) / 0.45) ** (1.0 / 3.0)
    write_cfg(out_rand, pos * L, d_rand, L)
    # Sorted along z (layer-by-layer fractionated)
    order = np.argsort(pos[:, 2])
    d_sort = np.empty_like(d)
    d_sort[order] = np.sort(d)
    write_cfg(out_sort, pos * L, d_sort, L)
    print(f"Wrote {out_rand} and {out_sort} with N={N}")

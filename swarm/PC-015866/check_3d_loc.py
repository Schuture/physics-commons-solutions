#!/usr/bin/env python3
"""
Verify 3D linear Anderson localization across W = 12..40 (uniform box disorder
[-W/2, W/2], hopping J = 1, periodic BC, band center E = 0 where states are
most extended) via shift-invert sparse exact diagonalization.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 check_3d_loc.py --out loc_3d_summary.json
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import json
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh


def build_3d_sparse(L, W, rng):
    N = L ** 3
    eps = rng.uniform(-0.5 * W, 0.5 * W, size=N)
    rows, cols, vals = list(range(N)), list(range(N)), list(eps)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                i = (x * L + y) * L + z
                for dx, dy, dz in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
                    nx, ny, nz = (x + dx) % L, (y + dy) % L, (z + dz) % L
                    j = (nx * L + ny) * L + nz
                    rows.extend([i, j])
                    cols.extend([j, i])
                    vals.extend([-1.0, -1.0])
    return csr_matrix((vals, (rows, cols)), shape=(N, N))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="loc_3d_summary.json")
    args = ap.parse_args()
    rng = np.random.default_rng(42)
    configs = [
        (12.0, [10, 14]),
        (16.0, [10, 14]),
        (18.0, [10, 14, 18]),
        (20.0, [10, 14, 18]),
        (22.0, [10, 14]),
        (25.0, [10, 14]),
        (30.0, [10, 14]),
        (35.0, [10, 14]),
        (40.0, [10, 14]),
    ]
    rows = []
    for W, Ls in configs:
        for L in Ls:
            pns, m2s, rs = [], [], []
            nreal = 6 if L <= 14 else 3
            for _ in range(nreal):
                H = build_3d_sparse(L, W, rng)
                evals, evecs = eigsh(H, k=40, sigma=0.0, which="LM")
                idx = np.argsort(evals)
                evals = evals[idx]
                evecs = evecs[:, idx]
                s = np.diff(evals)
                r = np.minimum(s[:-1], s[1:]) / np.maximum(s[:-1], s[1:])
                rs.extend(r.tolist())
                A2 = evecs * evecs
                pn = 1.0 / np.sum(A2 * A2, axis=0)
                pns.extend(pn.tolist())
                peak = np.argmax(A2, axis=0)
                coords = np.indices((L, L, L)).reshape(3, -1)
                for m in range(len(evals)):
                    p0 = np.unravel_index(peak[m], (L, L, L))
                    d0 = (coords[0] - p0[0] + L // 2) % L - L // 2
                    d1 = (coords[1] - p0[1] + L // 2) % L - L // 2
                    d2 = (coords[2] - p0[2] + L // 2) % L - L // 2
                    m2s.append(float(np.sum((d0 * d0 + d1 * d1 + d2 * d2) * A2[:, m])))
            pns = np.array(pns)
            Delta = W + 12.0
            row = {
                "W": W, "L": L, "nreal": nreal, "n_modes": int(len(pns)),
                "mean_PN": float(pns.mean()), "median_PN": float(np.median(pns)),
                "max_PN": float(pns.max()), "PN_over_N": float(pns.mean() / (L ** 3)),
                "mean_m2": float(np.mean(m2s)), "Delta": Delta,
                "d_spacing": float(Delta / pns.mean()), "r_ratio": float(np.mean(rs)),
            }
            rows.append(row)
            print(f"W={W:4.1f} L={L:2d} <PN>={row['mean_PN']:6.2f} med={row['median_PN']:6.2f} "
                  f"max={row['max_PN']:6.2f} PN/N={row['PN_over_N']:.5f} <m2>={row['mean_m2']:5.2f} "
                  f"d={row['d_spacing']:5.2f} <r>={row['r_ratio']:.4f}", flush=True)
    out = {
        "model": "3D Anderson [-W/2, W/2], J=1, periodic BC, E=0 (k=40)",
        "reference": {"GOE_r": 0.5307, "Poisson_r": 0.3863, "Wc_approx": 16.54},
        "rows": rows,
    }
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()

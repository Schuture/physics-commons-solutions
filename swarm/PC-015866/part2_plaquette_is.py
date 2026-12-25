#!/usr/bin/env python3
"""
Unbiased importance-sampled check of the 2x2 plaquette pair-resonance density W(x)
near its exact codimension-2 degeneracy manifold {d = 0, s*x1 = 0} (i.e. eps2+eps3 = eps1+eps4
and either eps1 = eps4 or eps2 = eps3), verifying W(x) ~ c(W, sigma) * x * ln(W/x) -> 0
with no hard gap down to x ~ 1e-5.

Coordinates: a=(e1+e4)/2, x1=e1-e4, s=(e2-e3)/2, d=(e2+e3)/2 - a; |J|=2.
Exact resonance condition for |u_-> and |w0>: t_eff = s*x1/(2*sqrt(s^2+4)),
delta_eff = 4*d/(s^2+4). Both |s| ~ O(W), |x1| small AND |x1| ~ O(W), |s| small
contribute equally, giving the exact logarithmic factor ln(W/x).

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 part2_plaquette_is.py --out plaquette_is.json
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import json
import numpy as np


def run_plaquette_is(W=4.0, n_samp=400000, seed=777):
    rng = np.random.default_rng(seed)
    H0 = np.array(
        [[0, -1, -1, 0], [-1, 0, 0, -1], [-1, 0, 0, -1], [0, -1, -1, 0]],
        dtype=float,
    )
    rows = []
    # Sample d in [-d_max, d_max], and cover both |x1| small (full s) and |s| small (full x1)
    # via unbiased importance distribution for |x1| (or |s|) over the FULL range [0, W]!
    # Specifically, use mixture for |x1|: uniform on [0, W] would miss small x1; instead sample
    # |x1| = x_min * (W/x_min)^U with U~Uniform(0,1), and cover |x1| < x_min separately (negligible if x_min << x_lo*0.1).
    # Wait: even better, sample |s| uniformly in [0, W/2] and |x1| log-uniformly in [x_min, W] (sign +/-),
    # and enforce exact bounds a_len = max(0, W - (emax - emin)) and note the symmetry x1 <-> 2s!
    # We compute the exact density in each bin [x_lo, x_hi] by checking both |x1|<=W, |s|<=W/2 via
    # a mixture: 1/2 log-uniform |x1| in [1e-9, W] & uniform |s| in [0, W/2],
    #            1/2 log-uniform |s| in [1e-9, W/2] & uniform |x1| in [0, W].
    # That has exact analytical density p(|x1|, |s|) over the ENTIRE rectangle (1e-9, W) x (1e-9, W/2) -> zero truncation bias!
    x_min = 1e-9
    s_min = 1e-9
    L_x = np.log(W / x_min)
    L_s = np.log((0.5 * W) / s_min)
    for x_lo in [1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5]:
        x_hi = 3.0 * x_lo
        d_max = min(W, 20.0 * x_hi)  # generous cutoff: |delta_eff| = 4|d|/(s^2+4) <= R <= x_hi => |d| <= (W^2/4+4)*x_hi/4 = 2*x_hi
        half = n_samp // 2
        # Component 1: |x1| log-uniform, |s| uniform
        ax1_1 = x_min * np.exp(rng.uniform(0.0, L_x, size=half))
        as_1 = rng.uniform(s_min, 0.5 * W, size=half)
        # Component 2: |s| log-uniform, |x1| uniform
        ax1_2 = rng.uniform(x_min, W, size=half)
        as_2 = s_min * np.exp(rng.uniform(0.0, L_s, size=half))
        ax1 = np.concatenate([ax1_1, ax1_2])
        asv = np.concatenate([as_1, as_2])
        sx1 = rng.choice([-1.0, 1.0], size=n_samp)
        ss = rng.choice([-1.0, 1.0], size=n_samp)
        x1 = sx1 * ax1
        s = ss * asv
        d = rng.uniform(-d_max, d_max, size=n_samp)
        # Exact proposal pdf on (x1, s, d) over ([-W,W]\{|x1|<x_min}) x ([-W/2,W/2]\{|s|<s_min}) x [-d_max, d_max]
        p_abs = 0.5 * (1.0 / (ax1 * L_x) * (2.0 / W) + 1.0 / (asv * L_s) * (1.0 / W))
        p_xyz = p_abs * 0.25 * (1.0 / (2.0 * d_max))
        e1, e4 = 0.5 * x1, -0.5 * x1
        e2, e3 = d + s, d - s
        emin = np.minimum(np.minimum(e1, e4), np.minimum(e2, e3))
        emax = np.maximum(np.maximum(e1, e4), np.maximum(e2, e3))
        a_len = np.maximum(0.0, W - (emax - emin))
        # Target pdf of (x1, s, d) is |J| * a_len / W^4 = 2 * a_len / W^4
        wt = (2.0 * a_len / (W ** 4)) / p_xyz
        # Filter to nonzero weight for speed
        keep = wt > 0
        e1k, e2k, e3k, e4k, wtk = e1[keep], e2[keep], e3[keep], e4[keep], wt[keep]
        m = len(wtk)
        # Process in chunks to keep RAM tiny
        bs = 50000
        p_cfg = np.zeros(n_samp)
        idx_keep = np.flatnonzero(keep)
        cnt = 0
        for st in range(0, m, bs):
            en = min(m, st + bs)
            mm = en - st
            H = np.broadcast_to(H0, (mm, 4, 4)).copy()
            H[:, 0, 0] = e1k[st:en]
            H[:, 1, 1] = e2k[st:en]
            H[:, 2, 2] = e3k[st:en]
            H[:, 3, 3] = e4k[st:en]
            ev, ec = np.linalg.eigh(H)
            I = np.einsum("mki,mkj->mij", ec, ec ** 3)
            dl = np.abs(ev[:, :, None] - ev[:, None, :])
            with np.errstate(divide="ignore", invalid="ignore"):
                R = np.where(np.abs(I) > 1e-300, dl / np.abs(I), np.inf)
            ii = np.arange(4)
            R[:, ii, ii] = np.inf
            rm = np.min(R, axis=1)
            mask = (rm >= x_lo) & (rm < x_hi)
            cnt += int(mask.sum())
            p_cfg[idx_keep[st:en]] = np.sum(mask, axis=1) * (wtk[st:en] / 4.0)
        p_bin = float(p_cfg.mean())
        p_se = float(p_cfg.std(ddof=1) / np.sqrt(n_samp))
        dens = p_bin / (x_hi - x_lo)
        dens_se = p_se / (x_hi - x_lo)
        xm = float(np.sqrt(x_lo * x_hi))
        row = {
            "x_lo": x_lo, "x_hi": x_hi, "x_geom": xm, "d_max": d_max,
            "count": cnt, "W_x": dens, "W_x_se": dens_se,
            "W_over_x": float(dens / xm),
            "W_over_x_lnWx": float(dens / (xm * np.log(W / xm))),
        }
        rows.append(row)
        print(f"[{x_lo:8.1e},{x_hi:8.1e}] cnt={cnt:5d} W(x)={dens:.4e}±{dens_se:.2e} "
              f"W/x={row['W_over_x']:.4e} W/(x ln(W/x))={row['W_over_x_lnWx']:.5e}", flush=True)
    return {"W": W, "n_samp": n_samp, "rows": rows}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="plaquette_is.json")
    args = ap.parse_args()
    res = run_plaquette_is()
    with open(args.out, "w") as f:
        json.dump(res, f, indent=2)
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()

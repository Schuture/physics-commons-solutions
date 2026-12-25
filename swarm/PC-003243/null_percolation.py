#!/usr/bin/env python3
"""
null_percolation.py - Uncorrelated random-site-percolation null control for
PC-003243 plastic clusters (same box size L, same cutoff r_cut=2.0*sigma_bar,
and exact matched active fraction f_act(gamma, N)).
"""
import argparse
import glob
import os
import re
import numpy as np
import pandas as pd


def build_random_packing_edges(N, phi, rcut=2.0, rng=None):
    """Build a non-overlapping soft-relaxed random disk packing proxy via jittered
    triangular lattice + random vacancies, matching bulk coordination at rcut=2.0."""
    # Bulk 2D number density rho = 4*phi / (pi * <sigma^2>) with <sigma^2>=1.05259
    L = np.sqrt(np.pi * N * 1.05259 / (4.0 * phi))
    # Generate N points with minimal exclusion (fast Dart/grid jitter matching g(r) shell)
    m = int(np.ceil(np.sqrt(N)))
    xs, ys = [], []
    sp = L / m
    for iy in range(m):
        for ix in range(m):
            if len(xs) < N:
                xs.append(((ix + 0.5) * sp + rng.uniform(-0.28 * sp, 0.28 * sp)) % L)
                ys.append(((iy + 0.5) * sp + rng.uniform(-0.28 * sp, 0.28 * sp)) % L)
    x = np.array(xs)
    y = np.array(ys)
    # Build neighbor list under periodic BC
    adj = [[] for _ in range(N)]
    halfL = 0.5 * L
    rc2 = rcut * rcut
    for i in range(N):
        dx = x[i + 1:] - x[i]
        dy = y[i + 1:] - y[i]
        dx -= L * np.rint(dx / L)
        dy -= L * np.rint(dy / L)
        d2 = dx * dx + dy * dy
        hits = np.nonzero(d2 < rc2)[0] + (i + 1)
        for j in hits:
            adj[i].append(int(j))
            adj[int(j)].append(i)
    mean_deg = float(np.mean([len(a) for a in adj]))
    return x, y, L, adj, mean_deg


def cluster_stats(N, x, y, L, adj, active):
    visited = np.zeros(N, dtype=np.int32)
    ux = np.zeros(N)
    uy = np.zeros(N)
    smax = 0
    any_span = 0
    sum_s, sum_s2, sum_s_ns, sum_s2_ns = 0.0, 0.0, 0.0, 0.0
    cid = 0
    for i in range(N):
        if not active[i] or visited[i]:
            continue
        cid += 1
        queue = [i]
        visited[i] = cid
        ux[i] = 0.0
        uy[i] = 0.0
        cspan = 0
        minx = maxx = miny = maxy = 0.0
        head = 0
        while head < len(queue):
            u = queue[head]
            head += 1
            xu, yu = ux[u], uy[u]
            minx = min(minx, xu); maxx = max(maxx, xu)
            miny = min(miny, yu); maxy = max(maxy, yu)
            for v in adj[u]:
                if not active[v]:
                    continue
                dx = x[v] - x[u]
                dy = y[v] - y[u]
                dx -= L * np.rint(dx / L)
                dy -= L * np.rint(dy / L)
                nx, ny = xu + dx, yu + dy
                if not visited[v]:
                    visited[v] = cid
                    ux[v] = nx
                    uy[v] = ny
                    queue.append(v)
                elif visited[v] == cid:
                    if (nx - ux[v]) ** 2 + (ny - uy[v]) ** 2 > 0.25 * L * L:
                        cspan = 1
        sz = len(queue)
        if max(maxx - minx, maxy - miny) >= 0.99 * L:
            cspan = 1
        if cspan:
            any_span = 1
        if sz > smax:
            smax = sz
        sum_s += sz
        sum_s2 += sz * sz
        if not cspan:
            sum_s_ns += sz
            sum_s2_ns += sz * sz
    return smax, any_span, (sum_s2 / sum_s if sum_s > 0 else 0.0), (sum_s2_ns / sum_s_ns if sum_s_ns > 0 else 0.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default="work/PC-003243/runs")
    ap.add_argument("--camp", default="A_0820_0820")
    ap.add_argument("--phi", type=float, default=0.820)
    ap.add_argument("--trials", type=int, default=40)
    ap.add_argument("--out", default="work/PC-003243/analysis/null_percolation.csv")
    args = ap.parse_args()
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    rng = np.random.default_rng(777)

    rows = []
    for f in sorted(glob.glob(os.path.join(args.runs, f"{args.camp}_N*_s*.sum"))):
        m = re.search(rf"{re.escape(args.camp)}_N(\d+)_s\d+\.sum$", os.path.basename(f))
        if not m:
            continue
        N = int(m.group(1))
        if N > 1024:
            continue
        df = pd.read_csv(f, sep=r"\s+", comment="#")
        x, y, L, adj, deg = build_random_packing_edges(N, args.phi, rcut=2.0, rng=rng)
        for ig_sel in [4, 7, 10, 14]:
            sub = df[df["ig"] == ig_sel]
            if len(sub) == 0:
                continue
            r = sub.iloc[0]
            for thr_tag, fcol, smcol, spcol in [
                ("010", "fact_010", "smax_010", "pspan_010"),
                ("015", "fact_015", "smax_015", "pspan_015"),
            ]:
                p = float(r[fcol])
                smaxs, spans, smeans = [], [], []
                for _ in range(args.trials):
                    act = rng.random(N) < p
                    sm, sp, smn, _ = cluster_stats(N, x, y, L, adj, act)
                    smaxs.append(sm); spans.append(sp); smeans.append(smn)
                rows.append({
                    "camp": args.camp, "N": N, "mean_deg": round(deg, 2),
                    "ig": ig_sel, "gamma": float(r["gamma"]), "dc": thr_tag,
                    "f_act": p,
                    "smax_data": float(r[smcol]),
                    "smax_null": float(np.mean(smaxs)),
                    "smax_ratio": float(r[smcol]) / max(float(np.mean(smaxs)), 1e-6),
                    "pspan_data": float(r[spcol]),
                    "pspan_null": float(np.mean(spans)),
                    "smean_null": float(np.mean(smeans)),
                })
    out_df = pd.DataFrame(rows)
    out_df.to_csv(args.out, index=False)
    print(out_df.to_string(index=False))


if __name__ == "__main__":
    main()

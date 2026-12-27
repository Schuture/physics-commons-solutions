#!/usr/bin/env python3
"""Independent checks for the paired Weibull controls. Uses one CPU thread.

* Compare the two-tip probability law to complete enumeration at K=3.
* Compare independent 1d_straight trials at each computed straight crossing.
* Replay the two masks and original full-2D data from their seeds.
* On the actual central-row thresholds, solve for the equilibrium of an
  arbitrary broken set, allowing all newly unstable sites to join together.
  Compare with sequential, local stress drops. Check the tip-only trajectories
  against the straight one-site rule with a precomputed elastic tip table.
* Compare the optional accelerations with literal full-grid updates.
"""
import csv
import itertools
import json
import os
from pathlib import Path
import subprocess
import tempfile

for name in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[name] = "1"
import numpy as np
from exact_two_tip_dp import build_tip_tau_and_slip, exact_two_tip
from theory_check import eshelby_kernel
from weibull_runs import BASE, GEOMS, ORIGINAL, design, filename
from weibull_analysis import straight_law


def enumeration():
    """Brute-force both tip orders for three possible advances."""
    F = np.array([.25, .50, .80])
    K = len(F)
    p = np.diff(np.r_[0., F, 1.])
    run, arr = exact_two_tip(F)
    dp = np.r_[arr, run]
    pmf = np.zeros((2, K+1))
    for u in itertools.product(range(K+1), repeat=2*K):
        wt = np.prod(p[list(u)])
        for order in range(2):
            i = j = 0
            while i+j < K:
                right, left = u[i] <= i+j, u[K+j] <= i+j
                if right and (order == 0 or not left):
                    i += 1
                elif left:
                    j += 1
                else:
                    break
            pmf[order, i+j] += wt
    assert np.max(abs(pmf-dp)) < 1e-12
    return dict(K=K, F=F.tolist(), pmf=dp.tolist(),
                max_abs_err=float(np.max(abs(pmf-dp))))


def straight(x, ds, tau):
    """Right first, as in 1d_straight, on *this same* realization."""
    L = len(x)
    a, b = L//2-8, L//2+7
    while b-a+1 < L//2:
        t = ds*tau[b-a+1]
        if x[b+1] <= t:
            b += 1
        elif x[a-1] <= t:
            a -= 1
        else:
            break
    return b-a+1


def unrestricted_row(x, ds, H):
    """Direct matrix solve at each enlarged set, with no filling of holes."""
    L = len(x)
    active = np.zeros(L, dtype=bool)
    active[L//2-8:L//2+8] = True
    while True:
        j = np.flatnonzero(active)
        span = j[-1]-j[0]+1
        if span >= L//2:
            return L//2
        u = np.linalg.solve(-H[np.ix_(j, j)], np.full(len(j), ds))
        new = ~active & ((H[:, j] @ u) >= x)
        if not new.any():
            return span
        active |= new


def simulate(binary, out, L, label, n, seed, grid, trace=None):
    args = [binary, "expB", str(L), "picard", "1", "weibull", "1", "1.5",
            ",".join(f"{i/100:.2f}" for i in grid),
            "1", "16", str(n), "stress", GEOMS[label], str(seed), out]
    if trace is not None:
        args.append(trace)
    subprocess.run(args, check=True, stdout=subprocess.DEVNULL)


def straight_at_crossing(binary, tmp, L):
    """Direct Monte Carlo at the DP root. No fitting to the sampled values."""
    _, root = straight_law(L)
    n, seed = 8192, 11200+L
    out = tmp/"straight.csv"
    subprocess.run([binary, "expB", str(L), "picard", "1", "weibull", "1", "1.5",
                    f"{root:.12f}", "1", "16", str(n), "stress", "1d_straight",
                    str(seed), out], check=True, stdout=subprocess.DEVNULL)
    with out.open() as f:
        hits = [int(r["runaway"]) for r in csv.DictReader(f)]
    assert len(hits) == n
    p = sum(hits)/n
    return dict(dp_d50=root, dp_sampling_se=0., seed=seed, n=n, hits=sum(hits),
                p=p, p_se=(p*(1-p)/n)**.5)


def verify_size(L, tmp):
    print(f"Checking L={L}", flush=True)
    fast, dense = tmp/"fast", tmp/"dense"
    trace = tmp/"row_draws.csv"
    records = {}
    replays = {}
    for label in GEOMS:
        n, seed, grid = design(L, label, False)
        target = tmp/"replay.csv"
        simulate(fast, target, L, label, n, seed, grid,
                 trace if label == "row" else None)
        archive = BASE/"data"/filename(L, label, False)
        assert target.read_bytes() == archive.read_bytes(), (archive, "replay differed")
        replays[label] = n*len(grid)
        with archive.open() as f:
            records[label] = list(csv.DictReader(f))
        # A fresh three-stress comparison. Dense variant updates even masked rows.
        a, b = tmp/"dense.csv", tmp/"optimized.csv"
        for binary, path in [(dense, a), (fast, b)]:
            simulate(binary, path, L, label, 2, 912+L, (40,55,70))
        assert a.read_bytes() == b.read_bytes(), (L, label, "dense loop differed")
        print(f"  {label}: archive and dense tests agree", flush=True)

    tau = build_tip_tau_and_slip(L)[0]
    g = eshelby_kernel(L)[0][:, 0]
    # Strictly positive off-diagonal transfers make the equilibrium test
    # meaningful for this row. No such assumption for off-row transfers.
    assert np.all(g[1:] > 0) and abs(g.sum()) < 1e-12
    px = np.arange(L)
    H = g[(px[:, None]-px[None, :]) % L]
    xs = np.loadtxt(trace, delimiter=",")
    assert xs.shape == (len(records["row"]), L)
    for j, x in enumerate(xs):
        d = float(records["row"][j]["dSigma"])
        for key, test in [("tip", straight(x, d, tau)),
                          ("row", unrestricted_row(x, d, H))]:
            saved = records[key][j]
            assert int(saved["n_total_ev"]) < 80*L
            assert test == min(int(saved["lb_final"]), L//2), (L, j, key)
    print(f"  {len(xs)} common fields: both span tests agree", flush=True)
    return dict(straight_at_crossing=straight_at_crossing(fast, tmp, L),
                replay_counts=replays, dense_vs_optimized_per_geometry=6,
                min_row_transfer=float(g[1:].min()), checked_fields=len(xs),
                tip_span_mismatches=0, row_span_mismatches=0)


def main():
    if not __debug__:
        raise RuntimeError("Run without Python -O: verification uses assertions.")
    out = {"enumeration": enumeration(), "sizes": {}}
    with tempfile.TemporaryDirectory(dir=BASE) as d:
        tmp = Path(d)
        for name, flag in [("fast", "-DCOHESIVE_TILES"), ("dense", "-DMASK_FULL_UPDATE")]:
            subprocess.run(["gcc", "-std=c99", "-O3", "-ffp-contract=off", flag,
                            BASE/"epm_sim.c", "-lm", "-o", tmp/name], check=True)
        for L in ORIGINAL:
            out["sizes"][str(L)] = verify_size(L, tmp)
    (BASE/"weibull_checks.json").write_text(json.dumps(out, indent=2)+"\n")
    print("All control checks passed.")


if __name__ == "__main__":
    main()

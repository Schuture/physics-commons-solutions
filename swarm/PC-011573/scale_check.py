#!/usr/bin/env python3
"""Sensitivity of the reviewed comparisons to estimating the window edges.

Apply the same packing bootstrap twice, fixing the scale at the observed mean
or estimating it again in each draw. The errors are alternatives, not additive.
"""
import argparse
import csv
import math

import numpy as np

from analyze_jam import BUNDLES, as_csv, draws, input_path, load_run, slopes, unpack
from audit import BASE, HEAD, PAIRS, close, frequencies, require
from simulate import grid


def calculate(w, pr, N, tag, sample, scales):
    a, b = map(float, tag[:-2].split("_"))
    width = math.log(b/a)
    totals, logs, fractions = [], [], []
    # Samples contain configuration indices, repeated according to multiplicity.
    # There must be no truncation by the end of any selected mode list.
    for indices, scale in zip(sample, scales):
        modes = w[indices]
        require(modes[:, -1].min() >= b*scale, "incomplete window " + tag)
        mask = (modes >= a*scale) & (modes <= b*scale)
        n = int(mask.sum())
        require(n > 0, "empty sample " + tag)
        totals.append(n)
        logs.append(np.log(modes[mask]/(a*scale)).sum()/width)
        if tag == HEAD:
            fractions.append((N*pr[indices][mask] <= 50).sum()/n)
    s = slopes(np.asarray(totals), np.asarray(logs), width)
    ok = np.isfinite(s)
    require(ok.sum() > 1, "insufficient bootstrap replicates " + tag)
    return (int(ok.sum()), np.std(s[ok], ddof=1),
            np.std(fractions, ddof=1) if fractions else None)


def rows(directory, tables, matches):
    with (tables/"refits.csv").open(encoding="utf-8", newline="") as src:
        fits = {(r["label"], r["window"]): r for r in csv.DictReader(src)}
    with (tables/"participation.csv").open(encoding="utf-8", newline="") as src:
        shares = {r["label"]: r for r in csv.DictReader(src)}
    for label, run in grid().items():
        if label not in shares:
            continue
        N, p = int(run["N"]), float(run["p_target"])
        tags = [HEAD] if p in (.1, .3) else []
        tags += [t for t, p1, p2 in PAIRS if p in (p1, p2) and (label, t) in fits]
        if not tags:
            continue
        avg, w, pr, _ = load_run(directory, run)
        cfg = unpack(input_path(directory, label, "cfg"))
        values = np.array([[float(c[k]) for k in ("phi", "K", "G", "dZ")]
                           for c in cfg if c["stable"] == "1"])
        for tag in tags:
            key = tag[-2:]
            sample = draws(len(w), key)
            fixed = np.full(len(sample), avg[key])
            means = values[sample].mean(axis=1)
            moving = ([frequencies(N, phi, K, G)[0] for phi, K, G, _ in means]
                      if tag == HEAD else means[:, 3])
            a, s0, f0 = calculate(w, pr, N, tag, sample, fixed)
            b, s1, f1 = calculate(w, pr, N, tag, sample, moving)
            close(s0, float(fits[label, tag]["se"]), label+" fixed slope SE", 1e-7)
            if tag == HEAD:
                close(f0, float(shares[label]["se_fraction_le_50"]),
                      label+" fixed fraction SE", 1e-7)
            yield dict(label=label, window=tag, archive_match=matches,
                       s=float(fits[label, tag]["s"]), draws=len(sample), used_fixed=a,
                       used_reestimated=b, se_s_fixed=s0, se_s_reestimated=s1,
                       se_share_fixed=f0, se_share_reestimated=f1)


def contrasts(table):
    """Combine errors of independent pressure runs, as in section 4."""
    design = grid()
    by_run = {(int(design[r["label"]]["N"]), float(design[r["label"]]["p_target"]),
               r["window"]): r for r in table}
    for N in sorted({key[0] for key in by_run}):
        for tag, p, q in PAIRS:
            if (N, p, tag) not in by_run or (N, q, tag) not in by_run:
                continue
            first, second = by_run[N, p, tag], by_run[N, q, tag]
            fixed, moving = (math.hypot(first[key], second[key])
                             for key in ("se_s_fixed", "se_s_reestimated"))
            print(f"Replay N={N}, {tag}, p={p:g} minus {q:g}. "
                  f"Difference {first['s']-second['s']:.4f}, SE with fixed "
                  f"scale {fixed:.4f}, re-estimated scale {moving:.4f}.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true", help="regenerate scale_check.csv")
    args = ap.parse_args()
    table = [r for group in BUNDLES for r in rows(*group)]
    output = as_csv(table)
    dest = BASE / "scale_check.csv"
    if args.write:
        dest.write_text(output, encoding="utf-8")
    require(output == dest.read_text(encoding="utf-8"), "scale_check.csv is stale")
    print(output, end="")
    contrasts(table)

#!/usr/bin/env python3
"""Audit the posted pooled estimates and their bootstrap errors.

The pooled resampling script was missing from the submission. The convention
here was inferred by comparing candidate procedures with the archived results.
It is used only for this retrospective check. See analyze.py for the revised
bootstrap, which holds the number of parents from each system size fixed.
"""

import argparse
import json
from pathlib import Path

from analyze import columns, fit, from_means, interval, write_csv, TARGETS, POTS
import numpy as np

ROOT = Path(__file__).resolve().parent


def read_taper(data, history, pot):
    # Lexicographic sorting of the size and parent strings, including empty parents.
    parents = {}
    all_u = []
    for n in (256, 1024):
        prefix = f"N{n}_{pot}_T01"
        meta = history["runs"][prefix]
        modes = columns(data / (prefix + "_modes.csv.gz"))
        u = modes["omega"] / meta["wD"]
        all_u.append(u)
        for pid in range(meta["n_parents"]):
            parents[(str(n), str(pid))] = u[(modes["pid"] == pid) & (n * modes["pr"] > 2)]
    return np.concatenate(all_u), [parents[k] for k in sorted(parents)]


def replay(groups, all_u, a, b, target):
    pooled = fit(np.concatenate(groups), a, b, target)
    all_fit = fit(all_u, a, b)
    P = len(groups)
    rng = np.random.default_rng(9)
    draws = rng.integers(0, P, size=(500, P))
    logs = [np.log(u[(u >= a) & (u <= b)] / b) for u in groups]
    n = np.array([len(x) for x in logs])
    t = np.array([x.sum() for x in logs])
    count = n[draws].sum(axis=1)
    assert count.min() >= 20
    boot = interval(from_means(t[draws].sum(axis=1) / count, a, b))
    return dict(
        n_eps1=pooled["n"],
        s_eps1=pooled["s"],
        s_unfilt=all_fit["s"],
        ks=pooled["ks"],
        d2ll_vs_ghet=pooled["LR_vs_ghet"],
        d2ll_vs_4=pooled["LR_vs_4"],
        se_eps1=boot["se"],
        ci95=boot["ci95"],
    )


def audit(data, output):
    history = json.loads((ROOT / "original_fits.json").read_text())
    results = []
    max_err = {"s_eps1": 0.0, "se_eps1": 0.0, "ci95": 0.0}
    for pot in POTS:
        all_u, groups = read_taper(data, history, pot)
        for window, archive in history["pooled"][pot].items():
            a, b = map(float, window.removesuffix("wD").split("_"))
            fitted = replay(groups, all_u, a, b, TARGETS[pot])
            for key, value in fitted.items():
                error = float(np.max(np.abs(np.asarray(value) - archive[key])))
                # The original scalar root solver used a coarser tolerance for bootstrap draws.
                tolerance = 1.0e-7 if key in ("se_eps1", "ci95") else 1.0e-8
                if not error < tolerance:
                    raise ValueError((pot, window, key, value, archive[key]))
                if key in max_err:
                    max_err[key] = max(max_err[key], error)
            lo, hi = fitted.pop("ci95")
            results.append(dict(pot=pot, lo=a, hi=b, **fitted, ci_low=lo, ci_high=hi))
            print(
                f"{pot:4} {window} n={fitted['n_eps1']:4} s={fitted['s_eps1']:.6f} "
                f"SE={fitted['se_eps1']:.6f} CI=[{lo:.6f},{hi:.6f}]"
            )
    write_csv(output, results)
    print(f"PASS: {len(results)} historical pools. Maximum absolute discrepancies")
    for k, v in max_err.items():
        print(f"{k}: {v:.3g}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ROOT / "data")
    p.add_argument("--output", type=Path, default=ROOT / "replayed_fits.csv")
    args = p.parse_args()
    audit(args.data, args.output)

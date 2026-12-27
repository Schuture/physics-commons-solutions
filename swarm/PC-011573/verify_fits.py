#!/usr/bin/env python3
"""Optional cross-check of the conditional exponent solver using SciPy."""
import csv
import gzip
import json
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar

from analyze_jam import BUNDLES, load_run, slopes
from simulate import grid
from audit import BASE, require


def check_inversion():
    tested = 0
    for lo, hi in ((.02,.06), (.05,.12), (.05,.15), (.03,.08)):
        width = math.log(hi/lo)
        for exponent in (-.95, 0, 1, 3.7, 4, 15, 24):
            # Integrate in the original variable instead of assuming the
            # closed form of the mean log used by the bisection solver.
            norm = quad(lambda x: (x/hi)**exponent, lo, hi)[0]
            val = quad(lambda x: math.log(x/lo)/width*(x/hi)**exponent, lo, hi)[0]
            recovered = slopes(np.array([100]), np.array([100*val/norm]), width)[0]
            require(abs(recovered-exponent) < 1e-7, "Truncated-density inversion")
            tested += 1
    print(f"Numerical integration checks passed for {tested} interval/exponent pairs.")


def check_refits(directory, tables, matches):
    archive = json.loads((BASE/"summary.json").read_text(encoding="utf-8"))
    refs = {r["label"]: r for r in archive["runs"]}
    with (tables/"refits.csv").open(encoding="utf-8", newline="") as stream:
        fits = list(csv.DictReader(stream))
    discrepancies = []
    for name in sorted({f["label"] for f in fits}):
        scales = refs[name] if matches else load_run(directory, grid()[name])[0]
        with gzip.open(directory/f"{name}_modes.csv.gz", "rt", encoding="ascii") as src:
            w = [float(m["omega"]) for m in csv.DictReader(src)]
        for f in fits:
            if f["label"] != name or not f["s"]:
                continue
            tag = f["window"]
            scale = scales[tag[-2:]]
            lo, hi = (float(v)*scale for v in tag[:-2].split("_"))
            x = [v for v in w if lo <= v <= hi]
            require(len(x) == int(f["n"]), f"{name} {tag} sample")
            mean_log_w = math.fsum(math.log(v) for v in x)/len(x)

            # Direct minimization of the per-mode negative log likelihood.
            def loss(s):
                return math.log((hi**(1+s)-lo**(1+s))/(1+s))-s*mean_log_w

            res = minimize_scalar(loss, bounds=(-.98, 25.), method="bounded",
                                  options={"xatol": 1e-11})
            difference = abs(res.x-float(f["s"]))
            require(res.success and difference < 1e-5, f"{name} {tag} fit")
            discrepancies.append(difference)
    print(f"{directory.name}: direct likelihood fits checked for {len(discrepancies)} windows. "
          f"Max absolute deviation from refits.csv = {max(discrepancies):.3g}.")


if __name__ == "__main__":
    check_inversion()
    for group in BUNDLES:
        check_refits(*group)

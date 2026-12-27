#!/usr/bin/env python3
"""Can the archived totals be reached simply by appending more attempts?

Certificate for the two differing ensembles under the posted definitions.
The test assumes the retained rows so far are unchanged, and the reported
means are arithmetic means over retained rows. It does not identify a cause.
"""
import csv
import gzip
import json
import math

from audit import BASE, require


def data(name):
    archive = json.loads((BASE/"summary.json").read_text(encoding="utf-8"))
    r = next(r for r in archive["runs"] if r["label"] == name)
    with gzip.open(BASE/"replay_difference"/(name+"_cfg.csv.gz"), "rt") as src:
        replay = [v for v in csv.DictReader(src) if v["stable"] == "1"]

    def residual(field):
        return r["n_stable"]*r[field] - math.fsum(float(v[field]) for v in replay)

    return r, r["n_stable"] - len(replay), residual


def main():
    # If further attempts were the only difference, each additional retained
    # row would have a positive shear modulus.
    r, missing, residual = data("N256_p1e-4")
    total_G = residual("G")
    require(missing == 3 and total_G < -1e-6, "G comparison")
    print(f"N=256: {missing} extra retained rows would need sum G = {total_G:.9f} < 0.")

    # dZ - dZ_raw = 6/N_nr in each extra row (jam3d.cpp). With at most
    # N particles this is at least 6/N. Keep the recorded replay rows
    # unchanged. Allow 1e-7 absolute error per field per added row for
    # 10 significant digits (coordination magnitude below 1000), and
    # 1e-8 on the aggregate difference for floating point summation.
    r, missing, residual = data("N512_p1e-5")
    required = residual("dZ") - residual("dZ_raw")
    minimum = missing*6/r["N"]
    allowance = 2*missing*1e-7 + 1e-8
    require(missing == 2 and required + allowance < minimum, "coordination comparison")
    print(f"N=512: {missing} extra retained rows would need sum(dZ - dZ_raw) "
          f"= {required:.10f}. Even adding {allowance:.2g} gives less than {minimum:.10f}.")


if __name__ == "__main__":
    main()

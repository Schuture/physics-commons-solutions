#!/usr/bin/env python3
"""Compare the independent orbit/DCT implementation with the posted FFT solver.

Requires results_review.json (regenerate with review_points.py). No numerical
answers are built into this test. Use --live for a short direct solver rerun.
"""
import argparse

from review_points import contour, direct, load, save
from reduced_kernel import Kernel


def compare(row, live=False):
    fs = contour(row["hartree"], **row["pair_grid"])
    kernel = Kernel(fs)
    static_error = max(abs(kernel.static(int(m)) - ev)
                       for m, ev in row["lam0_by_m"].items())
    ref = list(row["g0"].values()) + [row["four_g0_over_n"]]
    ref += row["temperatures"] + row["extra_temperatures"]
    if row["n"] == 20:
        ref += [row["g0_cap220"], row["four_g0_over_n_cap220"]]
    if live:
        ref = [direct(fs), direct(fs, T=1.0, cap=280)]
    checks = []
    for x in ref:
        val = kernel.solve(T=x["T_K"], g=x["g"], m=x["m"], cap=x["cap"],
                           cutoff=x["target"])
        assert val["Nh"] == x["Nh"] and 2 * val["M_odd"] == x["M"]
        assert abs(val["Lambda_actual_over_O0"] - x["Lambda_actual_over_O0"]) < 1.e-10
        checks.append(dict(reference=x["mu_Z"], reduced=val["mu_Z"],
                           difference=abs(val["mu_Z"] - x["mu_Z"]),
                           residual=val["residual"]))
    delta = max(c["difference"] for c in checks)
    maxres = max(c["residual"] for c in checks)
    assert static_error < 1.e-9 and delta < 1.e-6
    return dict(n=row["n"], D0=row["D0"], ne=row["ne"], comparisons=len(checks),
                max_abs_static=static_error, max_abs_dynamic=delta, max_residual=maxres)


def check_geometry():
    """Check the trial-state limits and reversal identity away from r=1."""
    import numpy as np
    from swmc_hartree import chiral_analytic_Bk2 as curvature
    for n in (4, 9, 20, 40):
        assert abs(curvature(n, 1.) - (n*n - 1)/6) < 1.e-10
        r = np.array([.1, .5, .95, .99999])
        np.testing.assert_allclose(curvature(n, r), curvature(n, 1./r), rtol=1.e-12)
        assert curvature(n, 0.) == 0.
    np.testing.assert_allclose(curvature(200, [.1, .5, .8]),
                               curvature(None, [.1, .5, .8]), rtol=1.e-12)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--live", action="store_true",
                   help="run both solvers now at n=9, two temperatures")
    args = p.parse_args()
    check_geometry()
    data = load("results_review.json")
    if args.live:
        print(compare(next(r for r in data["table"] if r["n"] == 9), live=True))
        return
    checks = []
    for r in data["table"] + data["density"] + [data["audit"]]:
        checks.append(compare(r))
        print(checks[-1], flush=True)
    summary = {k: max(x[k] for x in checks)
               for k in ("max_abs_static", "max_abs_dynamic", "max_residual")}
    summary["comparisons"] = sum(x["comparisons"] for x in checks)
    print(summary)
    save("results_reduction.json", dict(summary=summary, points=checks))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Internal consistency checks for PC-005690. Run via run_all.sh.

The tolerances here are regression tests, not rigorous error budgets.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import ive

DATA = Path(__file__).resolve().parent / "data"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load(path):
    with path.open(encoding="utf-8") as f:
        return json.load(f)


def compare(x, y, name):
    """Agreement of archived postprocessing with recomputation from the same rows."""
    if isinstance(x, dict):
        require(isinstance(y, dict) and x.keys() == y.keys(), name + " keys differ")
        for k in x:
            compare(x[k], y[k], name + "/" + k)
    elif isinstance(x, list):
        require(isinstance(y, list) and len(x) == len(y), name + " length differs")
        for i, a in enumerate(x):
            compare(a, y[i], name + "/" + str(i))
    elif isinstance(x, float):
        # Only C1_step_estimate is the floating-point location of a flat maximum.
        tol = 1.e-7 if name.endswith("/C1_step_estimate") else 2.e-10
        require(math.isclose(x, y, rel_tol=1.e-10, abs_tol=tol), f"{name}: {x} vs {y}")
    else:
        require(x == y, name + " differs")


def pure_two(t):
    # GOE with off-diagonal variance 2/N, limiting radius 2 sqrt(2).
    # The normalization is Z(t)=I_1(2 sqrt(2)t)/(sqrt(2)t).
    # Exponentials cancel in Z(t)/sqrt(Z(2t)) and Z'(2t)/Z(2t).
    w = math.sqrt(2)
    z = lambda x: ive(1, 2*w*x)/(w*x)
    return float(z(t)/np.sqrt(z(2*t))), float(-w*ive(2, 4*w*t)/ive(1, 4*w*t))


def short_test(folder, extended=False):
    short = folder / "short"

    def endpoint(name, target):
        arr = np.loadtxt(short / (name+".dat"))
        require(np.isfinite(arr).all() and arr[-1, 0] == target, "Short run failed: "+name)
        print(f"{name:17s} Q={arr[-1,1]:.9f} R={arr[-1,2]:.9f} E={arr[-1,4]:.10f}")
        return arr[-1]

    fast = endpoint("fast_t20", 20)
    coarse = endpoint("unif_dt025", 20)
    two = endpoint("smoke_p2_inf", 100)
    mixed = endpoint("smoke_p23_106", 1000)
    require(abs(coarse[1]-fast[1]) < 0.003 and abs(coarse[4]-fast[4]) < 0.003,
            "Uniform versus mapped solver mismatch")
    true_q, true_E = pure_two(100)
    require(abs(two[1]-two[2]) < 1e-11 and abs(two[4]-true_E) < .001
            and abs(two[1]-true_q) < .001, "Pure p=2 benchmark failed")
    require(abs(mixed[6]) < 1.e-3, "Volterra residual exceeds smoke tolerance")
    if extended:
        rough = endpoint("unif_dt05", 20)
        fine = endpoint("unif_dt0125", 20)
        ratio = (rough[4]-coarse[4])/(coarse[4]-fine[4])
        extrapolated = (4*fine[4]-coarse[4])/3
        require(2.5 < ratio < 5.5 and abs(fine[4]-fast[4]) < abs(coarse[4]-fast[4]),
                "Uniform refinement check failed")
        print(f"Uniform energy refinement ratio {ratio:.6f}, extrapolated E {extrapolated:.10f}, "
              f"absolute difference from fast {abs(extrapolated-fast[4]):.4g}")
    print("SHORT_OK" if extended else "SMOKE_OK")


def verify(folder, mode):
    if mode == "archive":
        for name in ["theory_table.json", "step_bounds.json", "moment_tests.json", "summary.json"]:
            compare(load(DATA/name), load(folder/name), name)
    theory = load(folder/"theory_table.json")
    brackets = load(folder/"step_bounds.json")
    table = {(r["p"], r["s"], r["lam"]): r for r in theory}
    for row in brackets:
        m = table[row["p"], row["s"], float(row["lam"])]
        require(float(row["lower"]) < m["T_nogo_M1"] < float(row["upper"]),
                "Step maximum outside rational enclosure")
    print(f"{len(brackets)} step enclosures cross-checked against scalar estimates.")
    tests = load(folder/"moment_tests.json")
    require(len(tests) == 15, "Missing constructed profiles")
    summary = load(folder/"summary.json")
    runs = summary["runs"]
    profiles = summary["profiles"]

    q, energy = pure_two(1e4)
    bench = runs["bench_p2_inf"]
    print(f"Pure p=2 benchmark, t=1e4. Exact Q={q:.10g}, E={energy:.10f}. "
          f"Absolute errors {abs(bench['C0']-q):.5g}, {abs(bench['E']-energy):.5g}.")
    require(bench["max_initial_identity_error"] < 1.e-11 and
            abs(bench["E"]-energy) < 5.e-5 and abs(bench["C0"]-q) < 5.e-5,
            "Pure p=2 check failed")
    for name, prof in profiles.items():
        require(prof["moment_error"] < 1e-10, "Moment check failed for "+name)
        if prof["trace"]:
            require(max(prof["trace_discrepancies"].values()) < 1e-9,
                    "Trace reconstruction failed for "+name)
    print(f"{len(profiles)} profiles, {sum(p['trace'] is not None for p in profiles.values())} "
          "with matched traces.")
    grid_pairs = [
        ("p23_106_N192_du04", "p23_106_N256_du04"),
        ("p23_106_N160_du0.035", "p23_106_N160_du0.02"),
        ("p25_096_N192_du04", "p25_096_N256_du04"),
        ("p25_096_N128_du04", "p25_096_N128_du02"),
    ]
    if mode in ("archive", "full"):
        for name, target in grid_pairs:
            first, last = runs[name], runs[target]
            require(first["gap"] > 0 and last["gap"] > 0, "Threshold sign changed")
            print(f"{name} to {target}   |dQ|={abs(first['C0']-last['C0']):.6g}, "
                  f"|dE|={abs(first['E']-last['E']):.6g}, gap={last['gap']:.7g}")
        short_test(DATA if mode == "archive" else folder, True)
    print("AUDIT_OK" if mode == "archive" else "REPRO_OK")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    modes = parser.add_mutually_exclusive_group(required=True)
    for name in ["archive", "smoke", "short", "key", "full"]:
        modes.add_argument("--"+name, action="store_const", dest="mode", const=name)
    args = parser.parse_args()
    if args.mode in ("short", "smoke"):
        short_test(args.folder, args.mode == "short")
    else:
        verify(args.folder, args.mode)


if __name__ == "__main__":
    main()

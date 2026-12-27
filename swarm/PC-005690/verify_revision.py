#!/usr/bin/env python3
"""Internal consistency checks for PC-005690. Run via run_all.sh.

The tolerances here are regression tests, not rigorous error budgets.
"""
import argparse
from fractions import Fraction as F
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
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
        q_ratio = (rough[1]-coarse[1])/(coarse[1]-fine[1])
        extrapolated = (4*fine[4]-coarse[4])/3
        q_extrap = (4*fine[1]-coarse[1])/3
        require(2.5 < ratio < 5.5 and 2.5 < q_ratio < 5.5
                and abs(fine[4]-fast[4]) < abs(coarse[4]-fast[4])
                and abs(fine[1]-fast[1]) < abs(coarse[1]-fast[1]),
                "Uniform refinement check failed")
        print(f"Uniform refinement ratios: E={ratio:.6f} (extrap {extrapolated:.10f}, |dE|={abs(extrapolated-fast[4]):.4g}), "
              f"Q={q_ratio:.6f} (extrap {q_extrap:.10f}, |dQ|={abs(q_extrap-fast[1]):.4g})")
    print("SHORT_OK" if extended else "SMOKE_OK")


def check_p2_stability(theory):
    """Verify marginal stability chi_W <= 1/sqrt(2*lam) and 2*lam*chi_W <= sqrt(2*lam) for p=2."""
    # Exact rational check of the 1-RSB algebraic identity across s and lambda:
    # f'(1)^2 - 2*lam*f''(1) = s*(1 - lam)*(s - 3*(s - 2)*lam).
    checked = 0
    for s in (3, 4, 5, 6, 7, 9, 12):
        lam_1_1F = F(s, 3 * (s - 2))
        samples = [F(k, 24) for k in range(1, 24)]
        if lam_1_1F < 1:
            samples.append(lam_1_1F)
        for lam in samples:
            fp1 = 2 * lam + s * (1 - lam)
            fpp1 = 2 * lam + s * (s - 1) * (1 - lam)
            diff = fp1 * fp1 - 2 * lam * fpp1
            expected = s * (1 - lam) * (s - 3 * (s - 2) * lam)
            require(diff == expected, f"p=2 1-RSB identity failed at s={s}, lam={lam}")
            if lam < lam_1_1F:
                require(diff > 0, f"Expected strict chi_W < 1/sqrt(2*lam) at s={s}, lam={lam}")
            elif lam == lam_1_1F:
                require(diff == 0, f"Expected equality at 1-RSB boundary s={s}, lam={lam}")
            else:
                require(diff < 0, f"Expected 1-RSB instability above boundary s={s}, lam={lam}")
            checked += 1
    p2_rows = [r for r in theory if r["p"] == 2]
    for r in p2_rows:
        lam = r["lam"]
        t_pm = math.sqrt(2.0 * lam)
        chi_bound = 1.0 / t_pm
        require(r["chi_W"] <= chi_bound + 1e-12, f"chi_W exceeds 1/sqrt(2*lam) for {r}")
        require(r["T_lin"] <= t_pm + 1e-12, f"T_lin exceeds sqrt(2*lam) for {r}")
        require(t_pm <= r["T_K"] + 1e-12 <= r["T_d"] + 2e-12, f"sqrt(2*lam) > T_K or T_d for {r}")
        if r["phase_Tinf"] == "1RSB" and lam < r["lam_1_1F"] - 1e-12:
            require(r["T_lin"] < t_pm - 1e-12, f"Expected strict T_lin < sqrt(2*lam) for {r}")
        else:
            require(abs(r["chi_W"] - chi_bound) < 1e-12 and abs(r["T_lin"] - t_pm) < 1e-12,
                    f"Expected T_lin == sqrt(2*lam) in continuous weak phase for {r}")
            # Independent quadrature check of F[0], H[0], Eqs. (A.11) and (A.15) (arXiv:2608.20623).
            s = r["s"]
            a1 = r["a1_star"]
            fp = lambda c: 2.0 * lam * c + s * (1.0 - lam) * c ** (s - 1)
            fpp = lambda c: 2.0 * lam + s * (s - 1) * (1.0 - lam) * c ** (s - 2)
            fppp = lambda c: s * (s - 1) * (s - 2) * (1.0 - lam) * c ** (s - 3)
            w = math.sqrt(fpp(1.0))
            F_cont, _ = quad(lambda c: fppp(c) / (2.0 * fpp(c) ** 1.5), 0.0, a1, epsabs=1e-13, epsrel=1e-13)
            H_cont, _ = quad(lambda c: fppp(c) / (2.0 * math.sqrt(fpp(c))), 0.0, a1, epsabs=1e-13, epsrel=1e-13)
            X1 = r["X1"]
            F0 = -(F_cont + X1 * (1.0 - a1))
            H0 = -(H_cont + X1 * (fp(1.0) - fp(a1)))
            chi_int = 1.0 / w - F0
            res_A11 = -w * F0 + H0 / w - H0 * F0
            res_A15 = -w + 2.0 * lam / w - H0 - 2.0 * lam * F0
            require(abs(chi_int - chi_bound) < 1e-11 and abs(res_A11) < 1e-11 and abs(res_A15) < 1e-11,
                    f"Continuous weak-phase quadrature check failed for {r}")
    print(f"{len(p2_rows)} p=2 rows and {checked} exact rational cases satisfy chi_W <= 1/sqrt(2*lam) "
          "and 2*lam*chi_W <= sqrt(2*lam) <= T_K <= T_d.")


def verify(folder, mode):
    if mode == "archive":
        for name in ["theory_table.json", "step_bounds.json", "moment_tests.json", "summary.json"]:
            compare(load(DATA/name), load(folder/name), name)
    theory = load(folder/"theory_table.json")
    check_p2_stability(theory)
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
        data_path = DATA if mode == "archive" else folder
        reference_grid = np.loadtxt(data_path/"profiles"/"p23_106_1e6_profile.txt", usecols=0)
        for name in ("p23_106_1e4_N160_scale100", "p23_106_1e5_N160_scale10"):
            grid = np.loadtxt(data_path/"profiles"/(name+"_profile.txt"), usecols=0)
            require(np.array_equal(reference_grid, grid), "Different theta nodes for "+name)
            print(f"{name} uses all {len(grid)} theta nodes of the t=1e6 run.")
            if mode == "archive":
                # The final step is shortened to hit the requested output time.
                prefix = np.loadtxt(DATA/"runs"/(name+".dat"))[:-1]
                longest = np.loadtxt(DATA/"runs"/"p23_106_1e6.dat")
                require(np.array_equal(prefix, longest[:len(prefix)]), "Trace prefix "+name)
                print(f"All {len(prefix)} printed rows before the endpoint agree.")
        for name, target in grid_pairs:
            first, last = runs[name], runs[target]
            require(first["gap"] > 0 and last["gap"] > 0, "Threshold sign changed")
            print(f"{name} to {target}   |dQ|={abs(first['C0']-last['C0']):.6g}, "
                  f"|dE|={abs(first['E']-last['E']):.6g}, gap={last['gap']:.7g}")
        print("Matched response diagnostics from Section 3.3")
        print("trace                         u_cross      S       S_trap     integral[0,1]   "
              "radial/p     s term/p")
        for prof in profiles.values():
            tag = prof["trace"]
            if not tag or "response_below_step" not in prof:
                continue
            require(0 < prof["step_crossing_time"] < prof["t"], "Crossing time "+tag)
            require(abs(prof["raw_gap"]-prof["radial_term"]-prof["s_term"]) < 1.e-10,
                    "Finite-time decomposition failed for "+tag)
            print(f"{tag:26s} {prof['step_crossing_time']:9.5f} "
                  f"{prof['response_below_step']:10.8f} "
                  f"{prof['response_below_step_trap']:10.8f} "
                  f"{prof['response_before_one']:12.8f} "
                  f"{prof['radial_term']:13.8f} {prof['s_term']:12.8f}")
        short_test(data_path, True)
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

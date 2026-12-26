"""Check the published results without importing the cycling time stepper.

Use the recorded conductances for an independent quadrature of the stress
history. This check is specific to the Si endpoint grid in Sec. 5. It also
checks units, summaries, fixed-endpoint controls and result.json.
"""

from __future__ import annotations

import csv
import json
import math
from collections import defaultdict
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import exp1

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
TC, TH = 233.15, 358.15
RAMP_RATE = (TH - TC) / 900
E, Y, DF = 78e9, 12e6, 2e-6
B = E * 20.8e-6  # thermal loading magnitude in Pa/K
R = 8.314462618
A = 40e3 / R
D, OMEGA = 4e-16, 1.7e-5
NODE, WEIGHT = np.polynomial.legendre.leggauss(8)
NODE, WEIGHT = (NODE + 1) * 0.5, WEIGHT * 0.5


def reference_nm(n, a, b, G, critical):
    """Length from a continuous ramp using SI inputs and the given conductance.

    During active, uncapped motion the positive drive s obeys
      ds/du = sign*B - k(T)*s/RAMP_RATE,     k(T) = C*exp(-A/T)/T,
    where u is the absolute temperature change, sign = +1 on heating
    and -1 on cooling. exp1(A/T) is an antiderivative of exp(-A/T)/T.
    Solve for the two events with the integrating factor, using 8-point
    Gauss-Legendre quadrature only for the forcing term.
    """
    cap = Y - critical
    if cap <= 1e-7:  # equality at the yield surface to within 0.1 microPa
        return 0.0
    C = E * OMEGA * G * D * math.exp(A / 298) / (R * b**2)
    rate_hot = C * math.exp(-A / TH) / TH
    # k increases throughout this temperature interval. After the first
    # crossing the loading dominates relaxation up to the hot dwell.
    if B <= cap * rate_hot / RAMP_RATE:
        raise ArithmeticError("Yield during the heating ramp needs a different event sequence")
    start = TC + ((Y if n > 1 else 0) + critical) / B
    s_hot = cap * math.exp(-900.0 * rate_hot)

    def event(delta, start_T, sign, initial, target):
        end_T = start_T + sign * delta
        v = sign * C / RAMP_RATE
        z = exp1(A / end_T)
        atten = math.exp(-v * (z - exp1(A / start_T)))
        tail = v * (z - exp1(A / (start_T + sign * NODE * delta)))
        integral = delta * float(WEIGHT @ np.exp(-tail))
        return initial * atten + sign * B * integral - target

    up = brentq(event, 0.0, TH - start, args=(start, 1, 0.0, cap), xtol=1e-13)
    down = brentq(event, 0.0, TH - TC, args=(TH, -1, s_hot, 0.0), xtol=1e-13)
    if B * (TH - TC - down) < Y + critical:
        raise ArithmeticError("Cooling did not restore tensile yield")
    # Integral of k*s over the four active intervals, in Pa:
    # (B*up - cap) + cap*J + (cap - s_hot) + (s_hot - B*down).
    J = C / RAMP_RATE * (exp1(A / TH) - exp1(A / (start + up)))
    equivalent = B * (up - down) + cap * J
    return 2 * b**2 * DF / (E * a**2) * equivalent * 1e9


def read_csv(name):
    with (DATA / name).open(newline="") as f:
        return list(csv.DictReader(f))


def key(row):
    return tuple(float(row[k]) for k in ("b_um", "a_end_over_a0", "phi_end_over_pi"))


def require(condition, context):
    if not condition:
        raise ValueError(context)


def close(actual, expected, eps=2e-11):
    if not math.isclose(float(actual), float(expected), rel_tol=eps, abs_tol=1e-24):
        raise ValueError(f"Values differ: {actual} and {expected}")


def check_endpoints(result):
    spec = result["endpoint_sensitivity"]
    expected = set(product(spec["b_um"], spec["a_end_over_a0"], spec["phi_end_over_pi"]))
    grid_rows = read_csv("endpoint_sensitivity.csv")
    grid = {key(row): row for row in grid_rows}
    cases = defaultdict(list)
    for row in read_csv("endpoint_cycles.csv"):
        cases[key(row)].append(row)
    require(set(cases) == set(grid) == expected and len(grid_rows) == 48, "Endpoint grid")
    worst = np.zeros(3)
    for (b, r, p), rows in cases.items():
        summary = grid[b, r, p]
        require([int(row["n"]) for row in rows] == list(range(1, 251)), "Cycle indices")
        observed, reference = [], []
        for n, row in enumerate(rows, 1):
            x = (n - 1) / 249
            a = 2e-6 * ((1 - x) + r * x)
            critical = (2 * DF * (1 - p*x) * 1e6 + 2 * 2.0) / a
            close(row["a_um"], a * 1e6)
            close(row["phi_over_pi"], p*x)
            close(row["sigma_crit_MPa"], critical * 1e-6)
            G = float(row["G"])
            require(G > 0, "Conductance")
            if p*x == 0:
                close(G, 1 / math.log(b * 1e-6 / a))
            observed.append(float(row["dL_nm"]))
            close(row["L_um"], math.fsum(observed) / 1000)
            reference.append(reference_nm(n, a, b / 1e6, G, critical))
        v, ref = np.array(observed), np.array(reference)
        require(np.array_equal(v > 0, ref > 0) and min(v) >= 0, "Arrest condition")
        require(np.argmax(v) == np.argmax(ref) == int(summary["n_peak"])-1, "Peak cycle")
        stop = next((str(n) for n, dl in enumerate(v, 1) if dl == 0), ">250")
        require(summary["n_arrest"] == stop, "First zero increment")
        for col, value in [("dL_1_nm", v[0]), ("dL_250_nm", v[-1]), ("L_250_um", v.sum()/1000),
                           ("dL_peak_nm", max(v)), ("sigma_crit_250_MPa", critical/1e6)]:
            close(summary[col], value)
        diff = [abs(max(v) / max(ref)-1), abs(v.sum()/ref.sum()-1), max(abs(v-ref))]
        worst = np.maximum(worst, diff)
        if r == 0.15 and p == 0.98:
            print(f"b={b:g} um, continuous ramps: {max(ref):.5f} nm "
                  f"at cycle {np.argmax(ref)+1}, total {ref.sum()/1000:.6f} um")
    require(np.all(worst < [1e-4, 1e-4, 0.02]), "Time integration vs continuous ramps")
    print(f"48 linear histories, 12000 increments. Largest differences from quadrature: "
          f"peak {worst[0]:.4g} relative, total {worst[1]:.4g} relative, "
          f"individual increment {worst[2]:.6f} nm")
    return grid


def check_summaries(result, grid):
    cyc = json.loads((DATA / "thermal_cycling_results.json").read_text())
    headline = result["headline_cycling"]
    for output in headline["results"] + result["endpoint_sensitivity"]["examples"]:
        row = grid[key({**headline, **output})]
        for field, digits in (("dL_1_nm", 1), ("dL_peak_nm", 1), ("L_250_um", 2),
                              ("n_peak", 0), ("n_arrest", 0)):
            if field in output:
                close(output[field], round(float(row[field]), digits))
    for output in headline["results"]:
        name = "sparse" if output["b_um"] == 100 else "dense"
        params = cyc["parameters"][name + "_coupled_lin_L"]
        for field in params.keys() & headline.keys():
            if isinstance(params[field], str):
                require(params[field] == headline[field], field)
            else:
                close(params[field], headline[field])
        require(params["ell_mode"] == "fixed_df" and params["conductance_model"] == "laplace"
                and not params["friction_on_full_area"] and params["oxide_on_full_perimeter"],
                "Headline geometry or transport")
    timing = read_csv("path_sensitivity.csv")
    require(len(timing) == 6, "Expected six timing cases")
    for row in timing:
        b, r, p = key(row)
        q = float(row["power"])
        require((r, p) == (0.15, 0.98), "Fixed endpoints")
        tag = {0.5: "dec", 1: "lin", 2: "acc"}[q]
        name = ("sparse" if b == 100 else "dense") + "_coupled_" + tag + "_L"
        tr = cyc["trajectories"][name]
        for i in range(250):
            x = (i / 249) ** q
            close(tr["a_um"][i], 2 * (1 - 0.85*x))
            close(tr["phi_over_pi"][i], 0.98*x)
        close(row["dL_peak_nm"], max(tr["dL_nm"]))
        close(row["n_peak"], np.argmax(tr["dL_nm"]) + 1)
        close(row["L_250_um"], math.fsum(tr["dL_nm"]) / 1000)
    for row in [*grid.values(), *timing]:
        base = grid[float(row["b_um"]), 0.15, 0.98]
        for k, change in (("dL_peak_nm", "peak_change_pct"), ("L_250_um", "L_250_change_pct")):
            close(row[change], 100 * (float(row[k]) / float(base[k]) - 1))
    refinement = read_csv("endpoint_refinement.csv")
    highs = {key(row): row for row in refinement if row["n_sub_seg"] == "320"}
    require(len(highs) == 8 and len(refinement) == 24, "Refinement grid")
    for row in refinement:
        ref = highs[key(row)]
        require(all(row[k] == ref[k] for k in ("n_peak", "n_arrest")), "Event cycles")
        for k, change in (("dL_peak_nm", "peak_rel_diff"), ("L_250_um", "L_250_rel_diff")):
            close(row[change], abs(float(row[k]) / float(ref[k]) - 1))
            if row["n_sub_seg"] == "80":
                close(row[k], grid[key(row)][k])
    print("Eight refinements. Maximum relative differences at 80 vs 320:",
          *(f"{max(float(row[k]) for row in refinement):.5g}"
            for k in ("peak_rel_diff", "L_250_rel_diff")))


def check_aging_and_conductance(result):
    ex = result["aging_example"]
    row = next(d for d in read_csv("rt_aging_summary.csv") if d["case"] == ex["case"])
    for field, digits in (("v_1e3s_nm_s", 4), ("L_1e6s_um", 2), ("L_3e7s_um", 2)):
        close(ex[field], round(float(row[field]), digits))
    aging = json.loads((DATA / "rt_aging_results.json").read_text())
    require(max(aging["decay_exact_check"].values()) < 1e-9, "Decay reference")
    bvp = json.loads((DATA / "bvp_verification.json").read_text())
    fine = [row for row in bvp["fem_convergence"] if row["n_base"] == 320]
    require(len(fine) == 3 and all(max(row["G_L_relerr"], row["G_P_relerr"]) < 1e-4
                                   for row in fine), "Finest graded meshes")
    fv = read_csv("polar_fvm.csv")
    peaks = [d for d in fv if d["case"].startswith("peak_") and d["nr"] == "160"]
    require(len(peaks) == 4 and max(float(d["G_L_rel_diff"]) for d in peaks) < 1e-4,
            "Finite-volume peak comparisons")
    for d in fv:
        for which, field in (("L", "G_L"), ("P", "G_P_avg")):
            diff = abs(float(d[field + "_fvm"]) / float(d[field]) - 1)
            close(d[f"G_{which}_rel_diff"], diff)
            require(float(d[f"rel_balance_{which}"]) < 1e-6, "Finite-volume balance")
    ratios = read_csv("sarobol_eq17_error.csv")
    require(len(ratios) == 96, "Gradient table")
    for row in ratios:
        a = float(row["a_over_a0"])
        require(0 < a < 1 and 0 < float(row["phi_over_pi"]) < 1, "Comparison geometry")
        close(row["L_1D_over_a0"], 3 - a)
        for variant in ("L", "P"):
            close(row[f"grad_ratio_{variant}_over_1D"], (3 - a) / float(row[f"L_eff_{variant}_over_a0"]))


if __name__ == "__main__":
    record = json.loads((HERE / "result.json").read_text())
    check_summaries(record, check_endpoints(record))
    check_aging_and_conductance(record)
    print("PASS: numerical cross-checks and result summaries")

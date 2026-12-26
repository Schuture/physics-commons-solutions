#!/usr/bin/env python3
"""Recompute finite-time diagnostics from the supplied solver traces and profiles.

Usage: python3 analyze_pc005690.py [data_directory] [--out path] [--require key|full]
An archived profile's F column uses trapezoids. All reported susceptibilities
and inferred memory terms use the solver's mapped natural-spline quadrature.
Do not infer a limiting response or temperature exponent from a finite row.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import re
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load_cases():
    with (HERE / "cases.tsv").open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    require(len({r["tag"] for r in rows}) == len(rows), "Duplicate case tag")
    for row in rows:
        for k in ("p", "s", "N"):
            row[k] = int(row[k])
        for k in ("lam", "T", "du", "tmax", "scale"):
            row[k] = float(row[k])
    return rows


def model(row):
    p, s, lam = row["p"], row["s"], row["lam"]
    beta = 0.0 if row["T"] < 0 else 1.0 / row["T"]
    f = lambda x: lam*x**p + (1-lam)*x**s
    fp = lambda x: p*lam*x**(p-1) + s*(1-lam)*x**(s-1)
    w = math.sqrt(lam*p*(p-1) + (1-lam)*s*(s-1))
    m = w/fp(1) - 1/w
    return f, fp, beta, w, m, -fp(1)/w-m


def load_trace(path, row):
    with path.open() as fh:
        header = next(fh)
    meta = dict(re.findall(r"(\w+)=(\S+)", header))
    for k, target in (("p", "p"), ("s", "s"), ("lam", "lam"), ("T", "T"),
                      ("N", "N"), ("du", "du"), ("ascale", "scale")):
        require(abs(float(meta[k])-row[target]) < 1e-8, f"{path.name}: {k} mismatch")
    arr = np.loadtxt(path, ndmin=2)
    require(len(arr) > 1 and arr.shape[1] == 7 and np.isfinite(arr).all(),
            f"{path.name}: missing or non-finite data")
    require(np.all(np.diff(arr[:, 0]) > 0), f"{path.name}: unordered time")
    t, q, r, mu, energy, F, dv = map(float, arr[-1])
    _, fp, beta, w, _, ew = model(row)
    # dv = Q - R - beta*integral R f'(Q_past). Remove it to recover (6).
    memory = q-r+beta*F*fp(q)-dv
    rec = dict(t=t, C0=q, R0=r, mu=mu, E=energy, F0=F, dV=dv,
               chi=-F, n_rows=len(arr), E_W=ew, gap=ew-energy,
               mu_minus_marginal=mu-2*w, Delta_mem=memory,
               memory_fraction=(memory+r)/q,
               max_abs_dV=float(np.abs(arr[1:, 6]).max()),
               max_printed_energy_rise=max(0., float(np.diff(arr[:, 4]).max())),
               last_energy_change=float(energy-arr[-2, 4]),
               reached_tmax=math.isclose(t, row["tmax"], rel_tol=1e-9))
    if beta == 0:
        rec["max_initial_identity_error"] = float(np.max(abs(arr[:, 1]-arr[:, 2])))
    if row["tag"].startswith("bench_"):
        keep = arr[:, 0] >= 200
        if keep.sum() >= 4:
            for j, name in ((1, "C"), (2, "R")):
                rec["slope_"+name] = float(-np.polyfit(np.log(arr[keep, 0]),
                                                       np.log(arr[keep, j]), 1)[0])
    return rec


def spline_grid(row, theta, t):
    # Reconstruct y and d theta/d y from the solver map. The grid is fixed
    # by the *target* end time, including for prematurely stopped traces.
    target = math.log(max(100.0, row["tmax"]*row["scale"]))
    alpha = brentq(lambda x: x-math.log(x)-target, 1.0, 2*target)
    y = np.linspace(-1., 1., row["N"])
    high = math.atan(math.exp(alpha))
    span = high - math.atan(math.exp(-alpha))
    expected = (high-np.arctan(np.exp(-alpha*y)))/span
    require(np.max(abs(expected-theta)) < 2e-11, "Inconsistent theta map")

    def earlier_time(z):
        return t * (high - math.atan(math.exp(-alpha*z))) / span

    return y, t*alpha/(2*span*np.cosh(alpha*y)), earlier_time


def profile(path, row, trace):
    with path.open() as fh:
        t = float(next(fh).strip().split("t=")[1].rstrip("]"))
    mat = np.loadtxt(path)
    require(mat.shape == (row["N"], 6) and np.isfinite(mat).all(), path.name)
    theta, tp, C, R, F, X = mat.T
    require(np.all(np.diff(tp) > 0) and abs(t-row["tmax"]) < 1e-7, path.name)
    require(np.max(abs(theta-tp/t)) < 2e-11, f"{path.name}: time grid")
    f, fp, beta, w, m, ew = model(row)
    p, s, lam = row["p"], row["s"], row["lam"]
    q, r = float(C[0]), float(R[0])
    y, jac, earlier_time = spline_grid(row, theta, t)

    def integrate(values):
        return float(CubicSpline(y, values*R*jac, bc_type="natural").integrate(-1, 1))

    chi = integrate(1)
    # The C++ solver clips the arguments of fp and fpp, but leaves the
    # explicit multiplier C outside fpp unmodified. Reconstruct both
    # the printed result and the raw, unclipped moment identity.
    clipped = np.clip(C, -1., 1.)
    fpp = p*(p-1)*lam*clipped**(p-2) + s*(s-1)*(1-lam)*clipped**(s-2)
    energy = -integrate(fp(clipped)) - beta*f(q)
    mu = integrate(fpp*C + fp(clipped)) + beta*q*fp(q)
    raw_energy = -integrate(fp(C)) - beta*f(q)
    radial = p*p*lam*C**(p-1) + s*s*(1-lam)*C**(s-1)
    raw_mu = integrate(radial) + beta*q*fp(q)

    # Finite-time version of (16) using the complete measure M_t. The
    # radial-reaction mismatch is retained. No stationary split is fitted.
    def A(k):
        return beta*q**k + k*integrate(C**(k-1)) - m - k/w

    ap, a_s = A(p), A(s)
    raw_gap = ew-raw_energy
    radial_term = (raw_mu-2*w)/p
    s_term = -(s-p)*(1-lam)*a_s/p
    err = max(abs(raw_gap-lam*ap-(1-lam)*a_s),
              abs(p*raw_gap-(raw_mu-2*w)+(s-p)*(1-lam)*a_s))
    require(err < 1e-10, f"{path.name}: moment identity")
    rec = dict(t=t, N=row["N"], C0=q, R0=r, chi=chi, chi_trapezoid=float(-F[0]),
               E=energy, E_W=ew, gap=ew-energy, mu=mu, X_mg=m, moment_error=err,
               max_C_overshoot=float(max(0, np.max(C)-1)), min_R=float(np.min(R)),
               E_clip_shift=energy-raw_energy, mu_clip_shift=mu-raw_mu,
               A_p=ap, A_s=a_s, mu_minus_marginal=mu-2*w,
               raw_gap=raw_gap, radial_term=radial_term, s_term=s_term,
               combined_memory_proxy=q-beta*chi*fp(q),
               trace=row["tag"] if trace else None)
    # A fixed interval has a different meaning than the moving step cutoff.
    cs = CubicSpline(y, C, bc_type="natural")
    rs = CubicSpline(y, R*jac, bc_type="natural")
    unit = brentq(lambda z: earlier_time(z)-1, -1., 1.)
    rec["response_before_one"] = float(rs.integrate(-1, unit))
    rec["C_at_one"] = float(cs(unit))
    if trace is not None:
        diffs = {key: abs(trace[key]-rec[key]) for key in ("t", "C0", "R0", "chi", "E", "mu")}
        require(max(diffs.values()) < 1e-9, f"{path.name}: trace mismatch {diffs}")
        rec["trace_discrepancies"] = diffs
        rec["Delta_mem"] = trace["Delta_mem"]
        rec["memory_fraction"] = trace["memory_fraction"]
    if 0 < q < 1 and m*q*fp(q) <= beta*q*fp(q) <= m*fp(1):
        # This is a finite-time *proxy* computed from the FFRT step.
        cut = brentq(lambda c: m*c*fp(c) - beta*q*fp(q), q, 1.)
        rec["step_C1"] = cut
        rec["step_gap"] = beta*f(q)-m*f(cut)
        rec["step_chi"] = 1/w + m*(1-cut)
        rec["step_Q_residual"] = q-beta*rec["step_chi"]*fp(q)
        # First crossing, with a separate check for a later recrossing.
        i = int(np.flatnonzero(C >= cut)[0])
        if i > 0 and np.all(C[i:] >= cut):
            ycut = brentq(lambda x: float(cs(x))-cut, y[i-1], y[i])
            rec["step_crossing_time"] = earlier_time(ycut)
            rec["response_below_step"] = float(rs.integrate(-1, ycut))
            # Sensitivity to a simpler interpolation and trapezoidal
            # integration in the original waiting-time coordinate.
            weight = (cut-C[i-1])/(C[i]-C[i-1])
            ucut = tp[i-1]+weight*(tp[i]-tp[i-1])
            rcut = R[i-1]+weight*(R[i]-R[i-1])
            area = np.dot(np.diff(tp[:i]), R[:i-1]+R[1:i])/2
            rec["response_below_step_trap"] = float(area + (ucut-tp[i-1])*(rcut+R[i-1])/2)
    # An optional shape diagnostic, restricted to the earlier 5% of t.
    # X is not sorted, so use the first upward crossing instead of searchsorted.
    early = tp < .05*t
    hits = np.flatnonzero(early & (X >= .5*m))
    rec["max_X_early"] = float(np.max(X[early]))
    if len(hits) and hits[0] > 0:
        i = hits[0]
        weight = (.5*m-X[i-1])/(X[i]-X[i-1])
        rec["C_at_half_Xmg"] = float(C[i-1]+weight*(C[i]-C[i-1]))
    return rec


def analyze(folder, required):
    out = {"runs": {}, "profiles": {}}
    cases = load_cases()
    mandatory = {"key"} if required == "key" else {"key", "grid"} if required == "full" else set()
    print("Finite-time endpoints. M/Q = (R(t,0) + Delta_mem)/C(t,0)")
    print("tag                              t       C0         E        E_W-E       dV        M/Q")
    for row in cases:
        tag = row["tag"]
        path = folder / "runs" / (tag+".dat")
        if not path.is_file():
            require(row["group"] not in mandatory, f"Missing {path.name}")
            continue
        rec = load_trace(path, row)
        require(rec["reached_tmax"] or row["group"] not in mandatory,
                f"Incomplete run {tag}")
        out["runs"][tag] = rec
        suffix = "" if rec["reached_tmax"] else " (partial)"
        print(f"{tag:27s} {rec['t']:8.2g} {rec['C0']:9.6f} {rec['E']:12.8f} "
              f"{rec['gap']:11.4g} {rec['dV']:10.3g} {rec['memory_fraction']:9.6f}{suffix}")
    print("\nFinite-time step test. S = integrated response before the predicted cut")
    print("profile                     cut      S(spline)  S(trap)     step gap      actual gap   mu-2w")
    for row in cases:
        if row["profile"] == "-":
            continue
        path = folder / "profiles" / (row["profile"]+"_profile.txt")
        if not path.is_file():
            require(row["group"] not in mandatory, f"Missing {path.name}")
            continue
        trace = out["runs"].get(row["tag"])
        rec = profile(path, row, trace)
        out["profiles"][path.name] = rec
        if "response_below_step" in rec:
            print(f"{row['profile']:26s} {rec['step_C1']:8.6f} "
                  f"{rec['response_below_step']:10.7f} {rec['response_below_step_trap']:10.7f} "
                  f"{rec['step_gap']:13.7g} {rec['gap']:13.7g} {rec['mu_minus_marginal']:11.4g}")
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", nargs="?", type=Path, default=HERE / "data")
    parser.add_argument("--out", type=Path, help="Default is DATA/summary.json")
    parser.add_argument("--require", choices=("key", "full"))
    args = parser.parse_args()
    out = analyze(args.data, args.require)
    path = args.out or args.data / "summary.json"
    with path.open("w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, allow_nan=False)
        fh.write("\n")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Analyze the matched small-conductivity runs separately from the historical fit.

Errors are across independent chain means, preserving correlations between
the two measurement windows. All lags and both normalizations are exported.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import re
from statistics import mean, stdev

from run_spacing import CHAINS, SIZES, N_WINDOWS, STEPS, setup, basename

BASE = Path(__file__).resolve().parent
LAGS = (1, 2, 4, 8, 12, 16)
PRIMARY_LAG = 8
C_A = .10232


def check(value, reference, tol, name):
    if not math.isclose(float(value), float(reference), abs_tol=tol, rel_tol=0.):
        raise ValueError(f"{name}: {value} differs from {reference}")


def read_chain(folder, n, j, pilot_depth=False):
    stem = folder / basename(n, j, pilot_depth)
    spec = setup(n, j, pilot_depth)
    A = 18./n
    text = stem.with_suffix(".txt").read_text()
    header = dict(x.split("=") for x in text.splitlines()[0].split()[1:])
    if header["mode"] != "bodeker" or header["threads"] != "1":
        raise ValueError(f"{stem.name}: mode/thread count mismatch")
    params = ("Ns", "a_g2T", "sigma_a", "dt", "tau_cool", "dt_meas", "t_meas", "n_confs")
    for key in params:
        check(header[key], spec[key], .0000051, key)
    check(header["a_Ncg2T"], A, 1e-6, "spacing")
    check(header["L_Ncg2T"], 18., 1e-6, "volume")
    check(float(header["sigma_a"])/float(header["a_Ncg2T"]), .10, 1e-6, "conductivity")
    diag = re.search(r"<E\^2>/\(a_g2T\)=(\S+) <plaq_action>=(\S+)", text)
    if diag is None:
        raise ValueError(f"{stem.name}: missing thermodynamic checks")
    windows = [[] for _ in range(N_WINDOWS)]
    with stem.with_suffix(".csv").open() as f:
        meta = dict(x.split("=") for x in f.readline().split()[1:])
        if meta["mode"] != spec["mode"] or int(meta["n_int"]) != STEPS:
            raise ValueError(f"{stem.name}: invalid trajectory header")
        for key in params:
            if key != "t_meas":
                check(meta[key], spec[key], .0000051, key)
        for row in csv.DictReader(f):
            c, i = int(row["conf"]), int(row["step"])
            if not (0 <= c < N_WINDOWS and i == len(windows[c])):
                raise ValueError(f"{stem.name}: invalid window index")
            check(float(row["t"]), i * spec["dt_meas"], 1e-8, "snapshot time")
            windows[c].append(float(row["NCS"]))
    if any(len(w) != STEPS+1 or w[0] != 0. for w in windows):
        raise ValueError(f"{stem.name}: incomplete history")
    # Check recovery of the C++ lag table including its within-chain errors.
    printed = {int(t[0]): t for t in (x.split() for x in text.splitlines()
                                     if x.strip() and not x.startswith("#"))}
    if set(printed) != set(LAGS):
        raise ValueError(f"{stem.name}: lag list mismatch")
    report = dict(seed=spec["seed"], parameters=spec, E2_norm=float(diag[1]),
                  plaq=float(diag[2]), lags={})
    for k in LAGS:
        dt = k * spec["dt_meas"]
        msd = [mean((w[i+k]-w[i])**2 for i in range(len(w)-k)) for w in windows]
        factor = (4*math.pi/spec["a_g2T"])**4 / (n**3 * dt)
        bare = mean(msd)*factor
        se = stdev(msd)/math.sqrt(len(msd))
        check(dt, printed[k][1], .000051, "lag")
        check(mean(msd), printed[k][2], .0000051, "MSD")
        check(se, printed[k][3], .0000051, "MSD error")
        check(bare, printed[k][7], .00051, "bare F")
        check(se*factor, printed[k][9], .00051, "bare F error")
        report["lags"][k] = dict(msd_windows=msd, msd=mean(msd), F_bare=bare,
                                 F=bare*(1-C_A*A)**4)
    return report


def combine(folder, n, chains):
    runs = [read_chain(folder, n, j+1) for j in range(chains)]
    spec = setup(n, 1)
    A = 18./n
    rows = []
    for k in LAGS:
        vals = [r["lags"][k]["F"] for r in runs]
        unscaled = [r["lags"][k]["F_bare"] for r in runs]
        d = k*spec["dt_meas"]
        row = dict(Ns=n, a_Ncg2T=A, L_Ncg2T=A*n, sigma_tilde=.1, chains=chains,
                   windows=chains*N_WINDOWS, dt=spec["dt"], tau_cool=spec["tau_cool"],
                   lag_steps=k, dt_lag=d, lag_Ncg2T=A*d,
                   gamma_bare=mean(unscaled), gamma_bare_err=stdev(unscaled)/math.sqrt(chains),
                   gamma_oa=mean(vals), gamma_oa_err=stdev(vals)/math.sqrt(chains),
                   omit_one_min=(sum(vals)-max(vals))/(chains-1),
                   omit_one_max=(sum(vals)-min(vals))/(chains-1),
                   E2_norm=mean(r["E2_norm"] for r in runs), plaq=mean(r["plaq"] for r in runs))
        rows.append(row)
    return runs, rows


def paired_cooling(folder, primary):
    """Same trajectories at A=1.5, with the original pilot cooling depth."""
    n = len(primary)
    for j, r in enumerate(primary, start=1):
        control = read_chain(folder, 12, j, pilot_depth=True)
        for key in ("seed", "E2_norm", "plaq"):
            check(r[key], control[key], 0., "paired " + key)
        r["pilot_depth"] = control
    rows = []
    for k in LAGS:
        shallow = [r["lags"][k]["F"] for r in primary]
        deep = [r["pilot_depth"]["lags"][k]["F"] for r in primary]
        delta = [x - y for x, y in zip(deep, shallow)]
        row = dict(Ns=12, a_Ncg2T=1.5, chains=n, lag_steps=k, lag_Ncg2T=1.5*k,
                   F_depth_0p75=mean(shallow), SE_depth_0p75=stdev(shallow)/math.sqrt(n),
                   F_depth_1p50=mean(deep), SE_depth_1p50=stdev(deep)/math.sqrt(n),
                   deep_minus_shallow=mean(delta), SE_difference=stdev(delta)/math.sqrt(n))
        rows.append(row)
        if k == PRIMARY_LAG:
            print(f"At the pilot depth F={mean(deep):.4f} +/- {stdev(deep)/math.sqrt(n):.4f}, "
                  f"paired change {mean(delta):.4f} +/- {stdev(delta)/math.sqrt(n):.4f}")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=BASE / "inputs" / "spacing")
    parser.add_argument("--output", type=Path, default=BASE)
    parser.add_argument("--chains", type=int, default=CHAINS)
    args = parser.parse_args()
    if args.chains < 2:
        raise ValueError("Need at least two independent chains")
    args.output.mkdir(parents=True, exist_ok=True)
    all_rows, results = [], {}
    for n in reversed(SIZES):
        runs, rows = combine(args.inputs, n, args.chains)
        results[n] = runs
        all_rows.extend(rows)
        row = next(r for r in rows if r["lag_steps"] == PRIMARY_LAG)
        print(f"A={row['a_Ncg2T']:.2f} Ns={n:2d} chains={args.chains} "
              f"bare F={row['gamma_bare']:.3f} +/- {row['gamma_bare_err']:.3f} "
              f"rescaled F={row['gamma_oa']:.3f} +/- {row['gamma_oa_err']:.3f} "
              f"E2={row['E2_norm']:.5f}")
    at_primary = {r["Ns"]: r for r in all_rows if r["lag_steps"] == PRIMARY_LAG}
    coarse, fine = at_primary[9], at_primary[15]
    diff = coarse["gamma_oa"] - fine["gamma_oa"]
    se_diff = math.hypot(coarse["gamma_oa_err"], fine["gamma_oa_err"])
    print(f"Coarsest minus finest rescaled F = {diff:.4f} +/- {se_diff:.4f}")
    paired = paired_cooling(args.inputs, results[12])
    for name, records in [("spacing_check.csv", all_rows), ("paired_cooling.csv", paired)]:
        with (args.output / name).open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(records)
    (args.output / "spacing_chains.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n")
    print(f"Verified all {args.chains*(len(SIZES)+1)*len(LAGS)} per-chain lag rows against C++ logs.")


if __name__ == "__main__":
    main()

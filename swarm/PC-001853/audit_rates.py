#!/usr/bin/env python3
"""Reproduce the switch-off diagnostic and count cut from the archived CSV.

Only the standard library is needed. All temperatures and counts
in the output come from main_rates.csv and the run schedule in protocol.csv.
The printed R_minus values are inputs to the range calculation. Inverting
them to recover a class split is a consistency check only.
"""
import argparse
import csv
import io
import math
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PRIMARY = ("CR", "a=0.20_R=2.50_K=1_b=1_wp=2", 10.0)
BONDS = ("CBFIX", "cthr=0.70_R=2.50_K=1", 20.0)
MIN_COUNT = 10

def read_csv(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))

def definition(row):
    return row["obs"], row["meta"], float(row["dtw"])

def key(row):
    return (*definition(row), float(row["T"]), int(row["N"]))

def require(condition, message):
    if not condition:
        raise ValueError(message)

def exposure(row, schedule):
    """Number of transitions, including both previous activity states."""
    family, meta, dtw = definition(row)
    cfg = schedule[float(row["T"])]
    ns, n = int(row["ns"]), int(row["N"])
    seeds = {"CR":"n_main", "CELL":"n_main", "IS":"n_is", "CBFIX":"n_control"}
    require(ns == int(cfg[seeds[family]]) and n == 1000, f"Check schedule for {key(row)}")
    params = dict(x.split("=") for x in meta.split("_"))
    w = int(dtw / 2)  # time between saved frames is 200 * 0.01
    require(w > 0 and 2*w == dtw, f"Unexpected width for {key(row)}")
    intervals = int(cfg["prod_steps"]) // 200
    sites = n
    if family == "CELL":
        # Sliding union of the primary smoothed CR slices, cf. eval_cell_rates.
        intervals -= 2*1 + 2
        ng = max(4, math.floor(math.sqrt(n) / float(params["lc"]) + 0.5))
        sites = ng**2
        start = max(int(params["Kh"]), int(params["Kc"]))
    else:
        if family == "CR":
            intervals -= 2*int(params["b"]) + int(params["wp"])
        start = int(params["K"])
    return ns * sites * (intervals // w - start)

def current_count(c, sites):
    """Decode H from c=H/S stored with six significant digits.

    The nearest integer must work. The formatted fraction is monotone, so
    checking the two adjacent integers also checks uniqueness.
    """
    h = round(float(c) * sites)
    matches = [j for j in (h-1, h, h+1) if 0 <= j <= sites and f"{j/sites:.6g}" == c]
    require(matches == [h], f"Ambiguous or inconsistent activity count for c={c}, S={sites}")
    return h

def check_onsets(row, n0, bu, bf):
    """Check exposure arithmetic independently of R_minus.

    The reported p0 confines inactive exposures to a small integer interval.
    Check whether some split in that interval also produces both stored
    creation rates and their ratio. We do not assume the split is unique.
    """
    def div(a, b):
        return a / b if b > 0 else float("nan")
    require(f"{div(bu, bu+bf):.5f}" == row["fp_unf"], f"Onset fraction for {key(row)}")
    dt = float(row["dtw"])
    # p0 is rounded to five places. Include possible halfway values.
    mid = float(row["p0_unf"]) * n0
    lower = max(bu, math.floor(mid - 0.000005*n0))
    upper = min(n0-bf, math.ceil(mid + 0.000005*n0))
    for u in range(lower, upper+1):
        if f"{u/n0:.5f}" != row["p0_unf"]:
            continue
        pu, pf = div(bu, u), div(bf, n0-u)
        if f"{pu/dt:.6e}" != row["kp_unf"] or f"{pf/dt:.6e}" != row["kp_fac"]:
            continue
        ratio = div(pf, pu) if row["obs"] == "CBFIX" else div(pf/dt, pu/dt)
        if f"{ratio:.4f}" == row["R_plus"]:
            return
    raise ValueError(f"No consistent inactive exposure for {key(row)}")

def split_active(row, n1, du, df):
    """Keep class denominators only when uniquely determined.

    If both counts are positive, enumerate every feasible integer split and
    repeat the exporter's original rounding. In the absence of repeats all
    active exposures are known directly, even when a ratio is undefined.
    """
    if n1 == du + df:
        if du and df:
            require(row["R_minus"] == "1.0000", f"Check repeats for {key(row)}")
        return du, df
    if not (du and df):
        return None, None
    dt = float(row["dtw"]) if row["obs"] != "CBFIX" else 1.0
    def ratio(u):
        return (df / (n1-u) / dt) / (du / u / dt)
    candidates = [u for u in range(du, n1-df+1) if f"{ratio(u):.4f}" == row["R_minus"]]
    require(bool(candidates), f"Inconsistent R_minus for {key(row)}")
    if len(candidates) != 1:
        return None, None
    u = candidates[0]
    return u, n1-u

def probability(d, n):
    return f"{d/n:.8f}" if n else ""

def diagnostic(row, schedule):
    sites = exposure(row, schedule)
    h = current_count(row["c"], sites)
    du, df = int(row["d_unf"]), int(row["d_fac"])
    bu, bf = int(row["b_unf"]), int(row["b_fac"])
    # H = n01 + n11 and n1 = n10 + n11, on the *same* transitions.
    repeats = h - bu - bf
    n1 = du + df + repeats
    require(repeats >= 0 and n1 + bu + bf <= sites, f"Invalid transition counts for {key(row)}")
    check_onsets(row, sites-n1, bu, bf)
    n1u, n1f = split_active(row, n1, du, df)
    keep = du >= MIN_COUNT and df >= MIN_COUNT
    if keep:
        require(math.isfinite(float(row["R_minus"])), f"Missing R_minus for {key(row)}")
    out = {k:row[k] for k in ("obs", "meta", "T", "N", "dtw", "ns")}
    out.update(S=sites, H=h, b=bu+bf, n11=repeats, n1=n1,
               d_unf=du, d_fac=df, p_off=probability(du+df, n1),
               n1_unf=n1u, n1_fac=n1f, p_off_unf=probability(du, n1u),
               p_off_fac=probability(df, n1f), keep=int(keep),
               R_minus_kept=row["R_minus"] if keep else "")
    return out

def compute(data):
    schedule = {float(r["T"]):r for r in read_csv(ROOT / "protocol.csv")}
    rows = read_csv(data / "main_rates.csv")
    require(len(rows) == len(set(map(key, rows))), "Repeated row in main_rates.csv")
    return [diagnostic(r, schedule) for r in rows]

def as_csv(rows):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue()

def summarize(rows, source):
    kept = [r for r in rows if r["keep"]]
    print(f"d_unf >= {MIN_COUNT} AND d_fac >= {MIN_COUNT}: {len(kept)}/{len(rows)} rows retained")
    tally = Counter(r["obs"] for r in kept)
    print("Retained by definition: " + ", ".join(f"{name} {tally[name]}" for name in sorted(tally)))
    for name, pick in [("min", min), ("max", max)]:
        row = pick(kept, key=lambda r:float(r["R_minus_kept"]))
        print(f"{name} R_minus = {row['R_minus_kept']}   {row['obs']} {row['meta']} "
              f"T={float(row['T']):.3f} dtw={float(row['dtw']):g} "
              f"d_unf={row['d_unf']} d_fac={row['d_fac']}")
    values = [float(r["R_minus_kept"]) for r in kept]
    low, high = min(values), max(values)
    by_key = {key(r):r for r in rows}
    print("Excluded rows with a finite raw ratio outside the retained range:")
    for src in source:
        r = by_key[key(src)]
        v = float(src["R_minus"])
        if not r["keep"] and math.isfinite(v) and (v < low or v > high):
            print(f"  {src['obs']:5} {src['meta']} T={float(src['T']):.3f} dtw={float(src['dtw']):g} "
                  f"d_unf={r['d_unf']} d_fac={r['d_fac']} raw R_minus={v:.4f}")
    for spec in PRIMARY, BONDS:
        sub = [r for r in rows if definition(r) == spec and float(r["T"]) <= 0.150]
        print(f"\n{spec[0]} {spec[1]}, dtw={spec[2]:g}, T <= 0.150")
        print("    T   d/n1          p_off     p_off_unf   p_off_fac   keep")
        for r in sub:
            frac = f"{r['d_unf'] + r['d_fac']}/{r['n1']}"
            print(f"{float(r['T']):.3f}   {frac:<12}  {r['p_off']:>10}  "
                  f"{r['p_off_unf'] or '-':>10}  {r['p_off_fac'] or '-':>10}  {r['keep']}")
        for name, group in [("all", sub), ("kept", [r for r in sub if r["keep"]])]:
            p = [float(r["p_off"]) for r in group if r["p_off"]]
            if p:
                print(f"  {name}: pooled p_off {min(p):.5f} to {max(p):.5f}")

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=ROOT / "data", help="directory containing main_rates.csv")
    ap.add_argument("--write", action="store_true", help="write slice_diagnostics.csv instead of checking it")
    args = ap.parse_args()
    rows = compute(args.data)
    path = args.data / "slice_diagnostics.csv"
    result = as_csv(rows)
    if args.write:
        path.write_text(result, encoding="utf-8")
    else:
        require(path.read_text(encoding="utf-8") == result, "slice_diagnostics.csv differs from recalculation")
    summarize(rows, read_csv(args.data / "main_rates.csv"))

if __name__ == "__main__":
    main()

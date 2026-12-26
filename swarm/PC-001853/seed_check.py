#!/usr/bin/env python3
"""Check selected rows against direct per-seed counts, including the jackknife.

Read data/seed_counts.csv by default. To build the file from the original
C++ engines' output, use --logs prod_main.txt ctrl_cb_esh.txt --write.
For a selected rerun supply only logs for the desired groups of seeds.
No simulated trajectory is inferred from the rounded tables.
"""
import argparse
from collections import defaultdict
import csv
import subprocess
import tempfile
from math import sqrt
from pathlib import Path
from audit_rates import ROOT, key, read_csv, require

COUNTS = ("S", "H", "n0_unf", "b_unf", "n0_fac", "b_fac",
          "n1_unf", "d_unf", "n1_fac", "d_fac")
FIELDS = ("obs", "meta", "T", "N", "dtw", "seed", *COUNTS)

def extract(paths, data):
    """Extract the groups in main_rates from unaggregated C++ output."""
    rates = {key(row): row for row in read_csv(data / "main_rates.csv")}
    groups = defaultdict(list)
    for path in paths:
        with path.open(newline="") as f:
            for p in csv.reader(f):
                if not p:
                    continue
                if p[0] == "RATES":
                    obs, meta, t, n, seed, dtw = p[1:7]
                    numbers = p[7:9] + p[11:19]
                elif p[0] == "CBFIX":
                    obs, t, n, seed, dtw, threshold = p[:6]
                    meta = f"cthr={float(threshold):.2f}_R=2.50_K=1"
                    numbers = p[7:17]
                else:
                    continue
                idx = (obs, meta, float(dtw), float(t), int(n))
                if idx in rates:
                    base = rates[idx]
                    row = {k:base[k] for k in ("obs", "meta", "T", "N", "dtw")}
                    row["seed"] = seed
                    row.update(zip(COUNTS, numbers))
                    groups[idx].append(row)
    return [r for idx in rates for r in sorted(groups[idx], key=lambda r:int(r["seed"]))]

def div(a, b):
    return a/b if b > 0 else float("nan")

def metrics(total, dt, bonds):
    s, h, n0u, bu, n0f, bf, n1u, du, n1f, df = total
    ku, kf = div(bu, n0u)/dt, div(bf, n0f)/dt
    pu, pf = div(du, n1u), div(df, n1f)
    # Match the evaluation order used by each branch of the original exporter.
    return {"c":div(h,s), "p0_unf":div(n0u,n0u+n0f), "fp_unf":div(bu,bu+bf),
            "kp_unf":ku, "kp_fac":kf,
            "R_plus":div(div(bf,n0f),div(bu,n0u)) if bonds else div(kf,ku),
            "R_minus":div(pf,pu) if bonds else div(pf/dt,pu/dt)}

def check_group(rows, reference, diagnostic):
    idx = key(reference)
    ns = int(reference["ns"])
    bonds = reference["obs"] == "CBFIX"
    base = 7000 if bonds else 2000
    require(sorted(int(r["seed"]) for r in rows) == list(range(base+1,base+ns+1)),
            f"Missing, duplicate or wrong seed for {idx}")
    counts = [tuple(int(row[k]) for k in COUNTS) for row in rows]
    for s, h, n0u, bu, n0f, bf, n1u, du, n1f, df in counts:
        require(min(bu, bf, du, df, n0u-bu, n0f-bf, n1u-du, n1f-df) >= 0
                and n0u+n0f+n1u+n1f == s and bu+bf+n1u-du+n1f-df == h,
                f"Transition identity failed for {idx}")
    total = tuple(map(sum,zip(*counts)))
    totals = dict(zip(COUNTS,total))
    for col in ("b_unf","b_fac","d_unf","d_fac"):
        require(int(reference[col]) == totals[col], f"Recount differs at {idx} {col}")
    for col in ("S","H","n1_unf","n1_fac"):
        if diagnostic[col]:
            require(int(diagnostic[col]) == totals[col], f"Exposure differs at {idx} {col}")
    require(int(diagnostic["n1"]) == totals["n1_unf"]+totals["n1_fac"],
            f"Wrong active exposure at {idx}")
    dt = float(reference["dtw"])
    m = metrics(total, dt, bonds)
    replicas = [metrics(tuple(t-v for t,v in zip(total,row)),dt,bonds) for row in counts]
    formats = {"c":".6g","p0_unf":".5f","fp_unf":".5f","kp_unf":".6e",
               "kp_fac":".6e","R_plus":".4f","R_minus":".4f"}
    for name, fmt in list(formats.items()):
        if name+"_se" not in reference:
            continue
        x = [r[name] for r in replicas]
        mean = sum(x)/ns
        se = sqrt((ns-1)/ns * sum((v-mean)**2 for v in x)) if ns>1 else float("nan")
        m[name+"_se"] = se
        formats[name+"_se"] = fmt
    for name, fmt in formats.items():
        val = format(m[name], fmt)
        # Allow signed zero from a subtractive sum only if both round to zero.
        ref = reference[name]
        require(val == ref or (float(val)==0 and float(ref)==0),
                f"Mismatch for {idx} {name} (direct {val}, archive {ref})")
    return m

def check(rows,data,verbose=False):
    reference = {key(r):r for r in read_csv(data / "main_rates.csv")}
    diag = {key(r):r for r in read_csv(data / "slice_diagnostics.csv")}
    groups = defaultdict(list)
    for r in rows:
        groups[key(r)].append(r)
    require(len(groups)>0,"No matching counts")
    for idx, seeds in groups.items():
        m = check_group(seeds, reference[idx], diag[idx])
        if verbose:
            def fraction(suffix):
                d = sum(int(row["d_"+suffix]) for row in seeds)
                n = sum(int(row["n1_"+suffix]) for row in seeds)
                return f"{d}/{n}" if n else "—"
            print(f"{idx[3]:.3f} {idx[0]:5} {idx[1]} w={idx[2]:g}  "
                  f"R_plus {m['R_plus']:.4f} ({m['R_plus_se']:.4f})  "
                  f"switches unf {fraction('unf')} fac {fraction('fac')}  "
                  f"R_minus {m['R_minus']:.4f} ({m['R_minus_se']:.4f})  "
                  f"keep={diag[idx]['keep']}")
    trajectories = {(r["T"],r["seed"]) for r in rows}
    print(f"Matched counts, rates and jackknife SEs for {len(groups)}/{len(reference)} rows "
          f"from {len(trajectories)} trajectories ({len(rows)} seed records).")

def write_counts(rows,data):
    with (data / "seed_counts.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f,fieldnames=FIELDS,lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

def replay(work, data, temperature):
    """Repeat just the seed records retained in this folder, optionally at one T."""
    schedule = {float(r["T"]):r for r in read_csv(ROOT / "protocol.csv")}
    saved = read_csv(data / "seed_counts.csv")
    if temperature is not None:
        saved = [r for r in saved if float(r["T"]) == temperature]
    targets = sorted({(float(r["T"]),int(r["seed"])) for r in saved})
    require(targets, "No saved seed records at the selected temperature")
    log = work / "recount.txt"
    with tempfile.TemporaryDirectory(dir=work) as tmp, log.open("w") as out:
        traj = str(Path(tmp) / "traj.bin")
        for temp, seed in sorted(targets,key=lambda z:(-z[0],z[1])):
            run = schedule[temp]
            bonds = seed >= 7000
            subset = [r for r in saved if float(r["T"]) == temp and int(r["seed"]) == seed]
            kinds = {r["obs"] for r in subset}
            # Minimize only if an inherent-structure sample is required.
            # FIRE works on a copy and never advances the MD state or RNG.
            quench = "IS" in kinds
            print(f"Replaying T={temp:.3f} seed={seed}", flush=True)
            subprocess.run([str(work / "sim_2d_swap"), "--N", "1000", "--T", run["T"],
                            "--dt","0.01","--seed",str(seed),"--eq_cycles",run["eq_cycles"],
                            "--eq_md","100","--swap_mult","12","--warm_steps","1000",
                            "--prod_steps",run["prod_steps"],"--frame_every","200",
                            "--is_every","10" if quench else "0","--out",traj,
                            "--cb_log","0" if bonds else "1"],check=True)
            if bonds:
                cmd = [str(work / "control_cb_esh"),"--traj",traj,"--is_a","0.25"]
            else:
                # The other radii and lookbacks in run_all.sh do not affect these counts.
                marks = [r for r in subset if r["obs"] in ("CR","CELL")]
                widths = sorted({int(float(r["dtw"])/2) for r in marks})
                thresholds = sorted({r["meta"].split("_")[0].split("=")[1] for r in marks})
                cmd = [str(work / "analyze_excitations"),"--traj",traj,"--tag","cr",
                       "--w_list",",".join(map(str,widths)),"--a_list",",".join(thresholds),
                       "--r_list","2.5","--k_list","1","--b_half","1","--w_pers","2",
                       "--do_is",str(int(quench)),"--is_a","0.25","--do_cells",str(int("CELL" in kinds))]
            subprocess.run(cmd,stdout=out,check=True)
    selected = {key(r) for r in saved}
    records = [r for r in extract([log],data) if key(r) in selected]
    require(records == saved, f"Raw counts differ from the reference run. Inspect {log}. "
            "Floating-point trajectories may vary with compiler and CPU.")
    return records

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=ROOT / "data")
    ap.add_argument("--logs", type=Path, nargs="+", help="verify C++ logs instead of seed_counts.csv")
    ap.add_argument("--write", action="store_true", help="save the checked count groups from --logs")
    ap.add_argument("--verbose", action="store_true")
    ap.add_argument("--rerun", type=Path, help="replay saved seeds with the three binaries here")
    ap.add_argument("--temperature", type=float, help="optional temperature for --rerun")
    args = ap.parse_args()
    if args.write and not args.logs:
        ap.error("--write requires --logs")
    if args.temperature is not None and not args.rerun:
        ap.error("--temperature requires --rerun")
    if args.rerun and args.logs:
        ap.error("choose --rerun or --logs")
    if args.rerun:
        rows = replay(args.rerun.resolve(),args.data,args.temperature)
    else:
        rows = extract(args.logs,args.data) if args.logs else read_csv(args.data / "seed_counts.csv")
    check(rows,args.data,args.verbose)
    if args.write:
        write_counts(rows,args.data)

if __name__ == "__main__":
    main()

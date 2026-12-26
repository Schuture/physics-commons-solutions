#!/usr/bin/env python3
"""Replay a nested, reproducible sample of archived segments on one thread.

Usage (see README for the delivered depth):
    python3 replay.py OUTPUT_DIRECTORY --depth 6
    python3 replay.py OUTPUT_DIRECTORY --all
Increase depth in the same directory to reuse completed segments. The full
option also recovers rows without a geometrically eligible observation.
"""
import argparse
import csv
from contextlib import contextmanager
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import zipfile

import analyze_ice0 as A

HERE = Path(__file__).resolve().parent
# Number of draws at each stage equals this multiple of the depth, capped by
# the number of eligible trials. All stage-1 crossings are replayed.
MULTIPLIERS = {"mW": [0, 0, 3, 2, 1, 1, 1],
               "ML-mW": [0, 0, 3, 3, 2, 1, 1, 1, 1]}
FLAGS = ["-O3", "-std=c++17", "-ffp-contract=off", "-fno-math-errno", "-fopenmp"]


@contextmanager
def lock_workdir(work):
    """Keep simultaneous runs from interleaving writes to one model's cache."""
    with (work / ".lock").open("a") as handle:
        if os.name == "posix":
            import fcntl
            fcntl.flock(handle, fcntl.LOCK_EX)
        yield


def plan(model, depth, through_root=None):
    """Return original rows, direct draws, and draws plus required ancestors."""
    tag = A.SYSTEMS[model]["tag"]
    g = A.grouped(A.read_csv(f"ffs_{tag}_n1k_stage_stats.csv"), lambda r: r["stage"])
    direct, needed, ancestors, records = set(), set(), {}, {}
    for s in sorted(g):
        ids = [i for i, r in enumerate(g[s]) if r["n_esurf_obs"]]
        random.Random(20261226+s).shuffle(ids)
        n = len(ids) if s == 1 or depth is None else MULTIPLIERS[model][s]*depth
        direct.update((s, i) for i in ids[:n])
        success = [i for i, r in enumerate(g[s-1]) if r["succ"]] if s>1 else []
        for i, r in enumerate(g[s]):
            if s>1:
                ancestors[s, i] = (s-1, success[r["parent"]])
                A.check(r["root"] == g[s-1][ancestors[s, i][1]]["root"], "parent/root mismatch")
            records[s, i] = (r, len(success))
    needed.update(direct)
    needed.update((1, i) for i in range(len(g[1])))
    if depth is None:
        needed.update(records)
    for s in range(max(g), 1, -1):
        needed.update([ancestors[k] for k in needed if k[0] == s])
    result = []
    for k in sorted(needed):
        r, pool = records[k]
        # Filter only after constructing the historical parent pools and
        # linking all ancestors. A root restriction applies to a census.
        if through_root is not None and r["root"] > through_root:
            continue
        fields = [*k, *ancestors.get(k, (0, -1)), r["root"], r["parent"], pool, r["succ"], r["n_obs"], r["t_ps"]]
        result.append((k, int(k in direct), fields, r))
    return result


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def pack_crossings(work,dest,trials):
    """Keep the full-precision terminal coordinates of every replayed success."""
    with zipfile.ZipFile(dest/"crossings.zip","w") as out:
        for row in trials:
            if row["succ"]:
                key = f"s{row['stage']}_trial{row['trial']}.xyz"
                path = work / f"s{row['stage']}_{row['trial']}.xyz"
                out.writestr(zipfile.ZipInfo(key), path.read_bytes(),
                             compress_type=zipfile.ZIP_DEFLATED,compresslevel=2)


def collect(work, model, todo, dest):
    """Do not use newly computed observables if the historical record differs."""
    dest.mkdir(parents=True, exist_ok=True)
    trials, frames, examples = [], [], {}
    for (s, i), selected, _, r in todo:
        name = f"s{s}_{i}"
        test, = A.read_csv(work / (name+".csv"))
        for k in r:
            A.check(test[k] == r[k], f"{model} {name} {k} replay {test[k]} != archive {r[k]}")
        trials.append(dict(test, selected=selected))
        part = A.read_csv(work / (name+".frames"))
        frames.extend(part)
        if selected and s not in examples and test["n_esurf_iso5"] > 0:
            j = next(p["obs"] for p in part if A.frame_E(p, "iso5", 85) is not None)
            examples[s] = {"stage": s, "trial": i, "obs": j}
            shutil.copyfile(work / (name+".example"), dest / f"example_s{s}.xyz")
    write_csv(dest/"stage_stats.csv", trials)
    write_csv(dest/"frames.csv", frames)
    write_csv(dest/"examples.csv", list(examples.values()))
    pack_crossings(work,dest,trials)
    shutil.copyfile(work/"background.csv", dest/"background.csv")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path)
    ap.add_argument("--model", choices=tuple(A.SYSTEMS))
    size = ap.add_mutually_exclusive_group(required=True)
    size.add_argument("--depth", type=int)
    size.add_argument("--all", action="store_true")
    ap.add_argument("--through-root", type=int,
                    help="with --all, keep every segment from crossing IDs through this value inclusive")
    ap.add_argument("--plan-only", action="store_true")
    args = ap.parse_args()
    if args.depth is not None and args.depth < 0:
        ap.error("depth must be nonnegative")
    if args.through_root is not None and (not args.all or args.through_root < 0):
        ap.error("--through-root requires --all and a nonnegative crossing ID")
    out = args.output.resolve()
    if out == A.DATA or A.DATA in out.parents:
        ap.error("use a scratch directory separate from the supplied data")
    models = [args.model] if args.model else list(A.SYSTEMS)
    exe = out / "replay"
    if not args.plan_only:
        out.mkdir(exist_ok=True, parents=True)
        src = HERE/"replay"/"replay.cpp"
        if not exe.exists() or any(p.stat().st_mtime > exe.stat().st_mtime
                                   for p in [src, HERE/"water_ice0.cpp"]):
            subprocess.run([os.environ.get("CXX", "g++"), *FLAGS, str(src), "-o", str(exe)], check=True)
    for model in models:
        prefix = A.SYSTEMS[model]["prefix"]
        work = out / ("work_"+prefix)
        dest = out / ("result_"+prefix)
        todo = plan(model, args.depth, args.through_root)
        if not todo:
            ap.error("no archived crossings in the requested range")
        draws = sum(t[1] for t in todo)
        blocks = sum(t[-1]["n_obs"] for t in todo if t[0][0] > 1)
        print(model, len(todo), "segments including ancestors,", draws,
              "direct eligible draws,", 100*blocks, "MD steps after source", flush=True)
        if args.plan_only:
            continue
        work.mkdir(exist_ok=True)
        with lock_workdir(work):
            fn = work/"plan.txt"
            fn.write_text("".join(" ".join(map(str, t[2]))+"\n" for t in todo))
            subprocess.run([str(exe), model, str(fn), str(work)], check=True,
                           env=dict(os.environ, OMP_NUM_THREADS="1"))
            collect(work, model, todo, dest)
            (dest/"design.json").write_text(json.dumps(
                dict(model=model, depth=args.depth, through_root=args.through_root,
                     rng_offset=20261226, core_limit=85), indent=2)+"\n")
        print(model, "recorded fields agree with archive", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Run the submitted PC-003901 schedules with one thread, optionally in subsets.

PT grids and counts come from the archived metadata, not the measured fields.
Seeds and IS preparation rounds follow the original command list. Each PT
reference has its own generator, so it can be regenerated separately and the
rows combined in reference order. No new output is written to the archive.
"""

import argparse
import json
import os
from pathlib import Path
import shlex
import subprocess

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "rfot_ups_data.json"
CAVITY_SEED_BASE = {0.2: 20200, 0.115: 21150, 0.07: 20070}
STAGES = {"bulk": "bulk_L8", "cavity": "cav_N576", "is": "is_N576", "is1024": "is_N1024"}


def csv(numbers):
    return ",".join(map(str, numbers))


def command(meta, seed, dest, binary, one_ref=False):
    """Use the simulator's native arguments. Only a single PT reference changes M."""
    m = meta
    args = [binary, m["mode"], m["N"], m["L"], m["T"]]
    if m["mode"] == "is_swap":
        args += [csv(m["R_list"]), m["n_parents"], m["n_pairs"], 500,
                 seed, dest, 12 if m["N"] == 576 else 0]
    else:
        args += [m["R"], csv(m["eps"]), 1 if one_ref else m["M"], m["eq_rounds"],
                 m["burn_rounds"], m["prod_rounds"], m["md_per_round"],
                 m["sample_every"], seed, dest]
    return list(map(str, args))


def schedule(stage, temperature=None, radius=None):
    data = json.loads(ARCHIVE.read_text())
    for name, group in STAGES.items():
        if stage not in ("all", name):
            continue
        for row in data[group].values():
            m = row["meta"]
            t = m["T"]
            if temperature is not None and t != temperature:
                continue
            if radius is not None and m.get("R") != radius:
                continue
            if name == "bulk":
                seed = 10000 + round(1000 * t)
                filename = f"bulk_L8_T{t}.jsonl"
            elif name == "cavity":
                seed = CAVITY_SEED_BASE[t] + m["R"]
                filename = f"cav_N576_T{t}_R{m['R']}.jsonl"
            else:
                seed = (30000 if name == "is" else 40000) + round(1000 * t)
                filename = f"is_N{m['N']}_T{t}.jsonl"
            yield m, seed, filename


def regenerate_pt(meta, seed, dest, binary):
    # rfot_ups.cpp::run_pt initializes row m with seed + 1000003*m.
    # Files in the separate parts directory are not globbed by analyze_all.py.
    parts = dest.parent.parent / "parts"
    parts.mkdir(parents=True, exist_ok=True)
    rows = []
    for index in range(meta["M"]):
        ref_seed = seed + 1000003 * index
        part = parts / f"{dest.stem}.{index}.jsonl"
        if not part.exists():
            tmp = part.with_suffix(".partial")
            subprocess.run(command(meta, ref_seed, tmp, binary, one_ref=True), check=True)
            tmp.replace(part)
        header, raw = part.read_text().splitlines()
        observed = json.loads(header)["meta"]
        if observed != dict(meta, M=1):
            raise ValueError(f"PT settings differ in {part}")
        row = json.loads(raw)
        row["m"] = index
        rows.append(row)
    tmp = dest.with_suffix(".partial")
    with tmp.open("w") as f:
        for obj in [{"meta": meta}, *rows]:
            print(json.dumps(obj, separators=(",", ":"), allow_nan=False), file=f)
    tmp.replace(dest)
    print(f"Combined {len(rows)} references in {dest}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["all", *STAGES], nargs="?", default="all")
    parser.add_argument("--temperature", "-T", type=float)
    parser.add_argument("--radius", "-R", type=int, help="cavity radius, for the cavity stage")
    parser.add_argument("--work", type=Path, default=Path(".tmp/rfot-ups"),
                        help="contains the executable and will hold prod/ and parts/")
    parser.add_argument("--list", action="store_true", help="print the equivalent unsplit commands and exit")
    args = parser.parse_args()
    if args.radius is not None and args.stage != "cavity":
        parser.error("use --radius only with the cavity stage")
    jobs = list(schedule(args.stage, args.temperature, args.radius))
    if not jobs:
        parser.error("no archived runs match the selection")
    binary = args.work / "rfot_ups"
    prod = args.work / "prod"
    if not args.list:
        if not binary.is_file():
            parser.error(f"compile rfot_ups.cpp as {binary} first (solution.md, Section 5)")
        prod.mkdir(parents=True, exist_ok=True)
        os.environ["OMP_NUM_THREADS"] = "1"
    for meta, seed, filename in jobs:
        dest = prod / filename
        if args.list:
            print(shlex.join(command(meta, seed, dest, binary)))
        elif dest.exists():
            print(f"Using existing {dest}", flush=True)
        elif meta["mode"] == "is_swap":
            tmp = dest.with_suffix(".partial")
            subprocess.run(command(meta, seed, tmp, binary), check=True)
            if meta["N"] == 576:
                Path(str(tmp) + ".hess.jsonl").replace(Path(str(dest) + ".hess.jsonl"))
            tmp.replace(dest)
        else:
            regenerate_pt(meta, seed, dest, binary)


if __name__ == "__main__":
    main()

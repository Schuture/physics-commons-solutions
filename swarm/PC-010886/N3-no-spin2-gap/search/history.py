#!/usr/bin/env python3
"""Compact logs from numerical exploration, with no role in verification.

Default invocation checks and summarizes the saved logs. The optional --export
form is for producing the archive from a directory of numerical batch outputs.
"""

import argparse
from collections import Counter, defaultdict
from pathlib import Path
import json
import gzip

root = Path(__file__).resolve().parents[1]
out = root / "output"


def read(f):
    return [json.loads(line) for line in f.read_text().splitlines() if line.strip()]


def export(folder):
    lines = []
    for name, counts in sorted(json.loads((out / "batches.json").read_text()).items()):
        paths = [f for f in [folder / name / "log", folder / name / "log.jsonl"] if f.is_file()]
        for row in read(paths[-1])[: sum(counts.values())]:
            # A few unsuccessful probes raised exceptions. Keep just the last
            # line from a traceback to avoid saving local absolute paths.
            key, kind, info = row[:-2], row[-2], row[-1]
            if kind == "error":
                info = [str(info[0]).splitlines()[-1]] if info else []
            lines.append(json.dumps([name, key, kind, info], separators=(",", ":")))
    archive = "\n".join(lines) + "\n"
    if "<path>" in archive:
        raise ValueError("unstripped path")
    (out / "trials.jsonl.gz").write_bytes(gzip.compress(archive.encode(), mtime=0))


def summarize():
    stats = defaultdict(Counter)
    with gzip.open(out / "trials.jsonl.gz", "rt") as f:
        for line in f:
            name, key, kind, info = json.loads(line)
            stats[name][kind] += 1
    if stats != json.loads((out / "batches.json").read_text()):
        raise ValueError("inconsistent counts")
    print(
        "Logged searches", sum(sum(c.values()) for c in stats.values()), "in", len(stats), "batches"
    )
    print("OK records before selection", sum(c["OK"] for c in stats.values()))
    selection = read(out / "provenance.jsonl")
    by_key = {(label, i): (src, info) for label, i, src, info in selection}
    if len(by_key) != len(selection):
        raise ValueError("duplicate provenance line")
    for label in (
        "certificates",
        "ope",
        "extension",
        "stress",
        "intervals",
        "spectral",
        "solo",
        "supplement",
        "angle",
    ):
        items = read(root / (label + ".jsonl"))
        sources = Counter()
        for i, (kind, n, h, box, weights, *extra) in enumerate(items, 1):
            source, info = by_key.pop((label, i))
            if not (source and info):
                raise ValueError("missing source")
            sources[source] += 1
        print(label, len(items), "records from", len(sources), "sources")
    if by_key:
        raise ValueError("unused provenance lines")
    print("PASS log checks only")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--export", type=Path)
    args = ap.parse_args()
    if args.export:
        export(args.export)
    summarize()

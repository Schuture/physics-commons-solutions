#!/usr/bin/env python3
"""Project the posted CSVs onto retained fields. The result ships in data/.

Optional provenance check only. Supply a pristine copy of the original package
and a NEW directory. The regular analysis has no dependency on that copy.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

# The old ratio columns used an inconsistent reference or retained core hits.
# The old whole-box iso5 totals had an extra veto and are also retired.
WITHDRAWN = {"esurf_iso5", "esurf_ring", "esurf_qt08", "esurf_q12",
             "n_iso5", "f_iso5"}
PARTIAL = {"ffs_mw_200_n1k_stage_stats.csv", "ffs_mlmw_206t_n1k_stage_stats.csv"}


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def prepare(source, target):
    target.mkdir(parents=True, exist_ok=False)
    catalog = {"files": {}, "csv_projection": {}}
    for p in sorted(source.rglob("*")):
        if not p.is_file():
            continue
        name = p.relative_to(source).as_posix()
        catalog["files"][name] = {"bytes": p.stat().st_size, "sha256": sha(p)}
        if p.suffix != ".csv" or p.parent != source / "data":
            continue
        with p.open(newline="") as f:
            reader = csv.reader(f)
            header, rows = next(reader), list(reader)
        discarded = []
        if p.name in PARTIAL:
            assert 2 < len(rows[-1]) < len(header) and rows[-1][1] == "0"
            discarded.append({"row": len(rows), "fields": len(rows[-1]),
                              "stage": int(rows[-1][0]), "success": int(rows[-1][1])})
            rows.pop()
        keys = [k for k in header if k not in WITHDRAWN]
        with (target/p.name).open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=keys, lineterminator="\n")
            writer.writeheader()
            for row in rows:
                assert len(row) == len(header) and all(x.strip() for x in row)
                d = {k: v for k, v in zip(header, row) if k in keys}
                if "path" in d:
                    # Historical configuration identifier. No local path assumed.
                    d["path"] = Path(d["path"]).name
                writer.writerow(d)
        catalog["csv_projection"][p.name] = dict(
            kept_rows=len(rows), old_columns=header, rejected=discarded,
            dropped=[k for k in header if k in WITHDRAWN],
            sha256=sha(target/p.name))
    (target/"archive_manifest.json").write_text(json.dumps(catalog, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("target", type=Path)
    opts = parser.parse_args()
    prepare(opts.original, opts.target)

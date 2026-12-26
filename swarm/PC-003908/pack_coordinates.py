#!/usr/bin/env python3
"""Bundle minimized positions and preparation metadata from a fresh run."""

import argparse
import csv
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
from reproduce import ensembles


def pack(source, out, labels):
    out.mkdir(parents=True, exist_ok=True)
    metadata = []
    with ZipFile(out / "configurations.zip", "w") as z:
        for label, params in ensembles().items():
            if labels and label not in labels:
                continue
            src = source / label
            with (src / "meta_0.csv").open() as f:
                rows = list(csv.DictReader(f))
            if len(rows) != int(params["n_cfg"]):
                raise ValueError(f"missing configurations for {label}")
            for i, r in enumerate(rows):
                if (
                    int(r["id"]) != i
                    or int(r["N"]) != int(params["N"])
                    or float(r["Tp"]) != float(params["Tp"])
                    or int(r["fire_steps"]) < 0
                    or float(r["fmax"]) > 1.0e-11
                ):
                    raise ValueError(f"unexpected metadata for {label} c{i}")
                r.pop("time_s")
                r.pop("id")
                metadata.append(
                    dict(
                        label=label,
                        cfg_id=i,
                        seed=1000003 * (i + 1) + 7919 * int(r["N"]) + int(float(r["Tp"]) * 10000),
                        **r,
                    )
                )
                name = f"c{i}.cfg"
                payload = (src / name).read_bytes()
                if len(payload) != 24 + 28 * int(r["N"]):
                    raise ValueError("binary configuration size")
                z.writestr(ZipInfo(f"{label}/{name}"), payload, compress_type=ZIP_DEFLATED)
    with (out / "preparation.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(metadata[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(metadata)
    print(f"Bundled {len(metadata)} configurations")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--data", type=Path, required=True, help="data directory from reproduce.py --source fresh"
    )
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--labels", nargs="+", choices=list(ensembles()))
    args = ap.parse_args()
    pack(args.data, args.outdir, args.labels)

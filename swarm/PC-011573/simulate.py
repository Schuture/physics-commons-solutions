#!/usr/bin/env python3
"""Replay one or more of the posted packing ensembles with jam3d.cpp.

Examples:
  python3 simulate.py N256_p1e-1 --out rerun
  python3 simulate.py --all --out rerun
"""
import argparse
import csv
import gzip
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

BASE = Path(__file__).resolve().parent


def grid():
    with (BASE / "run_grid.csv").open(encoding="utf-8", newline="") as stream:
        return {row["label"]: row for row in csv.DictReader(stream)}


def pack_csv(src, dest):
    """Preserve the simulator's text and suppress time and path in gzip headers."""
    with src.open("rb") as raw, dest.open("wb") as out:
        with gzip.GzipFile(fileobj=out, filename="", mode="wb", mtime=0) as gz:
            shutil.copyfileobj(raw, gz)


def completed(blocks, attempts):
    """Validate the contiguous, finished prefix of an ensemble."""
    expected = 0
    for marker in sorted(blocks.glob("*.ok"), key=lambda p: int(p.stem)):
        start, size = int(marker.stem), int(marker.read_text(encoding="ascii"))
        if start != expected or size <= 0 or start+size > attempts:
            raise ValueError(f"Unexpected batch {marker}")
        yield start, size
        expected += size


def assemble(blocks, out, design):
    """Concatenate complete batches, restoring global configuration IDs."""
    name = design["label"]
    attempts = int(design["attempts"])
    batches = list(completed(blocks, attempts))
    if sum(size for _,size in batches) != attempts:
        raise ValueError(f"Incomplete ensemble {name}")
    out.mkdir(parents=True, exist_ok=True)
    for kind in ("cfg", "modes"):
        dest = out/f"{name}_{kind}.csv.gz"
        tmp_csv = blocks/f"{kind}.csv"
        with tmp_csv.open("w", encoding="ascii", newline="") as stream:
            for offset, size in batches:
                with (blocks/f"{offset}_{kind}.csv").open(encoding="ascii") as src:
                    head = next(src)
                    if offset == 0:
                        fields = head
                        stream.write(head)
                    elif head != fields:
                        raise ValueError(f"{name} inconsistent header")
                    for line in src:
                        local, rest = line.split(",", 1)
                        if not 0 <= int(local) < size:
                            raise ValueError(f"{name} bad configuration index")
                        stream.write(f"{int(local)+offset},{rest}")
        pack_csv(tmp_csv, dest)
        tmp_csv.unlink()


def run_ensemble(exe, design, out, env, batch_size):
    name = design["label"]
    attempts = int(design["attempts"])
    blocks = out/f".batches-{name}"
    if any((out/f"{name}_{tag}.csv.gz").exists() for tag in ("cfg", "modes")):
        raise FileExistsError(f"Choose an output directory without results for {name}")
    blocks.mkdir(exist_ok=True)
    start = sum(n for _,n in completed(blocks, attempts))
    for offset in range(start, attempts, batch_size):
        count = min(batch_size, attempts-offset)
        # jam3d uses seed + 1000003*(cid+1). This shift preserves the
        # original random stream of every packing across batch boundaries.
        seed = int(design["seed"]) + 1000003*offset
        prefix = blocks/str(offset)
        # Drop the auxiliary bond calculation, which runs after the mode output.
        subprocess.run([exe, "run", design["N"], design["p_target"], str(count),
                        design["k_modes"], "0", str(seed), prefix], check=True, env=env)
        prefix.with_suffix(".ok").write_text(str(count), encoding="ascii")
    assemble(blocks, out, design)
    # Only remove the batch files created by this program.
    for offset, _ in list(completed(blocks, attempts)):
        for suffix in ("_cfg.csv", "_modes.csv", ".ok"):
            (blocks/f"{offset}{suffix}").unlink()
    blocks.rmdir()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("labels", nargs="*", help="run labels from run_grid.csv")
    ap.add_argument("--all", action="store_true", help="run all 15 ensembles")
    ap.add_argument("--out", required=True, type=Path, help="new directory for replayed data")
    ap.add_argument("--batch-size", type=int, default=8, help="packings per checkpoint")
    args = ap.parse_args()
    if args.batch_size < 1:
        ap.error("batch size must be positive")
    design = grid()
    if bool(args.labels) == args.all or any(name not in design for name in args.labels):
        ap.error("supply valid run labels or --all")
    names = list(design) if args.all else args.labels
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               BLIS_NUM_THREADS="1", MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    with TemporaryDirectory(prefix="build-", dir=out) as td:
        env["TMPDIR"] = td
        exe = Path(td) / "jam3d"
        subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", "-std=c++17",
                        BASE/"jam3d.cpp", "-o", exe, "-llapack", "-lblas"],
                       check=True, env=env)
        for name in names:
            run_ensemble(exe, design[name], out, env, args.batch_size)


if __name__ == "__main__":
    main()

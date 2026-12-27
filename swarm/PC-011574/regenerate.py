#!/usr/bin/env python3
"""Optional simulation and lossless packing of per-parent engine outputs.

Analysis of the distributed data does not require a simulation or a compiler.
The C++ driver is run once per independent parent. Its local pid=0 is
relabeled with the global pid within that size, potential and preparation.
"""

import argparse
import csv
import gzip
import io
import json
import os
from pathlib import Path
import struct
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
ENV = dict(
    os.environ,
    OMP_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
    OMP_THREAD_LIMIT="1",
    OMP_WAIT_POLICY="PASSIVE",
)


def parent_settings(run, pid):
    initial = run.get("first_parents", {})
    how = initial if pid < initial.get("number", 0) else run
    return how["k"], how["method"]


def simulate(binary, run, pid, prefix, k, method):
    # The C++ code adds 1000003 * (local_pid+1) to seed. Shifting the
    # base by 1000003*pid selects exactly the original chain for this pid.
    args = [
        binary,
        "run",
        run["pot"],
        run["N"],
        run["Tp"],
        run["kappa"],
        run["rho"],
        1,
        run["quenches"],
        run["equilibration"],
        run["spacing"],
        k,
        run["seed"] + 1000003 * pid,
        prefix,
        method,
    ]
    subprocess.run(list(map(str, args)), env=ENV, check=True)


def pairs(path):
    # Binary format of glass3d.cpp, on the producing (little-endian) host.
    with path.open("rb") as f:
        n = struct.unpack("<Q", f.read(8))[0]
        f.seek(n * 8, 1)  # gaps
        ps = struct.unpack(f"<{n}d", f.read(8 * n))
        f.seek(n * 8, 1)  # stiffnesses
        m = struct.unpack("<Q", f.read(8))[0]
        ss = struct.unpack(f"<{m}d", f.read(8 * m))
        if f.read(1):
            raise ValueError(f"unexpected trailing bytes in {path}")
    return ps, ss


def raw_file(raw, run, pid, suffix):
    return raw / f"{run['prefix']}_{pid}_{suffix}"


def write_gzip(path, rows):
    # Deterministic metadata, LF line endings, no rounding of C++ CSV strings.
    with (
        path.open("wb") as out,
        gzip.GzipFile(filename="", fileobj=out, mode="wb", compresslevel=6, mtime=0) as gz,
    ):
        with io.TextIOWrapper(gz, encoding="ascii", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows(rows)


def pack(raw, dest, run):
    name = run["prefix"]
    dest.mkdir(exist_ok=True, parents=True)
    for kind in ("is", "modes"):
        rows = []
        for pid in range(run["n_parents"]):
            with raw_file(raw, run, pid, kind + ".csv").open() as f:
                reader = csv.reader(f)
                header = next(reader)
                # The optional early exit for an identical failed Newton
                # step can change only the bookkeeping iteration count.
                if kind == "is":
                    omit = header.index("iters")
                    del header[omit]
                if not rows:
                    rows.append(header)
                if rows[0] != header:
                    raise ValueError("inconsistent headers")
                for rec in reader:
                    if rec[0] != "0":
                        raise ValueError("each input file must be a single parent")
                    # Save a uniform number of consecutive low modes per run.
                    if kind == "modes" and int(rec[2]) >= run["k"]:
                        continue
                    if kind == "is":
                        del rec[omit]
                    rec[0] = str(pid)
                    rows.append(rec)
        write_gzip(dest / f"{name}_{kind}.csv.gz", rows)

    def stress():
        yield ("pid", "level", "abs_sxy")
        for pid in range(run["n_parents"]):
            pair, particle = pairs(raw_file(raw, run, pid, "pairs.bin"))
            for level, sample in [("pair", pair), ("particle", particle)]:
                for x in sample:
                    yield (pid, level, repr(abs(x)))

    write_gzip(dest / f"{name}_stress.csv.gz", stress())
    print(f"Packed {name} ({run['n_parents']} parents)")


def check_solvers(engine, reference, manifest, outdir):
    """Save the comparison solves on independent code paths for pid=0."""
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=outdir) as folder:
        for run in manifest:
            if run["pot"] != "m3":
                continue
            n = run["N"]
            k, method = parent_settings(run, 0)
            ktest = 10 if n == 256 else 16
            for binary, nm, modes, how in [
                (reference, "ref", k, method),
                (engine, "alt", ktest, "inverse"),
            ]:
                simulate(binary, run, 0, Path(folder) / nm, modes, how)
            pack_comparison(
                Path(folder) / "ref_modes.csv",
                Path(folder) / "alt_modes.csv",
                outdir / f"pilot_{n}.csv.gz",
            )


def pack_comparison(ref, test, dest):
    with ref.open() as f:
        reference = {(r["qid"], r["k"]): r for r in csv.DictReader(f)}
    rows = [["qid", "k", "omega_ref", "omega_test", "pr_ref", "pr_test"]]
    with test.open() as f:
        for t in csv.DictReader(f):
            key = t["qid"], t["k"]
            r = reference[key]
            rows.append([*key, r["omega"], t["omega"], r["pr"], t["pr"]])
    write_gzip(dest, rows)


def diagnose_failures(engine, dest):
    """Check nonconverged low-temperature exponential trials by dense diagonalization."""
    with gzip.open(dest / "N256_minf_T01_is.csv.gz", "rt") as f:
        failed = [(row["pid"], row["qid"]) for row in csv.DictReader(f) if row["conv"] == "0"]
    with (dest / "rejected_dense.csv").open("w") as out:
        out.write("pid,qid,fnorm,lambda1,lambda2,lambda3,lambda4,lambda5,lambda6\n")
        for pid, qid in failed:
            out.write(subprocess.check_output([engine, "probe", pid, qid], env=ENV, text=True))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--engine", type=Path, help="compiled engine with inverse support")
    p.add_argument(
        "--reference", type=Path, help="also compare to a build without FAST_MC on two pilots"
    )
    p.add_argument("--pack-only", action="store_true", help="read existing per-parent engine files")
    p.add_argument("--raw", type=Path, default=Path("rerun/raw"))
    p.add_argument("--dest", type=Path, default=Path("rerun/data"))
    p.add_argument("--only", help="one prefix from manifest.json")
    p.add_argument("--pilots-only", action="store_true")
    args = p.parse_args()
    runs = json.loads((HERE / "manifest.json").read_text())
    if args.only and args.only not in {r["prefix"] for r in runs}:
        p.error("unknown prefix")
    if args.pilots_only and not args.reference:
        p.error("--pilots-only requires --reference")
    if (not args.pack_only or args.reference) and not args.engine:
        p.error("supply --engine for simulations or --pack-only")
    if args.reference:
        check_solvers(args.engine.resolve(), args.reference.resolve(), runs, args.dest)
        if args.pilots_only:
            return
    args.raw.mkdir(parents=True, exist_ok=True)
    for r in runs:
        if args.only and r["prefix"] != args.only:
            continue
        if not args.pack_only:
            for pid in range(r["n_parents"]):
                prefix = args.raw / f"{r['prefix']}_{pid}"
                simulate(args.engine.resolve(), r, pid, prefix, *parent_settings(r, pid))
        pack(args.raw, args.dest, r)
        if r["prefix"] == "N256_minf_T01" and not args.pack_only:
            diagnose_failures(args.engine.resolve(), args.dest)


if __name__ == "__main__":
    main()

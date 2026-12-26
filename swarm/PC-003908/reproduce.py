#!/usr/bin/env python3
"""Recompute the replacement mode tables. No network, installation or scheduler."""

import argparse
import csv
import os
import subprocess
import sys
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
for variable in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[variable] = "1"


def ensembles():
    with (ROOT / "ensembles.csv").open() as f:
        return {r["label"]: r for r in csv.DictReader(f)}


def posted_reference(label):
    """The same normalization as the aggregate under review, including rounding."""
    with (ROOT / "posted/freq_summary.csv").open() as f:
        g = [r for r in csv.DictReader(f) if r["label"] == label]
    ratios = [float(r["om_mean"]) / float(r["om_over_wBP_mean"]) for r in g]
    if max(ratios) - min(ratios) > 1.0e-10:
        raise ValueError(f"inconsistent frequency references for {label}")
    return round(ratios[0], 12)


def detected_reference(folder, anchor):
    with (folder / (anchor + "_elastic.csv")).open() as f:
        w = [float(r["wD"]) for r in csv.DictReader(f)]
    wD = sum(w) / len(w)
    with (folder / (anchor + "_vdos.csv")).open() as f:
        peak = max(
            (r for r in csv.DictReader(f) if 0.04 * wD <= float(r["omega"]) <= 0.65 * wD),
            key=lambda r: float(r["D_over_omega_sm"]),
        )
    return float(peak["omega"])


def run(*cmd):
    print("Running", " ".join(str(c) for c in cmd), flush=True)
    subprocess.run(list(map(str, cmd)), check=True)


def build(folder):
    exe = folder / "gen_configs"
    run(
        os.environ.get("CXX", "g++"),
        "-O3",
        "-std=c++17",
        "-ffp-contract=off",
        ROOT / "gen_configs.cpp",
        "-o",
        exe,
    )
    return exe


def generate(exe, folder, params, n_cfg, from_archive=True):
    label = params["label"]
    dest = folder / "data" / label
    dest.mkdir(parents=True, exist_ok=True)
    if list(dest.glob("c*.cfg")):
        raise FileExistsError(f"Use an empty directory for the data in {dest}")
    args = [
        exe,
        "--model",
        params["model"],
        "--N",
        params["N"],
        "--n_cfg",
        n_cfg,
        "--seed_start",
        0,
        "--Tp",
        params["Tp"],
        "--sweeps",
        params["sweeps"],
        "--swap",
        params["swap"],
        "--outdir",
        dest,
    ]
    if from_archive:
        with ZipFile(ROOT / "configurations.zip") as archive:
            for i in range(n_cfg):
                (dest / f"c{i}.cfg").write_bytes(archive.read(f"{label}/c{i}.cfg"))
        args += ["--from", dest]
    run(*args)


def analyze(folder, params, n_cfg, synthetics=False):
    label = params["label"]
    dest = folder / "analysis"
    dest.mkdir(exist_ok=True)
    source = folder / "data" / label
    for i in range(n_cfg):
        for ext in ["cfg", "hess", "bulk"]:
            if not (source / f"c{i}.{ext}").exists():
                raise FileNotFoundError(source / f"c{i}.{ext}")
    anchor = params["anchor"]
    second = 0.0
    if int(params["N"]) > 1024:
        # In a single-ensemble replay the smaller-size VDoS may have been
        # supplied in the release instead of newly computed in this run.
        refdir = dest if (dest / (anchor + "_vdos.csv")).exists() else ROOT
        second = detected_reference(refdir, anchor)
    args = [
        sys.executable,
        ROOT / "analyze_modes.py",
        "--datadir",
        source,
        "--outprefix",
        dest / label,
        "--w_bp",
        posted_reference(label),
        "--check_ref",
        second,
        "--modes_per_bin",
        params["modes_per_bin"],
        "--max_cfgs",
        n_cfg,
    ]
    if synthetics and int(params["N"]) == 1024:
        args += ["--run_synth"]
    run(*args)


def main():
    config = ensembles()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", required=True, type=Path, help="new output directory")
    ap.add_argument("--labels", nargs="+", choices=list(config), help="default: all ensembles")
    ap.add_argument("--max_cfgs", type=int, help="limit each ensemble for a smoke test")
    ap.add_argument(
        "--source",
        choices=["archive", "fresh", "existing"],
        default="archive",
        help="read shipped coordinates, regenerate starting from seeds, or reuse work/data",
    )
    ap.add_argument(
        "--run_synth",
        action="store_true",
        help="also make new synthetic trials, separate from the archived audit",
    )
    ap.add_argument("--analysis_only", action="store_true", help="skip final summaries")
    args = ap.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if work == ROOT:
        ap.error("select a separate work directory")
    if args.max_cfgs is not None and args.max_cfgs < 1:
        ap.error("max_cfgs must be positive")
    os.environ.setdefault("MPLCONFIGDIR", str(work / "mplcache"))
    os.environ.setdefault("TMPDIR", str(work))
    exe = build(work) if args.source != "existing" else None
    selected = [k for k in config if not args.labels or k in args.labels]
    for label in selected:
        params = config[label]
        n = min(int(params["n_cfg"]), args.max_cfgs or int(params["n_cfg"]))
        if exe:
            generate(exe, work, params, n, args.source == "archive")
        analyze(work, params, n, args.run_synth)
    if not args.analysis_only:
        specs = [f"{label}:{work / 'analysis' / label}" for label in selected]
        run(
            sys.executable,
            ROOT / "summarize_and_plot.py",
            "--prefixes",
            *specs,
            "--outdir",
            work / "summary",
        )


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Check the supplied coordinates, C++ derivatives and selected mode records.

Each configuration gets an independent all-pairs Hessian, affine responses
and relaxed moduli. Configuration 0 of each ensemble also gets finite
differences and a fresh single-mode extraction without the fast projector.
"""

import argparse
import os
import tempfile
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
import pandas as pd
from reproduce import ROOT, build, generate, ensembles
from analyze_modes import load_hess, load_bulk, load_cfg
from mechanics import reconstruct, read_coordinates
from inspect_mode import choose, records, replay


def test(folder, params, work, exe, n, archive):
    label = params["label"]
    if exe:
        generate(exe, work, params, n)
    prepared = pd.read_csv(archive.parent / "preparation.csv")
    prepared = prepared[prepared.label == label].set_index("cfg_id")
    elastic = pd.read_csv(folder / (label + "_elastic.csv")).set_index("cfg_id")
    modes = pd.read_csv(folder / (label + "_modes.csv"))
    saved = records(folder, label)
    rows = []
    for i in range(n):
        p = work / "data" / label / f"c{i}"
        cfg = read_coordinates(label, i, archive)
        loaded = load_cfg(str(p) + ".cfg")
        for key in cfg:
            np.testing.assert_array_equal(cfg[key], loaded[key])
        N = cfg["N"]
        h, x, y, info = reconstruct(cfg, finite_difference=(i == 0))
        H, ga, X = load_hess(str(p) + ".hess")
        ka, Y = load_bulk(str(p) + ".bulk", N)
        err = dict(
            H_max=float(abs(h - H).max()),
            Xi_max=float(max(abs(x - X))),
            XiP_max=float(max(abs(y - Y))),
            G_aff_error=abs(info["G_aff"] - ga),
            K_aff_error=abs(info["K_aff"] - ka),
            G_error=abs(info["G"] - elastic.loc[i, "G"]),
            K_error=abs(info["K"] - elastic.loc[i, "K"]),
            cutoff_error=info["cutoff_error"],
            energy_error=abs(info["u_per_N"] - prepared.loc[i, "u_per_N"]),
            stress_error=max(abs(info[k] - prepared.loc[i, k]) for k in ["P", "sxy"]),
        )
        if not max(err.values()) < 1.0e-8 or info["fmax"] > 1.1e-11:
            raise ValueError(f"failed derivative check {label} {i} {err} {info}")
        row = dict(label=label, cfg_id=i, fmax_python=info["fmax"], **err)
        if i == 0:
            fd = {k: v for k, v in info.items() if k.endswith("_fd_rel")}
            if not max(fd.values()) < 1.0e-6:
                raise ValueError(f"failed finite differences {fd}")
            choice = choose(modes, i)
            j = int(choice.mode_idx)
            details, _ = replay(cfg, h, info, choice, saved[i, j])
            row.update(**fd, mode_idx=j, **details)
        rows.append(row)
    print(
        f"{label} checked {n} configurations and peak mode {int(rows[0]['mode_idx'])} of configuration 0",
        flush=True,
    )
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", nargs="+", choices=list(ensembles()))
    ap.add_argument("--first", action="store_true", help="check only configuration 0 per ensemble")
    ap.add_argument("--outdir", type=Path, default=ROOT)
    ap.add_argument("--folder", type=Path, default=ROOT, help="location of the supplied analysis tables")
    ap.add_argument(
        "--existing",
        type=Path,
        help="reuse existing work/data outputs instead of compiling and rebuilding",
    )
    ap.add_argument("--archive", type=Path, default=ROOT / "configurations.zip")
    args = ap.parse_args()
    out = args.outdir
    out.mkdir(parents=True, exist_ok=True)
    if args.archive != ROOT / "configurations.zip" and not args.existing:
        ap.error("supply --existing to compare a different archive")
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        work = args.existing or Path(tmp)
        exe = None if args.existing else build(work)
        rows = []
        for label, params in ensembles().items():
            if args.labels and label not in args.labels:
                continue
            rows.extend(
                test(
                    args.folder,
                    params,
                    work,
                    exe,
                    1 if args.first else int(params["n_cfg"]),
                    args.archive,
                )
            )
    df = pd.DataFrame(rows)
    print("Column maxima")
    print(df.max(numeric_only=True).to_string())
    name = "physics_checks.csv" if not (args.first or args.labels) else "physics_subset.csv"
    df.to_csv(out / name, index=False)


if __name__ == "__main__":
    main()

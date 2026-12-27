#!/usr/bin/env python3
"""Rebuild all reported tables and plots from raw configurations and NEB paths."""
from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path
import zipfile

# Set before importing numerical libraries so a replay uses one CPU thread.
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                  MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1")

import numpy as np

import analyze_tls_v2 as spec
import dw_micro_analysis as paths
from audit_steps import write_audit

BASE = Path(__file__).resolve().parent
# Label, interaction index and number of configurations in the posted design.
DESIGN = [
    ("ipl12_Tp0.70", 0, 6), ("ipl12_Tp0.35", 0, 4), ("ipl12_Tp0.18", 0, 4),
    ("ipl6_Tp0.35", 1, 4), ("ipl6_Tp0.09", 1, 4),
    ("tlj_Tp0.70", 2, 4), ("tlj_Tp0.18", 2, 4),
]


def write_json(dest, obj):
    dest.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def write_rows(dest, rows):
    with dest.open("w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def pack(source, dest):
    """Pack just the deterministic input files, excluding executables and logs."""
    with zipfile.ZipFile(dest, "w") as z:
        for label, _, count in DESIGN:
            for name in [f"cfg_{i:03d}.bin" for i in range(count)] + ["double_wells.csv"]:
                rel = f"{label}/{name}"
                raw = (source / rel).read_bytes()
                if not raw:
                    raise ValueError(f"Empty input {rel}")
                z.writestr(zipfile.ZipInfo(rel), raw, compress_type=zipfile.ZIP_DEFLATED)


def run_one(read, design):
    label, model, ncfg = design
    raw = [read(f"{label}/cfg_{i:03d}.bin") for i in range(ncfg)]
    configs, modes, vecs, old_vecs = spec.refine_ensemble(label, model, raw)
    ens = spec.spectral_summary(label, model, configs, modes, vecs, old_vecs)
    sweep = {f"{lam:.4f}": spec.energy_record(ens, lam) for lam in spec.LAMS}
    sm = sweep[f"{spec.MATCH_LAM:.4f}"]
    eth = sm["E_thr"]
    band_bin = spec.prediction_bin(ens, sm, spec.BIN_LO*eth, spec.BIN_HI*eth)

    # Only after determining the spectral scales and bin, read the path data.
    candidates = paths.read_paths(label, read(f"{label}/double_wells.csv").decode("ascii"))
    accepted = [r for r in candidates if r["accepted"]]
    ens.update(n_dw_raw=len(candidates), n_dw_ok=len(accepted),
               n_dw_multi=sum(r["n_min"] > 0 for r in accepted))
    all_levels = []
    for s in sweep.values():
        recs = [paths.levels(row, s) for row in accepted]
        s["path_labels"] = paths.broad_counts(recs)
        # Any admissible upper edge would have to exceed both the gap and
        # (up to equality) the asymmetry. This is a necessary condition only.
        need = [max(r["gap500"], r["dE"]) / s["W"] for r in recs]
        s["min_required_over_W"] = min(need) if need else None
        s["both_below_W"] = sum(t < 1 for t in need)
        if s is sm:
            band_bin.update(paths.match_counts(ens, sm, band_bin, recs))
            s["matched_bin"] = band_bin
        all_levels.extend(recs)
    ens["lambda_sweep"] = sweep
    print(f"{label:15s} seeds={len(modes):2d} distinct={ens['n_unique']:2d} "
          f"band={ens['n_band_in_I']}/{ens['n_in_I']} "
          f"chi={ens['chi_c_med']:.4f} paths={len(accepted)}/{len(candidates)} "
          f"matched={band_bin['after_cutoff']}", flush=True)
    return configs, modes, vecs, old_vecs, ens, all_levels, paths.boundary_audit(accepted, sweep)


def summarize(ensembles, modes, records):
    def total(key):
        return sum(r[key] for r in ensembles)

    def span(xs):
        vals = list(xs)
        return [min(vals), max(vals)]

    all_s = [s for e in ensembles for s in e["lambda_sweep"].values()]
    matched = [s["matched_bin"] for s in all_s if "matched_bin" in s]
    ranges = {}
    for tag in ("submitted_W_over_E_thr", "W_over_E_thr"):
        ranges[tag] = {}
        for lam in spec.LAMS:
            vals = [s[tag] for s in all_s if s["Lambda"] == lam]
            ranges[tag][f"{lam:.4f}"] = dict(span=span(vals),
                                           valid_edges={str(k): sum(v > k for v in vals)
                                                        for k in (1, 3, 10)})
    micro = paths.microscopic([r for r in records if r["Lambda"] == 0.060])
    return dict(
        n_cfg=total("n_cfg"), n_loc=total("n_loc"), n_unique=total("n_unique"),
        n_in_I=total("n_in_I"), n_band=total("n_band"), n_band_in_I=total("n_band_in_I"),
        n_below_T1=total("n_below_T1"), n_band_fd=total("n_band_fd"),
        n_old_success=sum(r["old_success"] for r in modes),
        n_new_success=sum(r["success"] for r in modes),
        max_grad_inf=max(r["grad_inf"] for r in modes),
        n_paths_raw=total("n_dw_raw"), n_paths=total("n_dw_ok"), n_multi=total("n_dw_multi"),
        energy=ranges, both_below_W=sum(s["both_below_W"] for s in all_s),
        match=dict(Lambda=spec.MATCH_LAM, E_lo=matched[0]["E_lo"], E_hi=matched[0]["E_hi"],
                   u0_span=span(b[e]["u0"] for b in matched for e in ("at_lo", "at_hi")),
                   gap_only=sum(b["gap_only"] for b in matched),
                   screened=sum(b["screened"] for b in matched),
                   after_cutoff=sum(b["after_cutoff"] for b in matched),
                   n_band_evaluable=sum(b["n0_band"] is not None for b in matched)),
        grid=paths.convergence(records), micro=micro,
    )


def analyze(archive, out):
    data = out / "data"
    data.mkdir(parents=True, exist_ok=True)
    ensembles, modes, records, vectors, old_vectors, energy = [], [], [], [], [], []
    boundary = []
    with zipfile.ZipFile(archive) as z:
        for design in DESIGN:
            cs, ms, zs, zos, ens, recs, edges = run_one(z.read, design)
            label = ens["label"]
            write_json(data / f"ens_{label}.json", dict(label=label, configurations=cs))
            write_json(data / f"ens_v2_{label}.json", ens)
            ensembles.append(ens)
            modes.extend(ms)
            vectors.extend(zs)
            old_vectors.extend(zos)
            records.extend(recs)
            boundary.extend(edges)
            for s in ens["lambda_sweep"].values():
                params = {key: x for key, x in s.items() if not isinstance(x, dict)}
                energy.append(dict(label=label, **params, **s["path_labels"]))
    write_rows(data / "modes.csv", modes)
    np.savez_compressed(data / "directions.npz", refined=vectors, replay=old_vectors)
    write_rows(data / "splittings.csv", records)
    write_rows(data / "windows.csv", energy)
    write_rows(data / "boundary.csv", boundary)
    summary = summarize(ensembles, modes, records)
    write_json(data / "summary_v2.json", summary)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=BASE,
                        help="destination for data/ and figures/ (default: next to this script)")
    parser.add_argument("--from-explorer", type=Path, metavar="DIR",
                        help="pack inputs from a fresh explore.sh run in DIR instead of reading raw.zip")
    args = parser.parse_args()
    data = args.out / "data"
    data.mkdir(parents=True, exist_ok=True)
    archive = data / "raw.zip"
    ref = BASE / "data" / "posted_reference.csv"
    if data.resolve() != ref.parent.resolve():
        (data / ref.name).write_bytes(ref.read_bytes())
    if args.from_explorer:
        pack(args.from_explorer, archive)
    elif archive.resolve() != (BASE / "data" / "raw.zip").resolve():
        archive.write_bytes((BASE / "data" / "raw.zip").read_bytes())
    summary = analyze(archive, args.out)
    print("Matched bin", summary["match"])
    write_audit(data)
    from plot_v2_and_micro import make_plots
    make_plots(args.out)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Reanalyze the supplied aggregates and synthetic trials. No simulated modes used."""

import argparse
import csv
from hashlib import sha1
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, linregress
from reproduce import ensembles, detected_reference, posted_reference

ROOT = Path(__file__).resolve().parent
SYNTH_LABELS = ("pipl_lo_1024", "pipl_hi_1024", "ka_1024")
SIZES = [512, 1024, 2048, 4096]
COUNTS = ("K_cc", "K_ws", "K_omp", "K_eff_ws", "K_eff_omp")
TREE = "c674725715084845549bbc84b92fbe75161fb15f"
PARENT_TREE = "33bc2f4e5bd0bafb08fd15f7dff48dc77a0c5b10"


def git_id(kind, data):
    return sha1(f"{kind} {len(data)}\0".encode() + data).hexdigest()


def checked_listing(filename, field, expected):
    with (ROOT / "posted" / filename).open() as f:
        rows = list(csv.DictReader(f))
    names = {r["name"]: r[field] for r in rows}
    tree = b"".join(
        (r["mode"] + " " + r["name"] + "\0").encode() + bytes.fromhex(r[field])
        for r in sorted(rows, key=lambda r: r["name"])
    )
    if git_id("tree", tree) != expected:
        raise ValueError(f"posted tree ID mismatch in {filename}")
    return names


def verify_inputs():
    parent = checked_listing("parent_manifest.csv", "git_tree", PARENT_TREE)
    if parent.get("PC-003908") != TREE or "common" in parent:
        raise ValueError("unexpected directory in the posted parent tree")
    names = checked_listing("manifest.csv", "git_blob", TREE)
    if any(n.endswith(("_modes.csv", ".cfg", ".hpp", ".zip")) for n in names):
        raise ValueError("unexpected historical input")
    inputs = [ROOT / "posted/freq_summary.csv"] + [ROOT / f"synth_{s}.csv" for s in SYNTH_LABELS]
    for stem in ("*_vdos.csv", "*_elastic.csv"):
        inputs.extend(sorted((ROOT / "posted").glob(stem)))
    inputs.append(ROOT / "posted/summarize_and_plot.py")
    for f in inputs:
        if git_id("blob", f.read_bytes()) != names[f.name]:
            raise ValueError(f"posted data changed in {f.name}")
    print(f"Checked both historical directory trees and {len(inputs)} input blob IDs.")


def slopes(summary, dataset):
    rows = []
    for b in [0.5, 1.0]:
        g = summary[summary.label.str.startswith("pipl_lo_") & (summary.bin_fb == b)].sort_values("N")
        if list(g.N) != SIZES:
            raise ValueError("missing PIPL low-temperature size")
        for col in COUNTS:
            y = g[col].to_numpy()
            lr = linregress(np.log(SIZES), np.log(y))
            # N=512 uses a different frequency reference. The three
            # remaining points are equally spaced in log size.
            common = linregress(np.log(SIZES[1:]), np.log(y[1:]))
            row = dict(
                dataset=dataset,
                bin_fb=b,
                metric=col,
                **{f"N{n}": v for n, v in zip(SIZES, y)},
                slope=lr.slope,
                regression_se=lr.stderr,
                R2=lr.rvalue**2,
                slope_1024_up=common.slope,
            )
            rows.append(row)
    return pd.DataFrame(rows)


def synth_stats(ds, label):
    """Keep rows from distinct test families separate, including center definitions."""
    rows = []
    for test, g in ds.groupby("test"):
        row = dict(label=label, test=test, n=len(g))
        if test in ("pure_pw_packet", "single_T_pw", "random_gauss"):
            row["f_pw_est"] = g.f_pw_est.mean()
            for method in ("cc", "ws", "omp", "cr"):
                row["FPR_" + method] = (g["K_" + method] > 0).mean()
            row["mean_K_ws"] = g.K_ws.mean()
            row["mean_K_cr"] = g.K_cr.mean()
            row["p99_max_s"] = g.max_s_res.quantile(0.99)
            row["p99_omp2"] = g.max_omp_corr2.quantile(0.99)
        else:
            row["f_pw_mae"] = abs(g.f_pw_est - g.f_pw_true).mean()
            for method in ("K_cc", "K_ws", "K_omp", "K_cr", "K_ws_abs", "K_cc_abs", "K_omp_abs"):
                if method in g and g[method].notna().all():
                    row[method + "_mae"] = abs(g[method] - g.K_true).mean()
                    row[method + "_rho"] = spearmanr(g.K_true, g[method]).statistic
            row["center_method"] = "WS" if test == "eshelby_plus_pw" else "OMP"
            row["recall"] = g.center_recall.mean()
            row["precision"] = g.center_prec.mean()
            residual = 1.0 - g.f_pw_est
            if min(residual) <= 0 or (g.f_qlv_omp > residual + 1e-10).any():
                raise ValueError("invalid residual")
            row["mean_explained"] = (g.f_qlv_omp / residual).mean()
            row["ratio_of_means"] = g.f_qlv_omp.mean() / residual.mean()
            one = g[g.K_true == 1]
            row["n_single"] = len(one)
            row["K_omp_single"] = one.K_omp.mean()
            row["K_ws_single"] = one.K_ws.mean()
            row["K_cc_single"] = one.K_cc.mean()
            row["f_pw_est_no_pw"] = g[g.f_pw_true == 0].f_pw_est.mean()
        rows.append(row)
    return rows


def synth_breakdown(ds, label):
    es = ds[ds.test == "eshelby_plus_pw"].copy()
    es["explained"] = es.f_qlv_omp / (1.0 - es.f_pw_est)
    rows = []
    for k, g in es.groupby("K_true"):
        for f, sub in [("all", g), *g.groupby("f_pw_true")]:
            rows.append(
                dict(
                    label=label,
                    K_true=k,
                    f_pw_true=f,
                    n=len(sub),
                    **sub[
                        [
                            "K_cc",
                            "K_ws",
                            "K_omp",
                            "K_cr",
                            "K_omp_abs",
                            "f_pw_est",
                            "explained",
                            "center_recall",
                            "center_prec",
                        ]
                    ]
                    .mean()
                    .to_dict(),
                )
            )
    return rows


def audit(out):
    out.mkdir(parents=True, exist_ok=True)
    verify_inputs()
    d = pd.read_csv(ROOT / "posted/freq_summary.csv")
    refs = []
    for label, par in ensembles().items():
        anchor = par["anchor"]
        peak = detected_reference(ROOT / "posted", anchor)
        ref = posted_reference(label)
        if abs(ref - peak) > 5.1e-5:
            raise ValueError(f"inconsistent posted reference for {label}")
        refs.append(dict(label=label, anchor=anchor, detected=peak, reference=ref))
    pd.DataFrame(refs).to_csv(out / "posted_references.csv", index=False)
    fit = slopes(d, "posted")
    fit.to_csv(out / "posted_scaling.csv", index=False)
    print(fit.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
    cols = [
        "label",
        "N",
        "bin_fb",
        "n_cfg",
        "n_modes",
        "om_mean",
        "om_over_wBP_mean",
        "f_pw",
        "f_res",
        "K_cc",
        "K_ws",
        "K_omp",
        "K_omp_abs",
        "K_omp_1pct",
        "f_qlv_omp",
    ]
    sub = d.loc[
        (d.bin_fb == 1) | ((d.label.str.startswith("pipl_lo_")) & d.bin_fb.isin([0.22, 0.5])), cols
    ].copy()
    # Integer sums provide an arithmetic check on the archived means. They
    # do not determine which count belongs to an individual eigenvector.
    for col in ("K_cc", "K_ws", "K_omp", "K_omp_abs", "K_omp_1pct"):
        raw = sub[col] * sub.n_modes
        np.testing.assert_allclose(raw, np.rint(raw), rtol=0, atol=1.0e-8)
        sub[col + "_sum"] = np.rint(raw).astype(int)
    sub["ratio_of_means"] = sub.f_qlv_omp / sub.f_res
    sub.to_csv(out / "posted_comparison.csv", index=False)
    print(sub.round(5).to_string(index=False))
    syn, by_k = [], []
    for label in SYNTH_LABELS:
        ds = pd.read_csv(ROOT / f"synth_{label}.csv")
        syn.extend(synth_stats(ds, label))
        by_k.extend(synth_breakdown(ds, label))
    s = pd.DataFrame(syn)
    s.to_csv(out / "synth_summary.csv", index=False)
    pd.DataFrame(by_k).to_csv(out / "eshelby_by_count.csv", index=False)
    print(
        s.loc[
            s.test == "eshelby_plus_pw",
            [
                "label",
                "n",
                "K_omp_rho",
                "K_omp_mae",
                "K_omp_single",
                "mean_explained",
                "ratio_of_means",
                "f_pw_est_no_pw",
                "K_ws_rho",
                "K_cr_rho",
            ],
        ].to_string(index=False)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--outdir", type=Path, default=ROOT)
    audit(p.parse_args().outdir)

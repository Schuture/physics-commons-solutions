#!/usr/bin/env python3
"""Offline release checks. Recompute reported statistics from the included rows.

No C++ or eigensolver needed. See verify_physics.py for the coordinate-based
checks, including a separate extraction of a mode per ensemble.
"""

import argparse
import gzip
import json
import os
from pathlib import Path
from zipfile import ZipFile

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
import pandas as pd
from audit_posted import ROOT, SYNTH_LABELS, SIZES, COUNTS, verify_inputs
from reproduce import ensembles, posted_reference, detected_reference


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def equal(a, b, tol=1.0e-9):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol, equal_nan=False)


def check_historical(folder):
    verify_inputs()
    fits = pd.read_csv(folder / "posted_scaling.csv")
    original = pd.read_csv(ROOT / "posted/freq_summary.csv")
    check_fits(original, fits)
    comparison = pd.read_csv(folder / "posted_comparison.csv")
    for _, row in comparison.iterrows():
        old = original.loc[(original.label == row.label) & (original.bin_fb == row.bin_fb)].iloc[0]
        for col in comparison.columns.difference(["label", "ratio_of_means"]):
            if col.endswith("_sum"):
                equal(int(row[col]), row[col])
                equal(row[col] / row.n_modes, old[col.removesuffix("_sum")])
            else:
                equal(row[col], old[col])
        equal(row.ratio_of_means, old.f_qlv_omp / old.f_res)
    controls = pd.read_csv(folder / "synth_summary.csv")
    by_count = pd.read_csv(folder / "eshelby_by_count.csv", dtype={"f_pw_true": str})
    for label in SYNTH_LABELS:
        d = pd.read_csv(ROOT / f"synth_{label}.csv")
        part = controls[controls.label == label].set_index("test")
        require(len(d) == 360 and len(part) == 5, "synthetic trial totals")
        for test, g in d.groupby("test"):
            row = part.loc[test]
            equal(len(g), row.n)
            if test in ("eshelby_plus_pw", "dict_qlm_plus_pw"):
                r = g.K_true.rank(method="average")
                for metric in ("K_omp", "K_ws", "K_cc", "K_cr"):
                    rr = g[metric].rank(method="average")
                    equal(r.corr(rr), row[metric + "_rho"])
                    equal((g[metric] - g.K_true).abs().mean(), row[metric + "_mae"])
                one = g[g.K_true == 1]
                equal([len(one), one.K_omp.mean()], [30, row.K_omp_single])
                equal(
                    np.mean([v / (1.0 - w) for v, w in zip(g.f_qlv_omp, g.f_pw_est)]), row.mean_explained
                )
                equal(g.f_qlv_omp.sum() / (1.0 - g.f_pw_est).sum(), row.ratio_of_means)
                equal(g.center_recall.mean(), row.recall)
                equal(g.center_prec.mean(), row.precision)
                equal(g.loc[g.f_pw_true == 0, "f_pw_est"].mean(), row.f_pw_est_no_pw)
                if test == "eshelby_plus_pw":
                    require(row.center_method == "WS", "Eshelby center metric")
                    eq = by_count.loc[by_count.label == label]
                    require(len(eq) == 20 and len(g) == 150, "Eshelby design")
                    for _, entry in eq.iterrows():
                        h = g[g.K_true == entry.K_true]
                        if entry.f_pw_true != "all":
                            h = h[h.f_pw_true == float(entry.f_pw_true)]
                        equal(
                            [len(h), h.K_cc.mean(), h.K_omp.mean()], [entry.n, entry.K_cc, entry.K_omp]
                        )
                        equal((h.f_qlv_omp / (1 - h.f_pw_est)).mean(), entry.explained)
            else:
                for method in ("cc", "ws", "omp", "cr"):
                    equal((g["K_" + method] > 0).mean(), row["FPR_" + method])


def check_fits(freq, fits):
    for b in (0.5, 1.0):
        g = freq[(freq.bin_fb == b) & freq.label.str.startswith("pipl_lo_")].sort_values("N")
        equal(g.N, SIZES)
        x = np.log2(np.array(SIZES, dtype=float))
        X = np.column_stack((np.ones(4), x))
        for col in COUNTS:
            y = np.log2(g[col].to_numpy())
            a, slope = np.linalg.lstsq(X, y, rcond=None)[0]
            row = fits[(fits.metric == col) & (fits.bin_fb == b)].iloc[0]
            equal(row.slope, slope)
            equal(row.slope_1024_up, (y[-1] - y[1]) / 2)
            equal(row.R2, 1.0 - np.sum((y - a - slope * x) ** 2) / np.sum((y - y.mean()) ** 2))
            equal([row["N" + str(n)] for n in SIZES], g[col])


def check_paired_intervals(folder, tables):
    """Check bootstrap percentiles with the four-point base-two slope formula."""
    rng = np.random.default_rng(3908)
    log_means = []
    for n in SIZES:
        data = pd.read_csv(folder / f"pipl_lo_{n}_modes.csv")
        n_cfg = data.cfg_id.nunique()
        totals = np.zeros((n_cfg, 2, 1 + len(COUNTS)))
        for row in data[data.bin_fb.isin([0.5, 1.0])].itertuples(index=False):
            totals[row.cfg_id, int(row.bin_fb == 1.0)] += [1, *(getattr(row, k) for k in COUNTS)]
        require((totals[:, :, 0] > 0).all(), "missing half or peak window")
        reps = rng.multinomial(n_cfg, [1 / n_cfg] * n_cfg, size=4000)
        draws = (totals[None, ...] * reps[:, :, None, None]).sum(axis=1)
        log_means.append(np.log2(draws[:, :, 1:] / draws[:, :, :1]))
    a, b, c, d = log_means
    beta = (-3 * a - b + c + 3 * d) / 10
    stats = pd.read_csv(tables / "scaling_bootstrap.csv").set_index(["metric", "window"])
    base = pd.read_csv(tables / "scaling.csv").set_index(["metric", "bin_fb"])
    require(len(stats) == 3 * len(COUNTS), "number of paired intervals")
    for j, metric in enumerate(COUNTS):
        half, peak = (base.at[(metric, b), "slope"] for b in (0.5, 1.0))
        for name, estimate, draws in [
            ("half", half, beta[:, 0, j]),
            ("peak", peak, beta[:, 1, j]),
            ("peak_minus_half", peak - half, beta[:, 1, j] - beta[:, 0, j]),
        ]:
            s = stats.loc[(metric, name)]
            equal([s.slope, s.draws_used], [estimate, len(draws)])
            equal([s.lo, s.hi], np.percentile(draws, [2.5, 97.5]))
    print("Checked paired configuration resampling and all 30 slope interval endpoints")


def check_new_controls(folder, tables):
    """The replay can optionally include a fresh synthetic control per background."""
    labels = [lab for lab in SYNTH_LABELS if (folder / f"{lab}_synth.csv").is_file()]
    if not labels and folder.resolve() != ROOT:
        return
    require(len(labels) == len(SYNTH_LABELS), "missing synthetic background")
    summary = pd.read_csv(tables / "new_synth_summary.csv").set_index(["label", "test"])
    for lab in labels:
        df = pd.read_csv(folder / f"{lab}_synth.csv")
        g = df[df.test == "eshelby_plus_pw"]
        row = summary.loc[(lab, "eshelby_plus_pw")]
        equal([len(g), (g.K_true == 1).sum()], [150, 30])
        equal(g.K_true.rank().corr(g.K_omp.rank()), row.K_omp_rho)
        equal(g.loc[g.K_true == 1, "K_omp"].mean(), row.K_omp_single)
        equal((g.f_qlv_omp / (1 - g.f_pw_est)).mean(), row.mean_explained)
    print("Checked the separate Eshelby rerun on all three new backgrounds")


def effective(w):
    return sum(w) ** 2 / sum(x * x for x in w) if len(w) else 0.0


def check_components(path, peak):
    ids = set()
    lookup = peak.set_index(["cfg_id", "mode_idx"]).to_dict("index")
    with gzip.open(path, "rt") as f:
        for line in f:
            c = json.loads(line)
            key = c["cfg_id"], c["mode_idx"]
            require(key in lookup and key not in ids, f"component key {path} {key}")
            ids.add(key)
            row = lookup[key]
            equal(c["omega"], row["omega"])
            for method in ("cc", "ws"):
                w = c[method + "_weights"]
                centers = c[method + "_centers"]
                require(
                    len(set(centers)) == len(centers) == len(w) == row["K_" + method],
                    f"{path} {key} patch counts",
                )
                require(
                    all(0 <= j < row["N"] for j in centers)
                    and sum(w) <= 1.0 + 1.0e-10
                    and all(x > 0 for x in w),
                    f"{path} {key} patches",
                )
                equal(effective(w), row["K_eff_" + method])
            sel = c["atom_ids"]
            w = np.array(c["loo_weights"])
            require(
                len(set(sel))
                == len(sel)
                == len(w)
                == len(c["coefficients"])
                == len(c["atom_centers"])
                == row["K_omp"],
                f"{path} {key} atom counts",
            )
            require(
                all(0 <= j < row["M_dict"] for j in sel)
                and np.isfinite(c["coefficients"]).all()
                and (w >= 0.0).all(),
                f"{path} {key} atoms",
            )
            active = w[w >= row["theta_abs"]]
            equal(
                [len(active), sum(w >= 0.01), effective(w), effective(active)],
                [row["K_omp_abs"], row["K_omp_1pct"], row["K_eff_omp"], row["K_eff_omp_abs"]],
            )
    require(len(ids) == len(lookup), f"{path} missing components")
    return len(ids)


def check_table(d, params, ref, tail=True):
    n = int(params["N"])
    require(len(d) > 0 and np.isfinite(d.to_numpy()).all(), "missing or nonfinite mode data")
    require(all(d.N == n), "size mismatch")
    require(not d.duplicated(["cfg_id", "mode_idx", "bin_fb"]).any(), "duplicate within window")
    if tail:
        groups = d[d.bin_fb < 0].groupby("cfg_id")
        equal(sorted(groups.groups), np.arange(int(params["n_cfg"])))
        for _, g in groups:
            equal(sorted(g.mode_idx), np.arange(8))
    equal(d.is_lowest_tail, (d.bin_fb < 0).astype(int))
    equal(d.omega / d.om_over_wBP, ref)
    equal(d.w_ref, ref)
    r = d[d.bin_fb > 0]
    require((np.abs(r.om_over_wBP / r.bin_fb - 1) <= 0.10000000001).all(), "window membership")
    require(r.groupby(["cfg_id", "bin_fb"]).size().max() <= int(params["modes_per_bin"]), "cap")
    equal(d.f_pw + d.f_res, 1.0)
    equal(d.f_qlv_omp + d.f_unexpl_omp, d.f_res)
    equal(d.theta_abs, 3.0 * np.log(d.M_dict) / n)
    equal(d.M_pw / (2 * n), d.f_pw_null)
    equal(d.N_PR, d.PR * n)
    require((d.eig_resid < 1.0e-7).all(), "eigensolver residual")
    require(
        (d[["f_res", "f_pw", "f_qlv_omp", "f_unexpl_omp"]] >= -1.0e-10).all().all(), "negative fraction"
    )
    require((d.f_res > 0).all(), "zero residual")
    for col in [k for k in d if k.startswith("K_") and not k.startswith("K_eff_")]:
        require((d[col] >= 0).all() and (d[col] % 1 == 0).all(), col + " count bounds")
        eff = "K_eff_" + col[2:]
        if eff in d:
            require((d[eff] <= d[col] + 1.0e-9).all(), col + " effective counts")
    require((d.K_omp >= d.K_omp_abs).all() and (d.K_omp >= d.K_omp_1pct).all(), "OMP subsets")
    unique = d.drop_duplicates(["cfg_id", "mode_idx"])
    require(not unique.duplicated(["cfg_id", "omega"]).any(), "mode identity")
    for _, g in unique.groupby("cfg_id"):
        require((np.diff(g.sort_values("mode_idx").omega) > 0).all(), "mode ordering")
    return len(unique)


def check_summary(g, row):
    equal(len(g), row.n_modes)
    if "n_cfg" in row:
        equal(g.cfg_id.nunique(), row.n_cfg)
    for col in set(g.columns) & set(row.index) - {"bin_fb", "is_lowest_tail"}:
        if col == "label":
            continue
        equal(g[col].sum() / len(g), row[col])
    equal(sum(g.f_qlv_omp / g.f_res) / len(g), row.mean_explained)
    equal(g.f_qlv_omp.sum() / g.f_res.sum(), row.ratio_of_means)
    if "K_omp_median" in row:
        equal(np.median(g.K_omp), row.K_omp_median)
    if "om_mean" in row:
        equal(
            [g.omega.mean(), g.om_over_wBP.mean(), g.f_pw_null.mean()],
            [row.om_mean, row.om_over_wBP_mean, row.M_pw_frac],
        )
    for first, second in (
        ("K_cc", "K_omp"),
        ("K_ws", "K_omp"),
        ("K_ws_abs", "K_omp_abs"),
        ("f_res", "f_qlv_omp"),
    ):
        name = f"rho_{first}_{second}"
        if name in row:
            equal(g[first].rank().corr(g[second].rank()), row[name])


def check_label(label, params, folder, archives, summary=None):
    modes = pd.read_csv(folder / (label + "_modes.csv"))
    n = int(params["n_cfg"])
    actual = check_table(modes, params, posted_reference(label))
    refit = pd.read_csv(folder / (label + "_refit.csv"))
    check_table(refit, params, detected_reference(folder, params["anchor"]), tail=False)
    combined = pd.concat([modes, refit])
    repeated = combined[combined.duplicated(["cfg_id", "mode_idx"], keep=False)]
    fixed = list(set(modes.columns) - {"bin_fb", "w_ref", "is_lowest_tail", "om_over_wBP"})
    if len(repeated):
        group = repeated.groupby(["cfg_id", "mode_idx"])[fixed]
        spread = group.max() - group.min()
        mismatch = np.argwhere(spread.to_numpy() > 1.0e-9)
        if mismatch.size:
            i, j = mismatch[0]
            cid, mid = spread.index[i]
            raise ValueError(
                f"{label} configuration {cid}, mode {mid}: "
                f"{spread.columns[j]} differs between window entries"
            )
    npeak = check_components(folder / (label + "_components.jsonl.gz"), modes[modes.bin_fb == 1.0])
    e = pd.read_csv(folder / (label + "_elastic.csv")).set_index("cfg_id")
    equal(sorted(e.index), np.arange(n))
    equal(e.n_neg, 0)
    require((e.min_pivot > 0).all() and e.translation_error.max() < 1.0e-9, "stability")
    equal(modes.G, modes.cfg_id.map(e.G))
    if archives is not None:
        for i in range(n):
            require(
                archives.getinfo(f"{label}/c{i}.cfg").file_size == 24 + 28 * int(params["N"]),
                "archived coordinate length",
            )
    if summary:
        for name, df in [("freq_summary", modes), ("reference_check", refit)]:
            sub = summary[name]
            sub = sub[sub.label == label].set_index("bin_fb")
            equal(sorted(sub.index), sorted(set(df[df.bin_fb > 0].bin_fb)))
            for b, row in sub.iterrows():
                check_summary(df[df.bin_fb == b], row)
        peak = summary["peak_summary"].set_index("label").loc[label]
        check_summary(modes[modes.bin_fb == 1.0], peak)
        tail = summary["tail_summary"].set_index("label").loc[label]
        check_summary(modes[modes.bin_fb < 0], tail)
        noL = summary["freq_summary_noL"]
        for _, row in noL[noL.label == label].iterrows():
            check_summary(modes[(modes.bin_fb == row.bin_fb) & (modes.f_L < 0.05)], row)
        sample = summary["sample_summary"].set_index("label").loc[label]
        equal(
            [sample.n_cfg, sample.mode_rows, sample.distinct_modes, sample.n_peak, sample.n_half],
            [n, len(modes), actual, npeak, (modes.bin_fb == 0.5).sum()],
        )
        equal(
            [sample.max_eig_resid, sample.min_pivot, sample.max_tr_err],
            [modes.eig_resid.max(), e.min_pivot.min(), e.tr_err.max()],
        )
    print(
        f"{label}: {n} configurations, {len(modes)} rows, {actual} distinct modes, {npeak} peak records"
    )
    return np.array([n, len(modes), actual, npeak])


def check_result(folder, summary):
    """Compare the machine-readable rounded claims with the checked tables."""
    result = json.loads((ROOT / "result.json").read_text())
    for name, table in (("posted_pipl_lo", "posted_scaling"), ("rerun_pipl_lo", "scaling")):
        data = result[name]
        fits = pd.read_csv(folder / (table + ".csv"))
        equal(data["N"], SIZES)
        for window, b in (("half", 0.5), ("peak", 1.0)):
            fit = fits[fits.bin_fb == b].set_index("metric")
            equal(data["K_omp_" + window], [round(fit.loc["K_omp", f"N{n}"], 5) for n in SIZES])
            for col in COUNTS:
                equal(data["slopes_" + window][col], round(fit.loc[col, "slope"], 6))
    syn = pd.read_csv(folder / "synth_summary.csv")
    targets = result["posted_eshelby"]
    h = syn[syn.test == "eshelby_plus_pw"].set_index("label").loc[targets["labels"]]
    equal(h.n, targets["trials_per_label"])
    equal(h.n_single, targets["single_defect_trials_per_label"])
    equal(h.K_omp_rho.round(3), targets["K_omp_spearman"])
    equal(h.K_omp_single.round(2), targets["K_omp_mean_for_one_defect"])
    equal(h.mean_explained.round(6), targets["mean_f_qlv_omp_over_one_minus_f_pw_est"])
    data = result["rerun"]
    peak = summary["peak_summary"].set_index("label").loc[data["labels"]]
    equal(peak.n_cfg, data["n_cfg"])
    equal(peak.n_modes, data["n_peak"])
    equal(peak.n_modes.sum(), data["n_peak_total"])
    equal(summary["sample_summary"].distinct_modes.sum(), data["distinct_modes"])
    equal(peak.mean_explained.round(6), data["peak_mean_f_fit_over_f_res"])
    equal(peak.ratio_of_means.round(6), data["peak_ratio_of_means"])
    print("Checked result.json against historical and replacement tables")


def compare_replay(label, folder):
    """Compare individual modes and selected peak atoms, beyond consistency of means."""
    for name in ("modes", "refit"):
        filename = f"{label}_{name}.csv"
        keys = ["cfg_id", "bin_fb", "mode_idx"]
        reference, trial = (
            pd.read_csv(base / filename).set_index(keys).sort_index() for base in (ROOT, folder)
        )
        pd.testing.assert_index_equal(trial.index, reference.index)
        pd.testing.assert_index_equal(trial.columns, reference.columns)
        for col in reference:
            if col.startswith("K_") and not col.startswith("K_eff"):
                np.testing.assert_array_equal(trial[col], reference[col])
            else:
                np.testing.assert_allclose(trial[col], reference[col], atol=1.0e-7, rtol=1.0e-8)

    def components(base):
        with gzip.open(base / f"{label}_components.jsonl.gz", "rt") as f:
            return {(c["cfg_id"], c["mode_idx"]): c for c in map(json.loads, f)}

    ref, trial = components(ROOT), components(folder)
    require(ref.keys() == trial.keys(), f"{label} peak record keys")
    for key, saved in ref.items():
        for field in ("atom_ids", "cc_centers", "ws_centers"):
            require(trial[key][field] == saved[field], f"{label} {key} {field} changed")
        for field in ("coefficients", "loo_weights", "cc_weights", "ws_weights", "atom_centers"):
            np.testing.assert_allclose(trial[key][field], saved[field], atol=1.0e-7, rtol=1.0e-8)
    print(f"{label} matched reference mode tables and selected peak components")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tables", type=Path, default=ROOT, help="recomputed summary directory to check")
    p.add_argument("--modes", type=Path, default=ROOT, help="directory with raw mode tables")
    p.add_argument(
        "--compare_release", action="store_true", help="also compare --modes with the shipped rows"
    )
    p.add_argument(
        "--labels", nargs="+", choices=list(ensembles()), help="subset check of raw rows only"
    )
    args = p.parse_args()
    if args.compare_release and args.modes.resolve() == ROOT:
        p.error("provide the replay analysis directory with --modes")
    check_historical(args.tables)
    summary = None
    archive = None
    if not args.labels:
        summary = {
            f: pd.read_csv(args.tables / (f + ".csv"))
            for f in [
                "freq_summary",
                "reference_check",
                "tail_summary",
                "peak_summary",
                "freq_summary_noL",
                "sample_summary",
            ]
        }
        check_fits(summary["freq_summary"], pd.read_csv(args.tables / "scaling.csv"))
        check_fits(summary["reference_check"], pd.read_csv(args.tables / "reference_scaling.csv"))
        archive = ZipFile(ROOT / "configurations.zip")
        require(archive.testzip() is None, "damaged coordinate archive")
    totals = np.zeros(4, dtype=int)
    for lab, params in ensembles().items():
        if args.labels and lab not in args.labels:
            continue
        totals += check_label(lab, params, args.modes, archive, summary)
        if args.compare_release:
            compare_replay(lab, args.modes)
    if not args.labels:
        equal(len(archive.namelist()), totals[0])
        archive.close()
        s = summary["sample_summary"]
        equal(s[["n_cfg", "mode_rows", "distinct_modes", "n_peak"]].sum().values, totals)
        p = pd.read_csv(ROOT / "preparation.csv")
        require(len(p) == totals[0] and p.fmax.max() <= 1.0e-11, "preparation")
        check_paired_intervals(args.modes, args.tables)
        check_new_controls(args.modes, args.tables)
        check_result(args.tables, summary)
    print("Verified totals (configurations, mode-window rows, distinct modes, peak records)", *totals)


if __name__ == "__main__":
    main()

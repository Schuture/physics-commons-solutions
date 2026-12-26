#!/usr/bin/env python3
"""Reproduce the PC-002218 revision from the archived summaries.

No WHAM fits to synthetic windows and no rescaling of the archived point errors.
Negative first-passage times denote missed crossings, not observations at zero.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.stats import chi2, t as student

ROOT = Path(__file__).resolve().parent
SIZES = {0.58: (500, 1000, 2000, 4000, 8000), 0.65: (500, 1000, 2000, 4000)}
TEMPS = (0.40, 0.46, 0.52, 0.58, 0.65)
CLOCKS = ("t_n15", "t_n25", "t_n40", "t_qb40")
# These are the reported comparison bins, not optima chosen by this script.
# Use the nearest *bin centre* for continuous variables.
PROFILES = (
    ("T0.58", "nmax", 1000, 60),
    ("N1000_nqb", "nmax_q6bar", 1000, 64),
    ("N1000_Q6", "Q6", 1000, 0.106),
    ("N1000_u", "u", 1000, -6.049),
    ("N500_nmax", "nmax", 500, 38),
)


def numeric(path, **kwargs):
    return np.genfromtxt(path, names=True, delimiter=",", ndmin=1, **kwargs)


def tokens(line):
    return dict(tok.split("=", 1) for tok in line.split() if "=" in tok)


def archive(src, T, N):
    stem = f"N{N}_T{T:.2f}" if N == 1000 else f"T{T:.2f}_N{N}"
    return src / ("mfpt_" + stem + ".csv")


def average(x):
    """Mean and across-replicate standard error for an explicitly selected sample."""
    x = np.asarray(x, dtype=float)
    assert x.ndim == 1 and len(x) >= 2 and np.isfinite(x).all()
    return np.mean(x), np.std(x, ddof=1) / np.sqrt(len(x))


def write_table(out, name, rows):
    def show(v):
        if isinstance(v, (float, np.floating)):
            return format(v, ".10g") if np.isfinite(v) else ""
        return v

    with (out / (name + ".csv")).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            assert row.keys() == rows[0].keys()
            writer.writerow({k: show(v) for k, v in row.items()})


def fit_sizes(sizes, times, ses):
    """Descriptive WLS with supplied SEs. No fit parameter is converted to a rate."""
    x, y, e = [np.asarray(v, dtype=float) for v in (sizes, times, ses)]
    design = np.column_stack((np.ones_like(x), 1 / x))
    w = e**-2
    coef = np.linalg.solve(design.T @ (w[:, None] * design), design.T @ (w * y))
    mu = np.average(y, weights=w)
    flat = np.sum(w * (y - mu) ** 2)
    residual = np.sum(w * (y - design @ coef) ** 2)
    return dict(
        flat_mean=mu,
        chi2_flat=flat,
        df_flat=len(x) - 1,
        nominal_p_flat=chi2.sf(flat, len(x) - 1),
        lag=coef[0],
        A=coef[1],
        chi2_inverse=residual,
        df_inverse=len(x) - 2,
    )


def endpoint_interval(a, b):
    """Approximate two-sided 95% Welch interval for the small-minus-large mean."""
    ma, sa = average(a)
    mb, sb = average(b)
    se2 = sa**2 + sb**2
    df = se2**2 / (sa**4 / (len(a) - 1) + sb**4 / (len(b) - 1))
    width = student.ppf(0.975, df) * np.sqrt(se2)
    return dict(
        difference=ma - mb, SE=np.sqrt(se2), df=df, low_95=ma - mb - width, high_95=ma - mb + width
    )


def kinetics(src, out):
    rows, fits, contrasts = [], [], []
    for T, sizes in SIZES.items():
        boxes = [numeric(archive(src, T, n)) for n in sizes]
        for n, d in zip(sizes, boxes):
            assert len(np.unique(d["seed"])) == len(d)
            assert np.all(
                (0 < d["t_n15"]) & (d["t_n15"] <= d["t_n25"]) & (d["t_n25"] <= d["t_n40"])
            )
            row = dict(T=T, N=n, seeds=len(d))
            for key in (*CLOCKS, "t_fs05", "n_nuc_at_40"):
                assert np.all(d[key] > 0), (T, n, key, "incomplete")
                assert key == "n_nuc_at_40" or np.all(d[key] <= d["t_end"])
                row[key], row[key + "_SE"] = average(d[key])
            row["before_5pct"] = np.sum(d["t_n40"] < d["t_fs05"])
            row["multiple_ge10_at40"] = np.sum(d["n_nuc_at_40"] >= 2)
            row["n60_hits"] = np.sum(d["t_n60"] > 0)
            assert np.array_equal(d["n_nuc_at_60"] > 0, d["t_n60"] > 0)
            row["clusters_ge10_at60_hits"] = d["n_nuc_at_60"][d["t_n60"] > 0].mean()
            rows.append(row)
        for key in CLOCKS:
            y, se = zip(*(average(d[key]) for d in boxes))
            fits.append(dict(T=T, clock=key, **fit_sizes(sizes, y, se)))
            a, b = boxes[0][key], boxes[-1][key]
            contrasts.append(
                dict(T=T, clock=key, N1=sizes[0], N2=sizes[-1], **endpoint_interval(a, b))
            )
        print(f"T={T:.2f}, N={sizes[0]} to {sizes[-1]}, seeds={sum(map(len, boxes))}")
        for f in fits[-len(CLOCKS) :]:
            print(
                f"  {f['clock']:7s} flat {f['chi2_flat']:.2f}/{f['df_flat']}  "
                f"nominal p={f['nominal_p_flat']:.4g}   lag+A/N "
                f"{f['chi2_inverse']:.2f}/{f['df_inverse']}"
            )
    write_table(out, "kinetics", rows)
    write_table(out, "fits", fits)
    write_table(out, "endpoint_contrasts", contrasts)


def restricted_times(src, out):
    """Put the archived observations on the horizon of the new quenches.

    A known crossing after the cap contributes the full cap. This analysis
    does not convert an early missed crossing to a false event at the cap.
    """
    rows = []
    for t in TEMPS:
        for n in SIZES.get(t, (1000,)):
            d = numeric(archive(src, t, n))
            row = dict(T=t, N=n, runs=len(d))
            for m in (15, 25, 40):
                x = d[f"t_n{m}"]
                assert np.all((x > 0) | (d["t_end"] >= 40))
                hit = (x > 0) & (x <= 40)
                row[f"hits{m}"] = int(hit.sum())
                row[f"capped{m}"], row[f"capped{m}_SE"] = average(np.where(hit, x, 40))
            rows.append(row)
    write_table(out, "archive_restricted", rows)


def relaxation(src, out):
    lines = [
        tokens(s)
        for s in (src / "liq_eq_p568.txt").read_text().splitlines()
        if s.startswith("LIQ_EQ ")
    ]
    rows = []
    for T in TEMPS:
        data = numeric(archive(src, T, 1000))
        d = [s for s in lines if float(s["T"]) == T]
        valid = [float(s["tau_alpha"]) for s in d if float(s["tau_alpha"]) > 0]
        assert len(d) == 3 and len(data) == 24
        missing = [s for s in d if float(s["tau_alpha"]) < 0]
        assert len(missing) <= 1 and np.all(data["t_n40"] > 0)
        r = dict(T=T, N=1000, seeds=len(data), relaxations=len(valid), liq_seeds=len(d))
        r["alpha"], r["alpha_SE"] = average(valid)
        r["t_n40"], r["t_n40_SE"] = average(data["t_n40"])
        v = data["t_n60"]
        good = v > 0
        r["hits60"] = good.sum()
        r["t_n60_hits"], r["t_n60_hits_SE"] = average(v[good])
        r["censor_at"] = data["t_end"][~good][0] if not good.all() else ""
        # Restricted mean is available when all non-hits were observed to the cap.
        assert np.all(data["t_end"][~good] >= 80)
        r["restricted60_80"], r["restricted60_80_SE"] = average(np.where(good, v.clip(max=80), 80))
        r["hit_ratio60"] = r["t_n60_hits"] / r["alpha"]
        r["cv_shift60_hits"] = np.std(v[good], ddof=1) / (
            v[good].mean() - np.percentile(v[good], 10)
        )
        r["last_Fs_missing"] = float(missing[0]["last_fs"]) if missing else ""
        r["last_lag_missing"] = float(missing[0]["last_t"]) if missing else ""
        r["stop_time_missing"] = 0.005 * int(missing[0]["xtal_step"]) if missing else ""
        rows.append(r)
    write_table(out, "relaxation", rows)
    cx = numeric(src / "cx_p568_nph2.csv", skip_header=1)
    tail = cx[(cx["t"] >= 60) & (cx["t"] <= 125)]
    write_table(
        out,
        "coexistence",
        [
            dict(
                frames=len(tail),
                T_mean=tail["T_inst"].mean(),
                T_sd=tail["T_inst"].std(ddof=1),
                Pz_mean=tail["Pz_inst"].mean(),
                mean_solid=tail["nsolid"].mean(),
            )
        ],
    )
    e = numeric(Path(str(archive(src, 0.58, 1000)) + ".ens.csv"))
    part = e[(e["t"] >= 0.1) & (e["t"] <= 12)]
    assert np.all(part["cnt"] == 24) and np.all(part["S_avg"] > 0)
    write_table(
        out,
        "early",
        [
            dict(
                first=part["t"][0],
                last=part["t"][-1],
                seeds=24,
                S_min=part["S_avg"].min(),
                S_max=part["S_avg"].max(),
                S_first=part["S_avg"][0],
                S_last=part["S_avg"][-1],
                rho_first=part["rho"][0],
                rho_last=part["rho"][-1],
            )
        ],
    )


def profiles(src, out):
    results, common, bins = [], [], []
    for tag, cv, N, at in PROFILES:
        wham = numeric(src / f"wham_{tag}_fes_cv.csv")
        x, y, s = wham["cv"], wham["F_kBT"], wham["F_err"]
        lo, k = np.nanargmin(y), np.argmin(abs(x - at))
        assert np.isfinite(y[k]) and abs(x[k] - at) <= 0.5 * np.median(np.diff(x)) + 1e-9
        assert np.isclose(y[lo], 0)
        ok = np.isfinite(y)
        gaps = " ".join(f"{xx:.8g}" for xx in x[~ok])
        results.append(
            dict(
                tag=tag,
                N=N,
                biased_coordinate=cv,
                reference=x[lo],
                target=x[k],
                rise=y[k] - y[lo],
                F_err_target=s[k],
                first=x[0],
                last=x[-1],
                empty_bins=gaps,
                finite_without_err=np.sum(ok & ~np.isfinite(s)),
            )
        )
        print(
            f"{tag}: {x[lo]:.6g} -> {x[k]:.6g}  rise={y[k] - y[lo]:.4f}  "
            f"F_err={s[k]:.4f}  empty={gaps or 'none'}"
        )
        for xx, yy, ss in zip(x, y, s):
            bins.append(
                dict(
                    tag=tag,
                    cv=xx,
                    F_kBT=yy,
                    F_err=ss,
                    status="empty"
                    if not np.isfinite(yy)
                    else ("no_error" if not np.isfinite(ss) else "reported_error"),
                )
            )
        # csizes always contains tWF clusters of size >=2, even for a different bias.
        allc = numeric(src / f"wham_{tag}_all_clusters.csv")
        keep = allc["avg_N_n"] > 0
        assert np.allclose(allc["dG_all_kBT"][keep], -np.log(allc["avg_N_n"][keep] / N))
        assert np.array_equal(keep, np.isfinite(allc["dG_all_kBT"]))
        vals = dict(zip(allc["n"], allc["dG_all_kBT"]))
        common.append(
            dict(
                tag=tag,
                N=N,
                largest_listed_positive=int(allc["n"][keep].max()),
                **{
                    f"g{n}": vals[n]
                    for n in (2, 28, 35, 37, 38, 39, 42, 46, 55, 60, 63, 68, 70, 72)
                },
            )
        )
    write_table(out, "profile_rises", results)
    write_table(out, "profile_bins", bins)
    write_table(out, "all_clusters", common)


def splitting(src, out):
    rows = []
    for T in SIZES:
        stages = [
            tokens(s)
            for s in (src / f"ffs_T{T:.2f}.txt").read_text().splitlines()
            if s.startswith("FFS_STAGE") and "lam_from=" in s
        ]
        n = np.array([int(s["lam_from"]) for s in stages])
        p = np.array([int(s["succ"]) / (int(s["succ"]) + int(s["fail"])) for s in stages])
        assert all(int(s["un"]) == 0 and int(s["succ"]) + int(s["fail"]) == 50 for s in stages)
        assert np.allclose(p, [float(s["P"]) for s in stages])
        pb = np.cumprod(p[::-1])[::-1]
        assert list(n) == [16, 28, 42, 58, 76] and pb[1] < 0.5 < pb[2]
        rows.append(
            dict(
                T=T,
                **{f"pB{m}": b for m, b in zip(n, pb)},
                linear_half=np.interp(0.5, pb[1:3], n[1:3]),
            )
        )
    write_table(out, "splitting", rows)


def ev_distribution(c, N):
    """Poisson illustration. c[0] is a placeholder, nmax=0 means no clusters."""
    assert c[0] == 0 and np.all(c >= 0)
    tail_gt = np.r_[np.cumsum(c[:0:-1])[::-1], 0.0]
    p = (-np.expm1(-N * c)) * np.exp(-N * tail_gt)
    p[0] = np.exp(-N * tail_gt[0])
    assert np.allclose(p.cumsum(), np.exp(-N * tail_gt), rtol=1.0e-12, atol=1.0e-14)
    assert np.isclose(p.sum(), 1.0)
    return p


def input_counts(src):
    d = numeric(Path(str(archive(src, 0.58, 1000)) + ".hist.csv"))
    assert np.all(d["N"] == 1000) and np.all(d["n"] == np.arange(100))
    assert np.all(d["tot_samples"] == d["max_count"].sum())
    return d["all_count"] / (1000 * d["tot_samples"][0])


def extreme_values(src, out):
    c = input_counts(src)
    rows = []
    for N in SIZES[0.58]:
        p = ev_distribution(c, N)
        row = dict(
            N=N,
            mode=p.argmax(),
            log_ratio60=np.log(p.max() / p[60]),
            model_p0=p[0],
            input_log_ratio_1_60=np.log(c[1] / c[60]),
            downward_steps=int((np.diff(-np.log(c[1:61])) < 0).sum()),
        )
        f = Path(str(archive(src, 0.58, N)) + ".hist.csv")
        if f.exists():
            d = numeric(f)
            h = np.zeros_like(c)
            h[d["n"].astype(int)] = d["max_count"] / d["tot_samples"][0]
            assert np.isclose(h.sum(), 1)
            row.update(
                frames=int(d["tot_samples"][0]),
                observed_mode=h.argmax(),
                observed_log_ratio60=np.log(h.max() / h[60]) if h[60] > 0 else "",
                observed_p0=h[0],
                total_variation=np.abs(h - p).sum() / 2,
            )
        else:
            row.update(
                frames="",
                observed_mode="",
                observed_log_ratio60="",
                observed_p0="",
                total_variation="",
            )
        rows.append(row)
    write_table(out, "extreme_values", rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--src", type=Path, default=ROOT / "data")
    ap.add_argument("--out", type=Path, default=ROOT / "tables")
    args = ap.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    for analysis in (kinetics, restricted_times, relaxation, profiles, splitting, extreme_values):
        analysis(args.src, args.out)


if __name__ == "__main__":
    main()

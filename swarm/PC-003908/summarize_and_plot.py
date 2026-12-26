#!/usr/bin/env python3
"""Rebuild the real-mode tables, synthetic summaries and comparison figure.

Without --prefixes use all eight ensembles next to this script. As in the
posted version, arbitrary label:prefix inputs are supported. A prefix is
the path up to, but excluding, '_modes.csv'.
"""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import ScalarFormatter, PercentFormatter
from scipy.stats import spearmanr
from audit_posted import ROOT, SIZES, SYNTH_LABELS, COUNTS, audit, slopes, synth_stats
from reproduce import ensembles, detected_reference

N_BOOT = 4000
METRICS = (
    "f_pw",
    "f_pw_exc",
    "f_T",
    "f_L",
    "f_res",
    "K_cc",
    "K_eff_cc",
    "K_ws",
    "K_eff_ws",
    "K_cc_abs",
    "K_eff_cc_abs",
    "K_ws_abs",
    "K_eff_ws_abs",
    "K_omp",
    "K_eff_omp",
    "K_omp_abs",
    "K_eff_omp_abs",
    "K_omp_1pct",
    "f_qlv_omp",
    "f_unexpl_omp",
    "K_cr",
    "K_eff_cr",
    "PR",
    "N_PR",
    "pr_res",
    "mean_explained",
)
LOW = tuple(f"pipl_lo_{n}" for n in SIZES)


def load_rows(path):
    df = pd.read_csv(path)
    if df.duplicated(["cfg_id", "mode_idx", "bin_fb"]).any():
        raise ValueError(f"duplicate mode within a window in {path}")
    if df.N.nunique() != 1 or df.empty:
        raise ValueError(f"inconsistent ensemble in {path}")
    if not (df.f_res > 0).all():
        raise ValueError(f"zero or missing residual in {path}")
    np.testing.assert_allclose(df.f_pw + df.f_res, 1.0, rtol=0.0, atol=2e-10)
    np.testing.assert_allclose(df.f_unexpl_omp + df.f_qlv_omp, df.f_res, rtol=0.0, atol=2e-10)
    df["mean_explained"] = df.f_qlv_omp / df.f_res
    return df


def summarize(label, g):
    """Mode-weighted means, resampling whole contributing configurations."""
    cols = [c for c in METRICS if c in g]
    groups = g.groupby("cfg_id", sort=True)
    sizes = groups.size().to_numpy()
    sums = groups[cols].sum().to_numpy()
    n = len(sizes)
    mu = g[cols].mean().to_numpy()
    if n > 1:
        multiplicity = np.random.default_rng(0).multinomial(n, np.full(n, 1.0 / n), size=N_BOOT)
        means = (multiplicity @ sums) / (multiplicity @ sizes)[:, None]
        lo, hi = np.quantile(means, [0.025, 0.975], axis=0)
    else:
        lo = hi = np.full_like(mu, np.nan)
    row = dict(
        label=label,
        N=int(g.N.iloc[0]),
        bin_fb=g.bin_fb.iloc[0],
        n_cfg=n,
        n_modes=len(g),
        om_mean=g.omega.mean(),
        om_over_wBP_mean=g.om_over_wBP.mean(),
        M_pw_frac=g.f_pw_null.mean(),
        w_ref=g.omega.mean() / g.om_over_wBP.mean(),
    )
    for c, m, l, h in zip(cols, mu, lo, hi):
        row[c], row[c + "_lo"], row[c + "_hi"] = m, l, h
    for c in ("K_cc", "K_ws", "K_cc_abs", "K_ws_abs", "K_omp", "K_omp_abs", "K_eff_ws", "K_eff_omp"):
        if c in row:
            row[c + "_per_N"] = row[c] / row["N"]
    row["ratio_of_means"] = row["f_qlv_omp"] / row["f_res"]
    for c in ("K_omp", "K_cc", "K_ws", "K_omp_abs", "K_omp_1pct", "mean_explained", "f_pw"):
        if c in row:
            row[c + "_q25"], row[c + "_median"], row[c + "_q75"] = g[c].quantile([0.25, 0.5, 0.75])
    return row


def paired_slopes(data, fit):
    """Independent samples by size. Pair both frequencies within each size."""
    rng = np.random.default_rng(3908)
    dist = np.empty((len(SIZES), 2, N_BOOT, len(COUNTS)))
    for i, label in enumerate(LOW):
        d = data[label]
        ids = np.sort(d.cfg_id.unique())
        n = len(ids)
        reps = rng.multinomial(n, np.full(n, 1.0 / n), size=N_BOOT)
        for j, b in enumerate((0.5, 1.0)):
            groups = d[d.bin_fb == b].groupby("cfg_id")
            counts = groups.size().reindex(ids, fill_value=0).to_numpy()
            sums = groups[list(COUNTS)].sum().reindex(ids, fill_value=0).to_numpy()
            den = reps @ counts
            with np.errstate(invalid="ignore", divide="ignore"):
                dist[i, j] = (reps @ sums) / den[:, None]
    x = np.log(SIZES)
    x -= x.mean()
    with np.errstate(divide="ignore", invalid="ignore"):
        beta = np.einsum("i,ibjk->bjk", x / (x @ x), np.log(dist))
    rows = []
    for i, col in enumerate(COUNTS):
        b0, b1 = fit[fit.metric == col].sort_values("bin_fb").slope
        for name, val, bs in [
            ("half", b0, beta[0, :, i]),
            ("peak", b1, beta[1, :, i]),
            ("peak_minus_half", b1 - b0, beta[1, :, i] - beta[0, :, i]),
        ]:
            good = bs[np.isfinite(bs)]
            lo, hi = np.quantile(good, [0.025, 0.975]) if len(good) else (np.nan, np.nan)
            rows.append(dict(metric=col, window=name, slope=val, lo=lo, hi=hi, draws_used=len(good)))
    return pd.DataFrame(rows)


def peak_info(label, g):
    row = summarize(label, g)
    for a, b in [
        ("K_cc", "K_omp"),
        ("K_ws", "K_omp"),
        ("K_ws_abs", "K_omp_abs"),
        ("f_res", "f_qlv_omp"),
    ]:
        row[f"rho_{a}_{b}"] = (
            spearmanr(g[a], g[b]).statistic if min(g[a].nunique(), g[b].nunique()) > 1 else np.nan
        )
    return {
        k: v
        for k, v in row.items()
        if k
        in (
            "label",
            "N",
            "n_cfg",
            "n_modes",
            "w_ref",
            "f_pw",
            "f_pw_lo",
            "f_pw_hi",
            "f_res",
            "K_cc",
            "K_ws",
            "K_omp",
            "K_omp_lo",
            "K_omp_hi",
            "K_omp_q25",
            "K_omp_median",
            "K_omp_q75",
            "K_omp_abs",
            "K_omp_1pct",
            "K_eff_omp",
            "f_qlv_omp",
            "f_unexpl_omp",
            "mean_explained",
            "mean_explained_lo",
            "mean_explained_hi",
            "ratio_of_means",
            "K_cr",
            "N_PR",
        )
        or k.startswith("rho_")
    }


def complete_sweep(df):
    return all(set(LOW) <= set(df[df.bin_fb == b].label) for b in (0.5, 1.0))


def collect(specs, out):
    data = {}
    frames = {
        k: []
        for k in [
            "freq_summary",
            "freq_summary_noL",
            "tail_summary",
            "sens_summary",
            "peak_summary",
            "reference_check",
            "sample_summary",
            "new_synth_summary",
        ]
    }
    for spec in specs:
        label, prefix = spec.split(":", 1)
        if label in data:
            raise ValueError(f"duplicate ensemble name {label}")
        d = load_rows(prefix + "_modes.csv")
        data[label] = d
        for b, g in d.groupby("bin_fb"):
            row = summarize(label, g)
            if b < 0:
                row["om_over_wBP"] = row["om_over_wBP_mean"]
                frames["tail_summary"].append(row)
                continue
            frames["freq_summary"].append(row)
            noL = g[g.f_L < 0.05]
            if len(noL) >= 10:
                frames["freq_summary_noL"].append(summarize(label, noL))
            if b == 1.0:
                frames["peak_summary"].append(peak_info(label, g))
        sens = Path(prefix + "_sens.csv")
        if sens.exists():
            for (b, a, t), g in pd.read_csv(sens).groupby(["bin_fb", "alpha_pw", "tau"]):
                frames["sens_summary"].append(
                    dict(
                        label=label,
                        bin_fb=b,
                        alpha_pw=a,
                        tau=t,
                        n_cfg=g.cfg_id.nunique(),
                        n_modes=len(g),
                        **g[["f_pw", "M_pw", "K_cc", "K_ws"]].mean().to_dict(),
                    )
                )
        refit = Path(prefix + "_refit.csv")
        if refit.exists():
            for _, g in load_rows(refit).groupby("bin_fb"):
                frames["reference_check"].append(summarize(label, g))
        synth = Path(prefix + "_synth.csv")
        if synth.exists():
            # Newly simulated controls never supersede the original trial rows.
            frames["new_synth_summary"].extend(synth_stats(pd.read_csv(synth), label))
        info = dict(
            label=label,
            N=int(d.N.iloc[0]),
            n_cfg=d.cfg_id.nunique(),
            mode_rows=len(d),
            distinct_modes=len(d.drop_duplicates(["cfg_id", "mode_idx"])),
            n_peak=int((d.bin_fb == 1.0).sum()),
            n_half=int((d.bin_fb == 0.5).sum()),
            w_ref=d.omega.mean() / d.om_over_wBP.mean(),
            max_eig_resid=d.eig_resid.max() if "eig_resid" in d else np.nan,
        )
        if Path(prefix + "_elastic.csv").exists():
            e = pd.read_csv(prefix + "_elastic.csv")
            info.update(
                G=e.G.mean(),
                G_sd=e.G.std(),
                K=e.K.mean(),
                cT=e.cT.mean(),
                cL=e.cL.mean(),
                wD=e.wD.mean(),
                max_tr_err=e.tr_err.max(),
                min_pivot=e.min_pivot.min() if "min_pivot" in e else np.nan,
            )
            if Path(prefix + "_vdos.csv").exists():
                info.update(detected=detected_reference(Path(prefix).parent, Path(prefix).name))
        frames["sample_summary"].append(info)
    for name, rows in frames.items():
        if rows:
            pd.DataFrame(rows).to_csv(out / (name + ".csv"), index=False)
    df = pd.DataFrame(frames["freq_summary"])
    checks = pd.DataFrame(frames["reference_check"])
    if df.empty:
        raise ValueError("no occupied frequency window")
    if complete_sweep(df):
        fit = slopes(df, "rerun")
        fit.to_csv(out / "scaling.csv", index=False)
        paired_slopes(data, fit).to_csv(out / "scaling_bootstrap.csv", index=False)
    if len(checks) and complete_sweep(checks):
        slopes(checks, "reestimated").to_csv(out / "reference_scaling.csv", index=False)
    return df


def plot(df, out):
    # Lines use the nominal window centers. The actual mean frequencies
    # and occupied sample sizes are in freq_summary.csv.
    fig, axs = plt.subplots(2, 2, figsize=(11.5, 8.25), layout="constrained")
    blue, orange, green = "#23679a", "#bc4b1a", "#12785a"
    colors = (blue, orange, green)
    for ax in axs.flat:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#d6dee6", linewidth=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=9)
    ax = axs[0, 0]
    if complete_sweep(df):
        for b, marker, c, lab in [
            (1.0, "o", orange, "Peak window"),
            (0.5, "s", blue, "Half-frequency control"),
        ]:
            sub = df[df.label.isin(LOW) & (df.bin_fb == b)].sort_values("N")
            y = sub.K_omp
            ax.errorbar(
                sub.N,
                y,
                yerr=[np.maximum(y - sub.K_omp_lo, 0.0), np.maximum(sub.K_omp_hi - y, 0.0)],
                fmt=marker + "-",
                lw=1.7,
                color=c,
                label=lab,
                ms=8 if b == 0.5 else 5,
                capsize=3,
                markerfacecolor="none" if b == 0.5 else c,
                zorder=3 if b == 1.0 else 2,
            )
        y0 = df[(df.label == LOW[0]) & (df.bin_fb == 1.0)].K_omp.iloc[0]
        ax.plot(
            SIZES,
            y0 * np.sqrt(np.array(SIZES) / 512),
            "--",
            color="#495465",
            label=r"$N^{1/2}$ guide through first peak point",
        )
        ax.set(
            xscale="log", yscale="log", xlabel="Particles $N$", ylabel="Mean residual-scaled OMP count"
        )
        ax.set_xticks(SIZES)
        ax.set_yticks([5, 8, 12, 20, 30, 40])
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_formatter(ScalarFormatter())
        ax.minorticks_off()
        ax.set_title(r"A   Size dependence, PIPL $T_p=0.06$", loc="left", weight="bold", fontsize=12)
    else:
        for lab, g in df.groupby("label"):
            ax.plot(g.bin_fb, g.K_omp, "o-", label=lab)
        ax.set(xlabel="Frequency / reference", ylabel="Mean OMP count")
        ax.set_title("A   Supplied mode tables", loc="left", weight="bold", fontsize=12)
    ax.legend(fontsize=8, frameon=False)
    ax = axs[0, 1]
    label = LOW[-1] if LOW[-1] in set(df.label) else df.label.iloc[0]
    sub = df[df.label == label].sort_values("bin_fb")
    ax.axvline(1.0, ls=":", color="#495465", lw=1)
    for name, c, lab in [("f_res", blue, "Residual"), ("f_qlv_omp", orange, "Fitted by OMP")]:
        ax.plot(sub.bin_fb, sub[name], "o-", color=c, ms=5, label=lab)
        ax.fill_between(sub.bin_fb, sub[name + "_lo"], sub[name + "_hi"], color=c, alpha=0.13)
    ax.set(
        xlabel=r"Window center $\omega/\omega_{\rm ref}$",
        ylabel="Mean fraction of squared norm",
        ylim=(0, None),
    )
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    par = ensembles().get(label)
    if par:
        material = "KA" if par["model"] == "KA2D" else "PIPL"
        sample = material + rf" $T_p={par['Tp']}$, $N={par['N']}$"
    else:
        sample = label.replace("_", " ")
    ax.set_title("B   Mode weights, " + sample, loc="left", weight="bold", fontsize=12)
    ax.legend(fontsize=8, frameon=False)
    ax = axs[1, 0]
    by_k = pd.read_csv(out / "eshelby_by_count.csv")
    labs = [r"PIPL $T_p=0.06$", r"PIPL $T_p=0.50$", "KA"]
    for label, c, marker, lab in zip(SYNTH_LABELS, colors, "os^", labs):
        sub = by_k[(by_k.label == label) & (by_k.f_pw_true == "all")]
        ax.plot(sub.K_true, sub.K_omp, marker + "-", label=lab, color=c, ms=5)
    ax.plot([1, 12], [1, 12], ls="--", color="#495465", label="One atom per defect")
    ax.set(
        xlabel="Planted quadrupoles",
        ylabel="Mean selected OMP atoms",
        xticks=[1, 2, 4, 8, 12],
        ylim=(0, 13),
    )
    ax.set_title("C   Archived Eshelby trials", loc="left", weight="bold", fontsize=12)
    ax.legend(fontsize=8, frameon=False, loc="lower right", ncol=2)
    ax = axs[1, 1]
    stats = pd.read_csv(out / "synth_summary.csv")
    synthetic = stats[stats.test == "eshelby_plus_pw"].set_index("label").reindex(SYNTH_LABELS)
    real = df[df.bin_fb == 1.0].set_index("label").reindex(SYNTH_LABELS)
    x = np.arange(3)
    for shift, frame, c, lab in [
        (-0.18, synthetic, blue, "Archived Eshelby"),
        (0.18, real, orange, "Rerun peak modes"),
    ]:
        bars = ax.bar(x + shift, frame.mean_explained, width=0.35, color=c, label=lab)
        labels = [f"{v:.2%}" if np.isfinite(v) else "" for v in frame.mean_explained]
        ax.bar_label(bars, labels=labels, padding=3, color=c, fontsize=9)
    ax.set_xticks(x, labs, fontsize=9)
    ax.set(ylim=(0, 0.8), ylabel="Mean fraction of residual fitted")
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.legend(fontsize=8, frameon=False, ncol=2)
    ax.set_title("D   Residual fits at $N=1024$", loc="left", weight="bold", fontsize=12)
    fig.savefig(out / "bp_decomposition_v2.png", dpi=160)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prefixes", nargs="+", help="label:prefix ... (default: all included tables)")
    ap.add_argument("--outdir", type=Path, default=ROOT)
    args = ap.parse_args()
    specs = args.prefixes or [f"{s}:{ROOT / s}" for s in ensembles()]
    out = args.outdir
    out.mkdir(parents=True, exist_ok=True)
    audit(out)
    df = collect(specs, out)
    print("\nReplacement simulation, window centered on the posted reference")
    print(
        df[df.bin_fb == 1.0][
            [
                "label",
                "n_cfg",
                "n_modes",
                "f_pw",
                "K_cc",
                "K_ws",
                "K_omp",
                "K_omp_abs",
                "K_omp_1pct",
                "f_qlv_omp",
                "mean_explained",
                "ratio_of_means",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )
    if complete_sweep(df):
        print("\nReplacement simulation, configuration bootstrap")
        print(pd.read_csv(out / "scaling_bootstrap.csv").round(4).to_string(index=False))
    plot(df, out)


if __name__ == "__main__":
    main()

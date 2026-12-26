#!/usr/bin/env python3
"""Rebuild the figures for the revised PC-002218 paper from the compact data."""

import argparse
import os
from pathlib import Path
import tempfile

# Keep caches local, including when this is called outside the project directory.
os.environ.setdefault("MPLCONFIGDIR", str(Path(__file__).resolve().parent / ".tmp" / "matplotlib"))
os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import ScalarFormatter
import numpy as np

from reanalysis import (
    SIZES,
    TEMPS,
    PROFILES,
    archive,
    numeric,
    kinetics,
    relaxation,
    extreme_values,
    splitting,
)

HERE = Path(__file__).resolve().parent
NAVY = "#183245"
TEAL = "#007C78"
ORANGE = "#BB4A14"
BLUE = "#3366A1"
PURPLE = "#845499"
GRAY = "#657784"
PALE = "#DCE5E8"
GAP = "#F3C4AA"


def style():
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.titlesize": 12,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.titlepad": 10,
            "axes.labelsize": 10,
            "axes.edgecolor": "#A6B7BE",
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.labelcolor": NAVY,
            "text.color": NAVY,
            "xtick.color": NAVY,
            "ytick.color": NAVY,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.fontsize": 9,
            "legend.frameon": False,
            "axes.axisbelow": True,
            "axes.grid": True,
            "axes.grid.axis": "y",
            "grid.color": PALE,
            "grid.linewidth": 0.7,
            "lines.linewidth": 1.5,
            "savefig.dpi": 175,
            "font.family": "DejaVu Sans",
            "mathtext.fontset": "dejavusans",
            "figure.facecolor": "white",
            "axes.facecolor": "white",
        }
    )


def save(fig, dest, name):
    fig.savefig(
        dest / name,
        bbox_inches="tight",
        pad_inches=0.14,
        metadata={"Software": "PC-002218 analysis"},
    )
    plt.close(fig)


def show_sizes(ax, sizes):
    ax.set_xscale("log", base=2)
    ax.set_xticks(sizes, [str(n) for n in sizes])
    ax.set_xlim(sizes[0] / 1.29, sizes[-1] * 1.29)
    ax.set_xlabel(r"Particles $N$")


def timescales(src, folder, dest):
    vals = numeric(folder / "relaxation.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    fig.subplots_adjust(wspace=0.27, bottom=0.16, top=0.86)
    for key, color, marker, label in [
        ("restricted60_80", BLUE, "o", r"$\min(t_{60},80)$"),
        ("t_n40", TEAL, "s", r"$t_{40}$"),
        ("alpha", ORANGE, "D", r"$\tau_\alpha$ among observed runs"),
    ]:
        a.errorbar(
            vals["T"],
            vals[key],
            yerr=vals[key + "_SE"],
            fmt=marker + "-",
            color=color,
            markersize=5,
            capsize=3,
            label=label,
        )
    a.set_title("a   Ordering and relaxation, $N=1000$")
    a.set_ylim(0, 57)
    a.set_ylabel(r"Mean time $\pm$ SE ($\tau_{\rm LJ}$)")
    a.legend(loc="upper left", ncol=1, handlelength=2)
    b.set_title(r"b   Individual times to $n_{\max}\geq 60$")
    # Allocate symmetric horizontal lanes only where points would overlap.
    # Position along the time axis always equals the recorded hit time.
    for i, T in enumerate(TEMPS):
        data = numeric(archive(src, T, 1000))
        time = data["t_n60"]
        hit = time > 0
        vals_sorted = np.sort(time[hit])
        lanes = []
        for j, current in enumerate(vals_sorted):
            used = {lanes[k] for k in range(j) if current - vals_sorted[k] < 3.0}
            lanes.append(
                next(k for k in (0, -1, 1, -2, 2, -3, 3, -4, 4, -5, 5, -6, 6) if k not in used)
            )
        x = T + 0.006 * np.array(lanes)
        b.scatter(
            x,
            vals_sorted,
            facecolor=BLUE,
            edgecolor="white",
            linewidths=0.45,
            s=24,
            alpha=0.75,
            label="Observed" if i == 0 else None,
        )
        if (~hit).any():
            b.scatter(
                np.repeat(T + 0.008, (~hit).sum()),
                data["t_end"][~hit],
                marker="^",
                color=ORANGE,
                s=50,
                label="Right censored" if T == 0.58 else None,
            )
    b.set_ylim(0, 110)
    b.set_ylabel(r"Time ($\tau_{\rm LJ}$)")
    b.legend(loc="upper center", bbox_to_anchor=(0.51, 1.01))
    for ax in [a, b]:
        ax.set_xlim(0.375, 0.675)
        ax.set_xticks(TEMPS)
        ax.set_xlabel(r"Temperature $T^*$")
    save(fig, dest, "fig1_timescales_and_cv.png")


def size_series(src, folder, dest):
    vals = numeric(folder / "kinetics.csv")
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 7))
    fig.subplots_adjust(top=0.885, hspace=0.48, wspace=0.29, bottom=0.09)
    for (T, sizes), ax, letter in zip(SIZES.items(), axes[0], ["a", "b"]):
        d = vals[vals["T"] == T]
        for key, col, fmt, offset, lab in [
            ("t_n15", BLUE, "o-", -0.055, r"$t_{15}$"),
            ("t_n25", PURPLE, "v-", -0.018, r"$t_{25}$"),
            ("t_n40", TEAL, "s-", 0.018, r"$t_{40}$"),
            ("t_qb40", ORANGE, "D--", 0.055, r"$t_{\bar q,40}$"),
        ]:
            ax.errorbar(
                d["N"] * 2**offset,
                d[key],
                yerr=d[key + "_SE"],
                color=col,
                fmt=fmt,
                markersize=4.6,
                capsize=2.5,
                label=lab,
                elinewidth=1.15,
            )
        show_sizes(ax, sizes)
        ax.set_ylim(0, 40)
        ax.set_ylabel(r"Mean crossing time $\pm$ SE ($\tau_{\rm LJ}$)")
        ax.set_title(f"{letter}   First crossings at $T^*={T}$")
    fig.legend(
        *axes[0, 0].get_legend_handles_labels(),
        ncol=4,
        loc="upper center",
        bbox_to_anchor=(0.5, 1),
        columnspacing=3,
        fontsize=11,
    )
    a, b = axes[1]
    for T, col, mark in [(0.58, TEAL, "o-"), (0.65, ORANGE, "s--")]:
        d = vals[vals["T"] == T]
        a.plot(d["N"], d["before_5pct"] / d["seeds"], mark, color=col, ms=5, label=f"$T^*={T:.2f}$")
    a.set_title("c   Cluster of 40 before 5% solid-like")
    a.set_ylabel("Fraction of runs")
    a.set_ylim(-0.065, 1.1)
    show_sizes(a, SIZES[0.58])
    a.legend(loc="center right")
    ens = numeric(Path(str(archive(src, 0.58, 1000)) + ".ens.csv"))
    part = ens[ens["t"] <= 12]
    b.set_title(r"d   Early structure at $T^*=0.58$, $N=1000$")
    b.plot(part["t"], part["S_avg"], color=BLUE, lw=1.4)
    b.set_ylim(0, 2.1)
    b.set_ylabel(r"Shell mean $S(k,t)$", color=BLUE)
    b.tick_params(axis="y", colors=BLUE)
    b.set_xlabel(r"Time after quench ($\tau_{\rm LJ}$)")
    b.set_xlim(0, 12.2)
    r = b.twinx()
    r.grid(False)
    r.plot(part["t"], part["rho"], color=ORANGE, ls="--", lw=1.5)
    r.set_ylim(0.86, 1.15)
    r.tick_params(axis="y", colors=ORANGE)
    r.set_ylabel(r"Density $\rho^*$", color=ORANGE)
    save(fig, dest, "fig2_system_size_and_Sk.png")


def wham(src, dest):
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 6.95))
    fig.subplots_adjust(hspace=0.52, wspace=0.24, top=0.86, bottom=0.09)
    names = [
        "a   Bond-coherence clusters",
        "b   Averaged bond order",
        "c   Global bond order",
        "d   Potential energy (bias error)",
    ]
    xlabels = [r"$n_{\max}$", r"$n_{\max,\bar q_6}$", r"$Q_6$", r"$u=U/N$"]
    for (tag, _, _, at), ax, title, xlabel in zip(PROFILES[:4], axes.flat, names, xlabels):
        table = numeric(src / f"wham_{tag}_fes_cv.csv")
        x, y, s = table["cv"], table["F_kBT"], table["F_err"]
        k = np.argmin(abs(x - at))
        good = np.isfinite(y) & np.isfinite(s)
        missing = np.isfinite(y) & ~np.isfinite(s)
        gap = ~np.isfinite(y)
        width = np.median(np.diff(x))
        for v in x[gap]:
            ax.axvspan(v - 0.45 * width, v + 0.45 * width, facecolor=GAP, zorder=0)
        # Mark every finite bin. Do not interpolate across empty bins.
        ax.errorbar(
            x[good],
            y[good],
            yerr=s[good],
            fmt="o",
            color=TEAL,
            markersize=3,
            ecolor="#7AB9B5",
            elinewidth=0.85,
            capsize=0,
            zorder=2,
        )
        ax.scatter(
            x[missing],
            y[missing],
            facecolors="white",
            edgecolors=GRAY,
            s=16,
            linewidths=0.95,
            zorder=3,
        )
        ax.scatter(
            x[k],
            y[k],
            s=40,
            marker="D",
            facecolors=ORANGE,
            edgecolors="white",
            linewidths=0.6,
            zorder=4,
        )
        ax.set_title(title)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(r"Profile above minimum ($k_B T$)")
        ax.set_ylim(-1, 7.65)
        ax.set_yticks([0, 2, 4, 6])
        ax.set_xlim(x[0] - 1.5 * width, x[-1] + 1.5 * width)
        if tag == "N1000_u":
            ax.set_xticks([-6.04, -6, -5.96, -5.92, -5.88])
            ax.xaxis.set_major_formatter(ScalarFormatter(useOffset=False))
        if tag == "N1000_Q6":
            ax.set_xticks([0.02, 0.04, 0.06, 0.08, 0.10])
    fig.legend(
        handles=[
            Line2D([], [], ls="", marker="o", ms=5, color=TEAL, label="With archived spread"),
            Line2D(
                [], [], ls="", marker="o", ms=5, mfc="white", mec=GRAY, label="Error unavailable"
            ),
            Patch(facecolor=GAP, label="Empty bin"),
            Line2D([], [], ls="", marker="D", ms=5, color=ORANGE, label="Selected bin"),
        ],
        ncol=4,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.99),
        handlelength=1.2,
        fontsize=10,
    )
    save(fig, dest, "fig3_barriers_and_ev_artifact.png")


def cluster_counts(src, folder, dest):
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.6, 4.1))
    fig.subplots_adjust(top=0.86, wspace=0.3, bottom=0.16)
    a.set_title("a   All clusters near the FFS interpolation")
    ffs = numeric(folder / "splitting.csv")
    half = ffs["linear_half"][ffs["T"] == 0.58][0]
    a.axvspan(28, 42, color="#ECF0F3")
    a.axvline(half, ymax=0.735, color=GRAY, ls=":", lw=1.2)
    for (tag, _, _, _), lab, col, mark in zip(
        PROFILES[:4],
        [r"$n_{\max}$", r"$n_{\max,\bar q_6}$", r"$Q_6$", r"$u$ (bias error)"],
        [TEAL, ORANGE, BLUE, PURPLE],
        ["o", "s", "^", "D"],
    ):
        d = numeric(src / f"wham_{tag}_all_clusters.csv")
        use = (d["n"] >= 24) & (d["n"] <= 52)
        a.plot(
            d["n"][use],
            d["dG_all_kBT"][use],
            marker=mark,
            color=col,
            label=lab,
            lw=0.9,
            markersize=3,
            alpha=0.9,
        )
    a.set_xlabel(r"Bond-coherence cluster size $n$")
    a.set_ylabel(r"$-\ln(\langle C_n\rangle/N)$")
    a.set_xlim(23, 53)
    a.set_ylim(9.4, 17.3)
    a.legend(ncol=2, title="Bias", loc="upper right", handlelength=1.8, columnspacing=1)
    ev = numeric(folder / "extreme_values.csv")
    b.set_title("b   Largest-cluster log ratios")
    b.plot(ev["N"], ev["log_ratio60"], "o-", color=TEAL, label="Poisson illustration", ms=5)
    b.scatter(
        ev["N"],
        ev["observed_log_ratio60"],
        color=ORANGE,
        marker="s",
        s=33,
        label="Post-quench histograms",
    )
    b.set_ylim(0, 5.5)
    b.set_ylabel(r"$\ln[p_N(\mathrm{mode})/p_N(60)]$")
    b.legend(loc="upper right")
    show_sizes(b, SIZES[0.58])
    save(fig, dest, "fig4_cluster_counts.png")


def matched_control(runs, cells, dest):
    """Individual observations and restricted means in the separate size check."""
    sizes = [512, 1000, 2197]
    extents = [r["Rg_over_L"] for r in runs if np.isfinite(r["Rg_over_L"])]
    fig, axes = plt.subplots(2, 3, figsize=(10.6, 5.8), sharex=True, sharey="row")
    fig.subplots_adjust(wspace=0.12, hspace=0.19, bottom=0.135, top=0.82)
    for col, (temp, color) in enumerate([(0.46, BLUE), (0.58, TEAL), (0.65, PURPLE)]):
        a, b = axes[:, col]
        a.set_title(rf"$T^*={temp:.2f}$", loc="center")
        for j, n in enumerate(sizes):
            r = [x for x in runs if x["T"] == temp and x["N"] == n]
            (stats,) = [x for x in cells if x["T"] == temp and x["N"] == n]
            # The same seed is at the same horizontal offset in both panels.
            # Reserve the centre of each group for the mean and its error bar.
            split = len(r) // 2
            offsets = np.r_[
                -np.linspace(0.13, 0.36, split)[::-1], np.linspace(0.13, 0.36, len(r) - split)
            ]
            for x, delta in zip(r, offsets):
                if x["hit40"]:
                    a.scatter(j + delta, x["capped40"], s=24, color=color, alpha=0.65)
                    if not x["winding"]:
                        b.scatter(j + delta, x["Rg_over_L"], s=24, color=color, alpha=0.65)
                else:
                    a.scatter(j + delta, 40, marker="^", s=40, color=ORANGE)
            for ax, key, se in [
                (a, "capped40", "capped40_SE"),
                (b, "mean_Rg_over_L", "SE_Rg_over_L"),
            ]:
                if np.isfinite(stats[key]):
                    err = stats[se] if np.isfinite(stats[se]) else None
                    ax.errorbar(
                        j,
                        stats[key],
                        yerr=err,
                        fmt="D",
                        mfc="white",
                        mec=NAVY,
                        color=NAVY,
                        mew=1.5,
                        markersize=6,
                        capsize=5,
                        zorder=5,
                        elinewidth=1.5,
                    )
        a.set_ylim(0, 44)
        a.set_yticks([0, 10, 20, 30, 40])
        b.set_ylim(
            min([0.10] + [x - 0.02 for x in extents]), max([0.55] + [x + 0.02 for x in extents])
        )
        b.set_yticks([0.1, 0.2, 0.3, 0.4, 0.5])
        b.set_xlim(-0.52, 2.52)
        b.set_xticks(range(3), sizes)
        b.set_xlabel("Particles $N$")
    axes[0, 0].set_ylabel(r"$\min(t_{40},40)$ ($\tau_{\rm LJ}$)")
    axes[1, 0].set_ylabel(r"$R_g/L$ at first crossing")
    fig.legend(
        handles=[
            Line2D([], [], color=GRAY, marker="o", ls="", label="Crossing"),
            Line2D([], [], color=ORANGE, marker="^", ls="", label="Censored at 40"),
            Line2D([], [], color=NAVY, marker="D", ls="", mfc="white", mew=1.5, label="Mean ± SE"),
        ],
        ncol=3,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.99),
        fontsize=10,
    )
    save(fig, dest, "fig5_matched_control.png")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--src", type=Path, default=HERE / "data")
    ap.add_argument("--figdir", type=Path, default=HERE / "figures")
    args = ap.parse_args()
    args.figdir.mkdir(parents=True, exist_ok=True)
    style()
    # Local scratch for tables also supports independent --src and --figdir paths.
    (HERE / ".tmp").mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=HERE / ".tmp") as t:
        folder = Path(t)
        for analysis in (kinetics, relaxation, extreme_values, splitting):
            analysis(args.src, folder)
        timescales(args.src, folder, args.figdir)
        size_series(args.src, folder, args.figdir)
        wham(args.src, args.figdir)
        cluster_counts(args.src, folder, args.figdir)
    if (args.src / "matched").is_dir():
        from verify_matched import read_runs, summarize

        runs = read_runs(args.src / "matched")
        matched_control(runs, summarize(runs), args.figdir)
    print(f"Wrote figures to {args.figdir}")


if __name__ == "__main__":
    main()

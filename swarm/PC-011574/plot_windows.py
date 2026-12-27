#!/usr/bin/env python3
"""Optional visualization of the seven overlapping windows, from summary.json."""

import argparse
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def render(summary, output):
    import matplotlib as mpl

    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FixedLocator

    rc = {
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "text.color": "#152d42",
        "axes.labelcolor": "#223a4d",
        "xtick.color": "#41596c",
        "ytick.color": "#283d4f",
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.top": False,
        "axes.edgecolor": "#a0b1bf",
        "mathtext.fontset": "dejavusans",
    }
    mpl.rcParams.update(rc)
    fig, axes = plt.subplots(1, 3, figsize=(11.7, 5.4), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.155, right=0.985, bottom=0.16, top=0.76, wspace=0.1)
    labels = []
    shades = ["#176589", "#47722d", "#a04724"]
    for i, (pot, name, ax, color) in enumerate(
        zip(("m2", "m3", "minf"), ("2", "3", r"\infty"), axes, shades)
    ):
        new = summary["pooled_N256_N1024"][pot]
        old = summary["original_scale_pooled"][pot]
        ax.set(xlim=(2.1, 5.55), ylim=(-0.58, 6.58))
        ax.set_title("$m = " + name + "$", color=color, pad=7, fontsize=14)
        for x in [3, 4]:
            ax.axvline(x, lw=1.1, ls=(0, (3, 3)), color="#9baab6", zorder=0)
        ax.xaxis.set_major_locator(FixedLocator([2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5]))
        ax.tick_params(axis="x", length=3, pad=6, labelsize=9)
        ax.tick_params(axis="y", length=0, pad=9)
        for j, (key, row) in enumerate(new.items()):
            y = 6 - j
            s = row["s_eps1"]
            a, b = row["ci95"]
            if i == 0:
                labels.append(f"{row['lo']:.3f} – {row['hi']:.3f}")
            if j in (2, 3, 4):
                ax.axhspan(y - 0.49, y + 0.49, color="#edf3f7", lw=0, zorder=-2)
            ax.errorbar(
                s,
                y + 0.065,
                xerr=[[s - a], [b - s]],
                color=color,
                marker="o",
                lw=1.65,
                ms=6.5,
                capsize=3.0,
                markeredgecolor="white",
                markeredgewidth=0.8,
                zorder=3,
            )
            ax.plot(
                old[key]["s_eps1"],
                y - 0.145,
                marker="D",
                color="#4c5964",
                mfc="white",
                mew=1.05,
                ms=4.4,
                zorder=4,
            )
    axes[0].set_yticks(range(6, -1, -1), labels=labels)
    fig.text(0.027, 0.79, r"Window in $\omega/\omega_D$", weight="bold", fontsize=10)
    fig.text(
        0.027, 0.932, "Filtered exponents across frequency windows", weight="bold", fontsize=17
    )
    legend = [
        Line2D(
            [0],
            [0],
            lw=1.7,
            color="#224965",
            marker="o",
            ms=6,
            label="Corrected scale, with 95% parent bootstrap interval",
        ),
        Line2D(
            [0], [0], lw=0, color="#4c5964", marker="D", mfc="white", ms=5, label="Original scale"
        ),
    ]
    fig.legend(
        handles=legend,
        frameon=False,
        ncol=2,
        loc="upper left",
        bbox_to_anchor=(0.019, 0.911),
        handlelength=1.9,
        fontsize=10,
    )
    fig.text(0.565, 0.035, r"Fitted density exponent $s$", ha="center", fontsize=12)
    fig.savefig(output, dpi=170, facecolor="white", metadata={"Software": "plot_windows.py"})
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--summary", type=Path, default=HERE / "summary.json")
    p.add_argument("--output", type=Path, default=HERE / "windows.png")
    args = p.parse_args()
    with TemporaryDirectory(dir=args.output.parent) as cache:
        os.environ["MPLCONFIGDIR"] = cache
        os.environ["OPENBLAS_NUM_THREADS"] = "1"
        render(json.loads(args.summary.read_text()), args.output)

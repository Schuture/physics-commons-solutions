#!/usr/bin/env python3
"""Regenerate the comparison figure from comparison.csv (Matplotlib only)."""
import csv
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    os.environ.setdefault("MPLCONFIGDIR", str(HERE.parent / ".tmp" / "mpl_pc2462"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter

    with (HERE / "comparison.csv").open(newline="") as f:
        table = list(csv.DictReader(f))
    ink = "#152b40"
    gray = "#45586b"
    palette = [("#125a9b", "o", "-"), ("#008364", "s", (0, (5, 2))),
               ("#c54d15", "^", (0, (2.3, 1.6)))]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "text.color": ink,
                         "axes.labelcolor": gray, "axes.titlecolor": ink, "mathtext.fontset": "dejavusans"})
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.45))
    fig.subplots_adjust(left=.07, right=.982, top=.785, bottom=.234, wspace=.20)
    panels = [
        ("excess_pct", "Excess over linear infall", "Fraction of the NR news amplitude",
         (0, 45), [0, 10, 20, 30, 40]),
        ("linear_loss_pct", "Loss in the linear extrapolation", "Relative to the larger-radius cubic fit",
         (-1, 11.5), [0, 2, 4, 6, 8, 10]),
    ]
    for ax, (field, title, subtitle, ylim, yticks) in zip(axs, panels):
        ax.text(0, 1.23, title, fontweight="bold", transform=ax.transAxes, fontsize=14, va="top")
        ax.text(0, 1.063, subtitle, transform=ax.transAxes, fontsize=10.5, color=gray, va="bottom")
        ax.set_axisbelow(True)
        ax.yaxis.grid(True, color="#dfe6ec", lw=.9)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.tick_params(axis="both", length=0, labelsize=10, colors=gray, pad=6)
        ax.set_xticks([150, 200, 250, 300, 350, 400, 450, 480])
        ax.set_xlim(140, 490)
        ax.set_yticks(yticks)
        ax.set_ylim(*ylim)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}%"))
        ax.axhline(0, color="#92a6b6", lw=1.05, clip_on=False)
        ax.set_xlabel(r"$u = (t-t_{\rm pk})/M_f$", labelpad=7)
        for n, (color, marker, style) in zip((2, 3, 4), palette):
            pairs = sorted((int(row["u_Mf"]), float(row[field])) for row in table if int(row["N"]) == n)
            u, y = zip(*pairs)
            ax.plot(u, y, label=f"$N={n}$", lw=1.8, color=color, ls=style, marker=marker,
                    ms=6, mfc="white", mec=color, mew=1.6, zorder=3)
    fig.legend(*axs[0].get_legend_handles_labels(), ncol=3, loc="lower center",
               frameon=False, handlelength=2.9, columnspacing=3., bbox_to_anchor=(.5, -.012))
    fig.savefig(HERE / "comparison.png", dpi=180, facecolor="white",
                metadata={"Title": "SXS:BBH:3994 and the finite-radius Zerilli comparison"})
    plt.close(fig)


if __name__ == "__main__":
    main()

"""Plot the eight logarithmic bins, normalized separately from the three-band study."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from study_config import CENTRAL

HERE = Path(__file__).resolve().parent
INK, DIM = "#162E43", "#466072"
HARD, FINAL, HALF = "#294D86", "#BB4817", "#00756C"
STYLE = dict(color=INK, family="DejaVu Sans")


def graph(ax, x, stats, color, symbol, ls, target=None):
    y = np.asarray(stats["value"])
    se = np.asarray(stats["mc_se"])
    if target is not None:
        y, se = y[target], se[target]
    ax.errorbar(x, y, yerr=se, fmt=symbol, color=color, ls=ls, lw=1.6,
                elinewidth=1.1, capsize=2.7, markersize=5.4,
                markerfacecolor="white" if ls == "--" else color, markeredgewidth=1.15,
                zorder=3, clip_on=True)


def draw(data, path):
    plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans",
                         "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": DIM, "ytick.color": DIM,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6), sharex=True)
    fig.subplots_adjust(left=.105, right=.971, top=.754, bottom=.13, wspace=.18, hspace=.18)
    bins = data["design"]["fine_edges"]
    x = np.sqrt(np.asarray(bins[1:])*bins[:-1])
    fig.text(.042, .95, "Far-forward energy profiles for an octet pair",
             fontsize=17, weight="bold", **STYLE)
    fig.text(.043, .901, r"Nominal $\sqrt{s}=140$ GeV     $x_B=10^{-3}$     $Q^2=10$ GeV$^2$"
             r"      ·      300,000 events per sample", color=DIM, fontsize=11)
    marks = [Line2D([0], [0], color=col, marker=mk, ls=ls, lw=1.6, ms=5.5,
                    mfc="white" if ls == "--" else col)
             for col, mk, ls in ((HARD, "s", "--"), (FINAL, "o", "-"), (HALF, "D", "--"))]
    fig.legend(marks, [r"Hard pair, $c_A=1$", r"Final state, $c_A=1$",
                       r"Final state, $c_A=0.5$"], frameon=False, loc="upper left",
               bbox_to_anchor=(.033, .886), ncol=3, handlelength=2.9, columnspacing=3.2)
    for col, (src, dst, label) in enumerate((
            ("hard_qq", "had_all", "Inclusive"),
            ("hard_EQ2", "had_EQ2", r"Individual energy $E<Q/2$"))):
        a, b = axes[:, col]
        hard, final = [data["fine"][key] for key in (src, dst)]
        a.set_title(label, fontsize=12, weight="bold", color=INK, pad=9)
        graph(a, x, hard["normalized_shapes"], HARD, "s", "--", 1)
        graph(a, x, final["normalized_shapes"], FINAL, "o", "-", 1)
        a.set_ylim(0., .41)
        a.set_yticks(np.arange(0., .41, .1))
        graph(b, x, final["R1"], FINAL, "o", "-")
        graph(b, x, final["R05"], HALF, "D", "--")
        b.axhline(1., lw=1.1, color="#788F9B", zorder=2)
        b.set_ylim(.938, 1.085)
        b.set_yticks([.95, .975, 1., 1.025, 1.05, 1.075])
        b.set_xlabel(r"Breit angle $\theta$ (rad)", labelpad=6)
        if not col:
            a.set_ylabel("Au normalized bin height", labelpad=9)
            b.set_ylabel("Final-state Au / p", labelpad=9)
        for ax in (a, b):
            ax.grid(axis="y", color="#DDE5E9", linewidth=.7)
            ax.set_axisbelow(True)
            ax.set_xscale("log")
            ax.set_xlim(.1, 1.)
            ax.set_xticks([.1, .15, .25, .4, .6, 1.], ["0.10", "0.15", "0.25", "0.40", "0.60", "1.00"])
            ax.minorticks_off()
            ax.tick_params(length=3, width=.7, labelsize=9.5)
            for sp in ax.spines.values():
                sp.set_color("#ABBAC4")
    fig.text(.043, .03, "Each profile sums to one over eight log-spaced bins. Bars show one MC standard error. Lines guide the eye.",
             color=DIM, fontsize=9.6)
    fig.savefig(path, dpi=190, facecolor="white", metadata={"Software":"Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    record = json.loads((HERE / "qs_identifiability_results.json").read_text())
    draw(record["octet"][CENTRAL], HERE / "profiles.png")

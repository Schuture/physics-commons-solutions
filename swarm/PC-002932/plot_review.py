"""Recreate the figure for Section 4.3 from the individual observations."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np

HERE = Path(__file__).resolve().parent
INK, MUTED = "#142A3C", "#40576A"
BLUE, GOLD, GREEN, VIOLET = "#006998", "#B34D09", "#007D6D", "#804F91"


def sample(blocks, block, name, ensemble, chi):
    cell, = [c for c in blocks[block] if c["graph"] == name
             and c["ensemble"] == ensemble and c["chi"] == chi]
    rows = cell["raw"]
    ref = np.array([r["reference"] for r in rows])
    def error(key):
        est = np.array([r[key] for r in rows])
        return np.linalg.norm(est - ref, axis=1) / np.linalg.norm(ref, axis=1)
    if block == "c1":
        return error("c1")
    return np.stack([error("l0"), error("l4")], axis=1)


def means(ax, x, y, label, color, marker, style="-"):
    """Plot the across-instance mean and one standard error."""
    ax.errorbar(x, np.mean(y, axis=0), np.std(y, ddof=1, axis=0)/np.sqrt(len(y)),
                color=color, marker=marker, markersize=6.5, label=label,
                linewidth=1.8, elinewidth=1.3, capsize=4, capthick=1.3,
                linestyle=style, zorder=4)


def plot(blocks, output):
    plt.rcParams.update({
        "font.size": 10, "axes.labelsize": 10, "font.family": "DejaVu Sans",
        "mathtext.fontset": "dejavusans", "text.color": INK, "axes.labelcolor": INK,
        "axes.edgecolor": "#97A5AF", "axes.linewidth": 0.8,
        "xtick.color": MUTED, "ytick.color": MUTED, "xtick.major.size": 3.5,
        "ytick.major.size": 0, "legend.fontsize": 9, "legend.frameon": False,
    })
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(12.2, 4.25), facecolor="white")
    fig.subplots_adjust(left=.063, right=.985, top=.718, bottom=.16, wspace=.32)
    titles = (
        ("A   All-pair C1 error", r"Bimodal  ·  $t_a=3.5$  ·  $n=5$"),
        ("B   Change at order 4", r"$K_{6,6}$  ·  $t_a=1.5$  ·  $n=4$"),
        ("C   Paired loop errors", r"$K_{5,5}$  ·  Bimodal  ·  $t_a=5$  ·  $\chi=4$"),
    )
    for ax, (title, subtitle) in zip((a, b, c), titles):
        ax.set_axisbelow(True)
        ax.yaxis.grid(color="#DBE4EA", linewidth=.75)
        ax.spines[["top", "right"]].set_visible(False)
        ax.text(0, 1.36, title, fontsize=13, weight="bold", transform=ax.transAxes)
        ax.text(0, 1.25, subtitle, fontsize=10, color=MUTED, transform=ax.transAxes)

    dims = (2, 3, 4)
    # Small, purely graphical offsets keep overlapping intervals visible.
    for name, label, col, m, line in (("K66", r"$K_{6,6}$", BLUE, "o", "-"),
                                     ("BIP12_d4_g4", "Bipartite control", GOLD, "s", "--")):
        y = np.column_stack([sample(blocks, "c1", name, "bimodal", d) for d in dims])
        means(a, np.array(dims) + (-.048 if name == "K66" else .048),
              y, label, col, m, line)
    a.set(ylim=(0, 1.23), ylabel="Relative error")
    a.set_yticks(np.arange(0, 1.21, .3))
    for ens, label, col, m, line in (("bimodal", "Bimodal", GREEN, "o", "-"),
                                     ("gauss_matched", "Gaussian", VIOLET, "s", "--")):
        # Pair across orders before computing the standard error.
        y = np.column_stack([np.diff(sample(blocks, "loops", "K66", ens, d),
                                     axis=1)[:, 0] for d in dims])
        means(b, np.array(dims) + (-.048 if ens == "bimodal" else .048),
              y, label, col, m, line)
    b.axhline(0, linewidth=1., color=MUTED, zorder=1)
    b.set_ylabel(r"Relative error difference  $E_4-E_0$")
    b.yaxis.set_major_locator(MaxNLocator(nbins=5))
    b.margins(y=.15)
    for ax in (a, b):
        ax.set_xticks(dims)
        ax.set(xlim=(1.78, 4.22), xlabel=r"Bond cap $\chi$")
    paired = sample(blocks, "k55", "K55", "bimodal", 4)
    for i, row in enumerate(paired):
        c.plot([0, 1], row, color="#6F8D9D", marker="o", linewidth=1.2, markersize=5,
               label="Instance" if i == 0 else None)
        c.text(1.055, row[1], str(blocks["k55"][0]["raw"][i]["seed"]),
               ha="left", va="center", fontsize=8.5, color=MUTED)
    means(c, [0, 1], paired, "Mean ± SEM", INK, "D")
    c.set(ylim=(-.04, 1.39), xlim=(-.2, 1.44), ylabel="Relative error",
          xlabel=r"Maximum loop order $\ell$")
    c.set_yticks(np.arange(0, 1.21, .3))
    c.set_xticks([0, 1], ["0", "4"])
    for ax in (a, b, c):
        ax.legend(loc="lower left", bbox_to_anchor=(-.01, 1.041), ncol=2,
                  borderaxespad=0, handlelength=2.05, columnspacing=1.4)
    fig.savefig(output, dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=HERE/"p2bc_results.json")
    p.add_argument("--output", type=Path, default=HERE/"rerun"/"bp_checks.png")
    opts = p.parse_args()
    opts.output.parent.mkdir(parents=True, exist_ok=True)
    plot(json.loads(opts.data.read_text())["blocks"], opts.output)

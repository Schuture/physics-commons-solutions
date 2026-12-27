"""Plot coverage and candidate selection. No direct/prediction ratios."""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import NullLocator
import numpy as np

INK, BLUE, TEAL, RUST = "#192D42", "#256396", "#00766D", "#AD4820"
MUTED, LIGHT, BAND = "#5C6E7E", "#DCE4E9", "#F8DA93"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10,
    "axes.labelcolor": INK, "axes.edgecolor": LIGHT, "text.color": INK,
    "xtick.color": MUTED, "ytick.color": INK, "axes.titlecolor": INK,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titleweight": "bold", "axes.titlepad": 12,
    "legend.frameon": False,
})


def rows(file):
    with file.open(newline="") as f:
        return list(csv.DictReader(f))


def legend(ax, **kwargs):
    return ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.19),
                     handletextpad=0.5, columnspacing=1.15, fontsize=9, **kwargs)


def scatter_offsets(xs, min_dx):
    """Vertical jitter only, deterministically separating close x values."""
    offsets = []
    for i, x in enumerate(xs):
        for dy in (0, -0.16, 0.16, -0.32, 0.32, -0.45, 0.45):
            if all(abs(dy - old) >= 0.15 or abs(x - xs[j]) >= min_dx
                   for j, old in enumerate(offsets)):
                break
        offsets.append(dy)
    return offsets


def coverage(data, figures):
    modes = [r for r in rows(data/"modes.csv") if r["keep"] == "True"]
    windows = rows(data/"windows.csv")
    names = list(dict.fromkeys(r["label"] for r in windows))
    titles = [n.replace("_Tp", "   ").upper() for n in names]
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 5.4), sharey=True)
    fig.subplots_adjust(top=0.865, bottom=0.245, left=0.145, right=0.973, wspace=0.12)
    for ax in (a, b):
        ax.set_ylim(len(names)-0.4, -0.6)
        ax.set_yticks(range(len(names)), titles)
        ax.tick_params(axis="y", length=0, pad=9)
        ax.tick_params(axis="x", length=3)
        for i in range(len(names)):
            ax.axhline(i, color=LIGHT, lw=0.7, zorder=-1)
        ax.spines["left"].set_visible(False)
    a.set_title("A   Distinct nonlinear modes", loc="left")
    lo, hi = math.sqrt(8/3), math.sqrt(3)
    a.axvspan(lo, hi, color=BAND, zorder=0)
    a.axvline(lo, lw=0.85, color=RUST)
    a.axvline(hi, lw=0.85, color=RUST)
    x_max = max(3.5, math.ceil(max(float(r["x"]) for r in modes)*2+0.2)/2)
    x_min = min(0.5, math.floor(min(float(r["x"]) for r in modes)*2-0.2)/2)
    a.set_xlim(x_min-0.05, x_max)
    for i, name in enumerate(names):
        sub = sorted([r for r in modes if r["label"] == name], key=lambda r: float(r["x"]))
        xs = [float(r["x"]) for r in sub]
        offsets = scatter_offsets(xs, (x_max-x_min)*0.027)
        colors = [BLUE if r["in_I"] == "True" else "white" for r in sub]
        a.scatter(xs, np.array(offsets)+i, s=23, facecolors=colors, edgecolors=BLUE,
                  linewidths=0.9, zorder=3)
    # The closest marker is less than a symbol radius from the band.
    nearest = max(float(r["x"]) for r in modes if float(r["x"]) < lo)
    idx = names.index(next(r["label"] for r in modes if float(r["x"]) == nearest))
    a.annotate(f"{nearest:.4f}", xy=(nearest, idx), xytext=(2.00, idx-0.20),
               fontsize=9, color=BLUE, va="center",
               arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.85, shrinkB=2))
    a.set_xlabel(r"$x=|\kappa|/(\omega\sqrt{\chi})$", labelpad=5)
    legend(a, ncol=3, handles=[
        Line2D([], [], marker="o", color=BLUE, lw=0, label=r"In $I$"),
        Line2D([], [], marker="o", color=BLUE, mfc="white", lw=0, label=r"Outside $I$"),
        Patch(fc=BAND, ec=RUST, lw=0.85, label=r"$\sqrt{8/3}\leq x\leq\sqrt{3}$"),
    ])
    b.set_title("B   Energy limit for the prediction", loc="left")
    b.set_xscale("log")
    b.set_xlim(0.44, 11.8)
    b.set_xticks([0.5, 1, 2, 3, 5, 10], ["0.5", "1", "2", "3", "5", "10"])
    b.xaxis.set_minor_locator(NullLocator())
    for k in (1, 3, 10):
        b.axvline(k, color=MUTED, ls=(0, (3, 3)), lw=1, zorder=0)
    lambdas = sorted({float(r["Lambda"]) for r in windows})
    for lam, marker, color in zip(lambdas, ("o", "s", "^", "D"), (BLUE, TEAL, "#774882", RUST)):
        sub = [r for r in windows if float(r["Lambda"]) == lam]
        b.scatter([float(r["W_over_E_thr"]) for r in sub], [names.index(r["label"]) for r in sub],
                  s=48, marker=marker, c=color, edgecolors="white", lw=0.75, label=f"{lam:.4f}")
    b.set_xlabel(r"$W/E_{\rm thr}$    (a valid edge lies to the left of its marker)", labelpad=6)
    legend(b, ncol=4, title=r"Quantum parameter $\Lambda$", title_fontsize=9)
    fig.savefig(figures/"fig1_ji_relation_test.png", dpi=180, facecolor="white")
    plt.close(fig)


def micro(data, figures):
    info = json.loads((data/"summary_v2.json").read_text())["micro"]
    lam = info["Lambda"]
    recs = [r for r in rows(data/"splittings.csv") if float(r["Lambda"]) == lam]
    eth = 2*math.pi*lam**2
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 5.6), gridspec_kw={"width_ratios": [1.08, 1]})
    fig.subplots_adjust(top=0.86, bottom=0.245, left=0.084, right=0.96, wspace=0.48)
    a.set_title(r"A   Candidate screen at $\Lambda=0.060$", loc="left")
    for color, marker, name, test in [
            (MUTED, "o", "Above gap cut", lambda r: r["raw3"] == "False"),
            (RUST, "x", "Other low gaps", lambda r: r["raw3"] == "True" and r["screen3"] == "False"),
            (TEAL, "D", "Pass", lambda r: r["screen3"] == "True")]:
        sub = [r for r in recs if test(r)]
        a.scatter([float(r["dE"])/eth for r in sub], [float(r["gap250"])/eth for r in sub],
                  marker=marker, color=color, s={"o": 21, "x": 29, "D": 39}[marker],
                  alpha=0.65 if marker == "o" else 0.95, linewidth=1,
                  label=f"{name} ({len(sub)})")
    a.axhline(3, color=INK, lw=1, ls=(0, (3, 3)))
    a.axvline(3, color=INK, lw=1, ls=(0, (3, 3)))
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlabel(r"Asymmetry $|\Delta E|/E_{\rm thr}$", labelpad=6)
    a.set_ylabel(r"Gap $(\epsilon_1-\epsilon_0)/E_{\rm thr}$", labelpad=6)
    legend(a, ncol=3, handlelength=1.0)
    b.set_title("B   How the label affects ranks", loc="left")
    keys = ["action", "barrier", "asymmetry", "separation", "length", "participation"]
    labels = ["Action proxy", "Barrier", "Asymmetry", "Separation", "Path length", "Participation"]
    y = np.arange(len(keys))
    b.set_yticks(y, labels)
    b.tick_params(axis="y", length=0, pad=6)
    b.spines["left"].set_visible(False)
    b.set_xlim(-0.02, 1.03)
    b.set_ylim(len(keys)-0.45, -0.55)
    b.axvline(0.5, color=MUTED, lw=1, ls=(0, (3, 3)))
    for i in y:
        b.axhline(i, color=LIGHT, lw=0.8, zorder=-1)
    for record, name, color, marker, dy in [
            (info["screen3"]["pooled"], "All paths", TEAL, "D", -0.11),
            (info["screen3"]["after_asymmetry_cut"], "After asymmetry cut", RUST, "o", 0.11)]:
        b.scatter([record["auc"][k] for k in keys], y+dy, s=44, marker=marker, c=color,
                  label=f"{name} ({record['positive']}+ / {record['negative']}−)")
    b.set_xlabel(r"Pairwise AUC for the $3E_{\rm thr}$ screen", labelpad=6)
    legend(b, ncol=2, handlelength=1.0)
    fig.savefig(figures/"fig2_dw_micro_predictors.png", dpi=180, facecolor="white")
    plt.close(fig)


def make_plots(root):
    data, figures = root / "data", root / "figures"
    figures.mkdir(exist_ok=True)
    coverage(data, figures)
    micro(data, figures)


if __name__ == "__main__":
    make_plots(Path(__file__).resolve().parent)

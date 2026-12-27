#!/usr/bin/env python3
"""Optional rendering of the study weights and working log correlation matrix."""

import json
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parent
INK = "#162d44"
TEXT = "#40576c"
COLORS = {
    "BMWc16": ("BMWc", "#17476d"),
    "Pet16_all": ("Petreczky", "#2c9586"),
    "Ath22_SP": ("Spectral projectors", "#e18925"),
    "Bonanno24_PTBC": ("PTBC", "#9761a2"),
}


def draw():
    panel = json.loads((ROOT / "results_summary.json").read_text())["module_DE_reconcile"]
    nodes = [r for r in panel["reconciled_curve"] if 300 <= r["T_MeV"] <= 600]
    n = len(nodes)
    meta = panel["fit_covariance"]
    assert [r["T_MeV"] for r in nodes] == meta["T_MeV"][:n]
    corr = np.asarray(meta["correlation"])[:n, :n]
    weights = [{item["name"]: item["weight"] for item in r["inputs"]} for r in nodes]
    assert all(abs(sum(row.values()) - 1) < 1e-12 for row in weights)
    temps = [f"{r['T_MeV']:.0f}" + ("*" if r["bmwc_interpolated"] else "") for r in nodes]
    ticks = np.arange(n)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "text.color": INK,
                         "axes.labelcolor": INK, "xtick.color": TEXT, "ytick.color": TEXT})
    fig = plt.figure(figsize=(12.6, 6.5), dpi=160, facecolor="white")
    ax = fig.add_axes([0.077, 0.245, 0.397, 0.592])
    heat = fig.add_axes([0.565, 0.245, 0.398, 0.592])
    for axis, title in [(ax, "Weight in each temperature average"),
                        (heat, "Correlation in the power-law fit")]:
        axis.set_title(title, fontsize=15.3, weight="bold", loc="left", pad=34, color=INK)
        axis.tick_params(length=0, pad=7)
        axis.set_yticks(ticks, temps)
        for spine in axis.spines.values():
            spine.set_visible(False)
        axis.set_ylim(n-0.5, -0.5)
    ax.text(0, 1.038, "Share of inverse-variance weight", color=TEXT, transform=ax.transAxes)
    heat.text(0, 1.038, r"Model correlations of $\ln(\chi^{1/4} / \mathrm{MeV})$", color=TEXT, transform=heat.transAxes)
    ax.set_xlim(0, 1)
    ax.set_xticks(np.linspace(0, 1, 5), ["0", "25", "50", "75", "100%"])
    ax.set_ylabel("Temperature (MeV)", labelpad=9)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#e2e8ee", linewidth=0.8)
    offset = np.zeros(n)
    for key, (_, color) in COLORS.items():
        width = np.array([w.get(key, 0) for w in weights])
        ax.barh(ticks, width, left=offset, height=0.70, color=color, linewidth=0)
        offset += width
    for j, row in enumerate(weights):
        ax.text(0.028, j, f"{100*row['BMWc16']:.2f}%", va="center", color="white", weight="bold")
    handles = [Patch(color=color, label=label) for label, color in COLORS.values()]
    ax.legend(handles=handles, frameon=False, loc="upper left", bbox_to_anchor=(0, -0.104),
              ncol=2, borderaxespad=0, borderpad=0, columnspacing=1.7, handlelength=1.1,
              fontsize=10.5, handletextpad=0.5)
    palette = LinearSegmentedColormap.from_list("corr", ["#f7fbfd", "#d8eaf1", "#9dced3",
                                                           "#438b9f", "#17476d"])
    heat.imshow(corr, vmin=0, vmax=1, cmap=palette, aspect="auto", interpolation="nearest")
    heat.set_xticks(ticks, temps)
    heat.set_xlabel("Temperature (MeV)", labelpad=10)
    heat.set_xticks(ticks[:-1]+0.5, minor=True)
    heat.set_yticks(ticks[:-1]+0.5, minor=True)
    heat.tick_params(which="minor", length=0)
    heat.grid(which="minor", color="white", linewidth=1.4)
    for i, j in np.ndindex(corr.shape):
        val = corr[i, j]
        heat.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=10.5,
                  color="#ffffff" if val >= 0.77 else INK, weight="bold" if val > 0.85 else "normal")
    fig.text(0.077, 0.037, "* BMWc value interpolated between tabulated temperatures. "
             "The curve uses only BMWc at and above 600 MeV.", fontsize=10.5, color=TEXT)
    fig.savefig(ROOT / "fit_diagnostics.png", metadata={"Software": "PC-013894"})
    plt.close(fig)


if __name__ == "__main__":
    draw()

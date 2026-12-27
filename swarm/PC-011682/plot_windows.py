#!/usr/bin/env python3
"""Generate the figure in solution.md directly from the two diagnostic datasets."""

import json
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator

DATA = Path(__file__).resolve().parent / "data"
INK, MUTED, RULE = "#172E45", "#495E72", "#DCE4EB"
BLUE, TEAL, ROSE = "#205989", "#007965", "#B33538"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": RULE,
        "axes.axisbelow": True,
        "mathtext.fontset": "dejavusans",
    }
)
fig, (ax, bx) = plt.subplots(1, 2, figsize=(12.4, 5.05), gridspec_kw={"width_ratios": [1.12, 1.0]})
fig.subplots_adjust(left=0.074, right=0.978, bottom=0.25, top=0.775, wspace=0.27)
for axis in (ax, bx):
    axis.tick_params(length=0, pad=7)
    axis.grid(axis="x", color=RULE, linewidth=0.75)

ax.text(
    0,
    1.28,
    "A   Splittings passing the SHiP cuts",
    fontsize=14,
    fontweight="bold",
    transform=ax.transAxes,
)
ax.text(
    0,
    1.12,
    r"Archived grid at $\eta=0.50$ rad, both orderings"
    + "\n"
    + r"At least one mixing passes all three cuts at each marker.",
    color=MUTED,
    fontsize=9.5,
    transform=ax.transAxes,
    linespacing=1.4,
)
ax.set_xscale("log")
ax.set_xlim(5.8e-10, 1.65e-4)
ax.set_xticks(np.logspace(-9, -4, 6))
ax.xaxis.set_minor_locator(NullLocator())
ax.set_xlabel(r"Physical mass splitting $\Delta M$  [eV]", labelpad=8)
ax.set_ylabel(r"Average mass $\overline{M}$  [GeV]", labelpad=10)
ax.set_ylim(-0.54, 3.54)
ax.set_yticks([0, 1, 2, 3], ["0.50", "0.75", "1.00", "1.50"])
for y in (0.5, 1.5, 2.5):
    ax.axhline(y, color=RULE, lw=0.6)
with np.load(DATA / "fisher_maps.npz", allow_pickle=False) as f:
    d = 10.0 ** f["ship_logdM"]
    for o, dy, shape, color in [("IH", 0.14, "o", BLUE), ("NH", -0.14, "s", TEAL)]:
        ok = (f["ship_" + o] <= 0.20) & (f["ship_sm_" + o] >= 3) & (f["ship_sd_" + o] >= 3)
        for i in range(4):
            low = ok[i, f["ship_logU2"] <= -7, :].any(axis=0)
            extra = ok[i].any(axis=0) & ~low
            ax.scatter(
                d[extra],
                np.full(extra.sum(), i + dy),
                s=20,
                marker=shape,
                facecolors="white",
                edgecolors="#8595A4",
                lw=1,
                zorder=2,
            )
            ax.scatter(
                d[low],
                np.full(low.sum(), i + dy),
                s=29,
                marker=shape,
                edgecolors="none",
                facecolors=color,
                zorder=3,
            )
ax.text(8.0e-10, -0.135, "NH   0 under cap", va="center", color=TEAL, fontsize=8.5)


def handle(shape, color, label, face=None):
    return Line2D(
        [],
        [],
        ls="",
        marker=shape,
        color=color,
        markerfacecolor=face or color,
        label=label,
        markersize=6,
    )


ax.legend(
    handles=[
        handle("o", BLUE, r"IH, $U^2\leq10^{-7}$"),
        handle("s", TEAL, r"NH, $U^2\leq10^{-7}$"),
        handle("o", "#8595A4", r"Higher $U^2$ only", "white"),
    ],
    frameon=False,
    loc="upper center",
    bbox_to_anchor=(0.5, -0.28),
    ncol=3,
    columnspacing=1.2,
    handletextpad=0.45,
    fontsize=9,
)

bx.text(
    0,
    1.28,
    r"B   Phase dependence of the BAU",
    fontsize=14,
    fontweight="bold",
    transform=bx.transAxes,
)
bx.text(
    0,
    1.12,
    r"IH, $\overline{M}=1$ GeV, $U^2=10^{-7}$, $\Delta M=10^{-4}$ eV"
    + "\n"
    + r"Solver test outside the restricted SHiP reach.",
    color=MUTED,
    fontsize=9.5,
    transform=bx.transAxes,
    linespacing=1.4,
)
rows = [
    r for r in json.loads((DATA / "phase_checks.json").read_text())["rows"] if r["M_GeV"] == 1.0
]
phase = np.array([r["eta_rad"] for r in rows])
ys = np.array([r["Y"] for r in rows])
bx.set_xlim(1.34, 1.66)
bx.set_xticks([1.35, 1.4, 1.45, 1.50, 1.55, 1.60, 1.65])
bx.set_ylim(0, 1.32)
bx.set_yticks([0, 0.25, 0.5, 0.75, 1.0, 1.25])
bx.set_xlabel(r"Majorana phase $\eta$  [rad]", labelpad=8)
bx.set_ylabel(r"$r_x=\mathrm{std}(Y_B)/\mathrm{mean}(|Y_B|)$", labelpad=8)
bx.axhspan(0.5, 1.32, color="#FFF1EF", alpha=0.75, zorder=-2)
bx.axhline(0.5, ls=(0, (4, 3)), color=ROSE, lw=1.4)
bx.text(1.348, 0.54, "0.5", fontsize=9, weight="bold", color=ROSE)
for n, marker, ls, color in [(6, "s", "--", "#788B9C"), (24, "o", "-", BLUE)]:
    v = ys[:, :: 24 // n]
    y = v.std(axis=1) / np.abs(v).mean(axis=1)
    bx.plot(
        phase,
        y,
        ls,
        color=color,
        marker=marker,
        ms=4 if n == 6 else 4.7,
        markeredgewidth=1,
        markerfacecolor="white" if n == 6 else color,
        lw=1.3 if n == 6 else 1.9,
        label=f"{n} samples of " + r"$x=\mathrm{Re}\,\omega$",
    )
bx.legend(
    frameon=False,
    loc="upper center",
    bbox_to_anchor=(0.5, -0.28),
    ncol=2,
    columnspacing=1.2,
    handletextpad=0.55,
    fontsize=9,
)
fig.savefig(DATA / "window_checks.png", dpi=165, facecolor="white")

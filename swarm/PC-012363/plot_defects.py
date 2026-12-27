#!/usr/bin/env python3
"""Plot Table 4B and 4C from the saved numerical results (optional)."""
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator

DATA = Path(__file__).resolve().parent / "data"


def main():
    fits = json.loads((DATA / "defect_scaling.json").read_text())
    ratios = json.loads((DATA / "defect_ratios.json").read_text())
    ink, grid = "#172b40", "#dce2e7"
    blue, rust, teal, gray = "#1e5da8", "#ac4a19", "#007765", "#666479"
    plt.rcParams.update({"font.size": 11, "text.color": ink, "axes.labelcolor": ink,
                         "xtick.color": ink, "ytick.color": ink, "axes.edgecolor": grid,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "mathtext.fontset": "dejavusans"})
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 4.4))
    fig.subplots_adjust(left=.085, right=.985, bottom=.16, top=.86, wspace=.30)
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.grid(axis="y", lw=.8, color=grid)
        ax.tick_params(length=0, pad=7)
    a.set_title("A   Extrapolating the crossing", loc="left",
                fontweight="bold", fontsize=13, pad=13)
    handles = []
    for key, color, symbol, label in [('fixed', blue, 'o', 'Fixed spacing'),
                                       ('matched', rust, 's', 'Matched density')]:
        entry = fits[key]
        fit = entry['fits']['linear']
        y, slope = fit['coefficients']
        xmax = 1000/min(fit['M'])**2
        a.plot([0,xmax], [y,y+slope*xmax/1000], color=color, lw=1.7)
        for row in entry['crossings']:
            m = row['M']
            if m in fit['M'] or m == 64:
                face = color if m in fit['M'] else 'white'
                a.plot(1000/m**2, row['fine'], marker=symbol, markersize=6.6,
                       color=color, markeredgewidth=1.55, markerfacecolor=face)
        handles.append(Line2D([],[], marker=symbol, color=color, label=label, lw=1.7))
    a.set_xlim(0,4.1)
    a.set_xticks(range(5))
    a.set_ylim(.225,.232)
    a.set_yticks([.225,.226,.227,.228,.229,.230,.231,.232])
    a.set_ylabel(r"Interpolated crossing $t_M$")
    a.set_xlabel(r"$10^3/M^2$", labelpad=7)
    a.legend(handles=handles, loc="upper left", frameon=False, fontsize=10)
    a.text(.975,.325, r"Open symbols show $M=64$", color=ink, fontsize=9.5,
           transform=a.transAxes, ha="right")

    b.set_title("B   Relaxation at small gate spacing", loc="left",
                fontweight="bold", fontsize=13, pad=13)
    measured = sorted((r['t'], r['ratio']) for r in ratios if r['M']==48)
    tvals = [i/1000 for i in range(50,151)]
    b.semilogy(*zip(*measured), marker='o', lw=0, color=teal, markersize=7,
               label=r"Relaxed, matched density, $M=48$")
    b.semilogy(tvals, [math.exp(-.3*math.pi/(2*t)) for t in tvals],
               lw=1.9, color=gray, ls='--', label="Discarded pocket estimate")
    b.set_xlim(.044,.156)
    b.set_xticks([.05,.07,.10,.15])
    b.set_ylim(4.e-5,1.3)
    b.yaxis.set_minor_locator(NullLocator())
    b.set_xlabel(r"Gate distance $t=d/a$", labelpad=7)
    b.set_ylabel(r"Energy ratio $E_{\rm vac}/E_{\rm int}$")
    b.legend(loc="lower right", frameon=False, fontsize=10)
    fig.savefig(DATA/"defect_comparison.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()

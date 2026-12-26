#!/usr/bin/env python3
"""Regenerate Figure 1 directly from the rate and switch-off tables."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

from audit_rates import ROOT, PRIMARY, BONDS, definition, read_csv

IS = ("IS", "isa=0.25_R=2.50_K=1", 20.0)
CELL = ("CELL", "a=0.30_lc=2.0_Kh=2_Kc=1", 10.0)
BLUE, RED, GREEN, PURPLE = "#12638B", "#BD4820", "#087964", "#7B519B"
INK, MUTED = "#162F45", "#4F6070"
FILENAME = "fig1_rates_and_asymmetry.png"  # retained for existing links

def series(rows, spec, t_min=0.095):
    return sorted((r for r in rows if definition(r) == spec and float(r["T"]) >= t_min),
                  key=lambda r: -float(r["T"]))

def values(rows, column):
    return [float(r[column]) for r in rows]

def draw(ax, rows, column, color, marker, label, se=None, ls="-", width=1.8):
    x = [1/t for t in values(rows, "T")]
    ax.errorbar(x, values(rows, column), yerr=values(rows, se) if se else None,
                fmt=marker, color=color, ls=ls, ms=5.5, markeredgewidth=0.8,
                capsize=2.7, elinewidth=1.15, label=label, lw=width)

def make_figure(data, figs):
    rates = read_csv(data / "main_rates.csv")
    diag = read_csv(data / "slice_diagnostics.csv")
    cr = series(rates, PRIMARY)
    plt.rcParams.update({
        "font.family":"DejaVu Sans", "font.size":10, "axes.labelsize":10,
        "axes.spines.top":False, "axes.spines.right":False, "axes.edgecolor":"#8A99A4",
        "xtick.color":MUTED, "ytick.color":MUTED, "text.color":INK,
        "axes.labelcolor":INK, "axes.titlecolor":INK, "legend.fontsize":9.3,
        "legend.frameon":False, "axes.titleweight":"bold",
    })
    fig, axs = plt.subplots(2, 2, figsize=(12, 8.5))
    fig.subplots_adjust(left=0.085, right=0.975, top=0.875, bottom=0.135,
                        wspace=0.245, hspace=0.425)
    fig.text(0.085, 0.955, "Local activity during cooling", fontsize=19, weight="bold")
    fig.text(0.085, 0.915, "2D soft spheres    /    1,000 particles    /    "
             "Temperature decreases to the right on a reciprocal scale", fontsize=10.3, color=MUTED)
    titles = ["A    Onset rates at previously inactive sites",
              "B    Onset ratio by activity definition",
              "C    Switch-off of a slice mark",
              "D    Fraction without a nearby active particle"]
    for k, (ax, title) in enumerate(zip(axs.flat, titles)):
        ax.set_title(title, loc="left", fontsize=11.5, pad=11)
        ax.grid(axis="y", color="#d8e0e7", lw=.75)
        ax.set_axisbelow(True)
        ax.tick_params(length=3, pad=4)
        ticks = [0.3, 0.2, 0.15, 0.125, 0.11, 0.095]
        if k == 2:
            ticks = ticks + [0.085]
        ax.set_xticks([1/t for t in ticks], [f"{t:.3f}" for t in ticks], fontsize=9)
        ax.set_xlim(3.05, 12.05 if k == 2 else 10.85)
        ax.axvline(1/0.1205, color="#8999a3", linestyle=":", lw=1.1, zorder=0)
        if k >= 2:
            ax.set_xlabel(r"Temperature $T$")
            ax.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    a, b, c, d = axs.flat
    draw(a, cr, "kp_fac", RED, "o", "With nearby activity", "kp_fac_se")
    draw(a, cr, "kp_unf", BLUE, "s", "Without nearby activity", "kp_unf_se")
    a.set_yscale("log")
    a.set_ylabel("Onsets per inactive particle per time")
    a.set_ylim(2.5e-5, .1)
    a.legend(loc="lower left")

    b.axhline(1, color=MUTED, lw=.8, ls="--")
    for spec, color, symbol, label in [(PRIMARY, BLUE, "o", "Cage-relative"),
                                         (IS, RED, "D", "Inherent structures"),
                                         (BONDS, GREEN, "^", "Bond breaking"),
                                         (CELL, PURPLE, "s", "Cells")]:
        rr = [r for r in series(rates, spec) if min(int(r["b_fac"]), int(r["b_unf"])) >= 5]
        draw(b, rr, "R_plus", color, symbol, label, "R_plus_se" if spec == PRIMARY else None,
             "-" if spec == PRIMARY else "--", 2.1 if spec == PRIMARY else 1.25)
    b.set_yscale("log")
    b.set_ylim(.8, 70)
    b.set_ylabel(r"$\mathcal{R}_+$  (with / without nearby activity)")
    b.legend(loc="upper left")

    for spec, color, marker, label in [(PRIMARY, BLUE, "o", "Cage-relative, width 10"),
                                       (BONDS, GREEN, "^", "Bond breaking, width 20")]:
        kept = [r for r in series(diag, spec, t_min=0) if r["keep"] == "1"]
        draw(c, kept, "p_off", color, marker, label)
    c.set_ylim(.38, 1.03)
    c.set_yticks([.4,.5,.6,.7,.8,.9,1])
    c.set_ylabel(r"$P(h_m=0\mid h_{m-1}=1)$")
    c.legend(loc="lower right")

    draw(d, cr, "p0_unf", MUTED, "D", r"Inactive site-slices  $p_0$", ls="--")
    draw(d, cr, "fp_unf", BLUE, "o", r"Onsets  $f_+^{\rm unf}$", "fp_unf_se")
    d.set_ylim(-.035, 1.065)
    d.legend(loc="lower right")
    fig.text(.085, .048, "A, B, D   Onset comparisons through T = 0.095. Bars give one seed jackknife SE for the primary indicator.",
             color=MUTED, fontsize=9.1)
    fig.text(.085, .022, "C   Pooled probabilities with ≥10 switch-offs per class. Dotted lines mark the reference mode-coupling fit.",
             color=MUTED, fontsize=9.1)
    figs.mkdir(parents=True, exist_ok=True)
    fig.savefig(figs / FILENAME, dpi=175, facecolor="white")
    plt.close(fig)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=ROOT / "data")
    ap.add_argument("--figs", type=Path, default=ROOT / "figs")
    args = ap.parse_args()
    make_figure(args.data, args.figs)

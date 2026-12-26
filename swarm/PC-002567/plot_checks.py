#!/usr/bin/env python3
"""Regenerate the figures for the review. Matplotlib is optional for other checks."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from refit import fits, group_runs

HERE = Path(__file__).resolve().parent
INK = "#182d42"
BLUE = "#1268a2"
ORANGE = "#b74811"
GRID = "#dae1e8"


def style(axes):
    for ax in axes:
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, linewidth=0.8)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("bottom", "left"):
            ax.spines[side].set_color("#94a1ad")
        ax.tick_params(length=3, color="#94a1ad", pad=5)


def barriers(output):
    data = json.loads((HERE / "summary_results.json").read_text())
    rows = group_runs(data)[8, 0.455]
    L = np.array([r["L"] for r in rows])
    df = np.array([r["dF"] for r in rows])
    se = np.array([r["dF_err"] for r in rows])
    f = fits(rows)
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.6, 4.1),
                               gridspec_kw={"width_ratios": [1.3, 1]})
    fig.subplots_adjust(top=.84, bottom=.18, left=.075, right=.98, wspace=.30)
    style((a, b))
    a.set_title(r"(a)  $p=8$, $T=0.455$", loc="left")
    a.errorbar(L, df, yerr=se, color=INK, marker="o", linestyle="none",
               ms=6, elinewidth=1.3, capsize=4, zorder=4, label="Barrier")
    x = np.linspace(L[0], L[-1], 200)
    for key, pred, color, line, lab in [
            ("linear", x, BLUE, "-", r"$A+sL$"),
            ("log", np.log(x), ORANGE, "--", r"$C+q\ln L$")]:
        fit = f[key]
        a.plot(x, fit["intercept"] + fit["slope"]*pred,
               line, color=color, lw=2, label=lab)
    a.set(xlabel=r"Linear size $L$", ylabel=r"Barrier $\Delta F$",
          xticks=L, xlim=(10, 102), ylim=(2.65, 5.74))
    a.legend(loc="upper left", frameon=False, ncol=1, handlelength=2.4)
    b.set_title("(b)  Linear slope by size cutoff", loc="left")
    # Keep only fits with positive residual degrees of freedom.
    series = [fits(rows[i:])["linear"] for i in range(len(rows)-2)]
    y = [r["slope"] for r in series]
    e = [r["se_slope"] for r in series]
    b.axhline(0, color=INK, linewidth=1.0, ls="--")
    b.errorbar(L[:-2], y, yerr=e, color=BLUE, marker="o", linestyle="none",
               ms=6, elinewidth=1.5, capsize=5, zorder=4)
    b.set(xlabel=r"Minimum size $L_{\min}$", ylabel=r"Fitted slope $s$",
          xticks=L[:-2], xlim=(11, 53), ylim=(-.012, .038))
    fig.savefig(output / "barrier_fits.png", dpi=180, facecolor="white")
    plt.close(fig)



def equilibrium_curve(path, fields):
    from analyze_umbrella_ext import load_umb
    from xy_barriers import chain_wham
    header, wins, counts, _, _ = load_umb(str(path))
    mu, T = header["mu_ref"], header["T"]
    n = np.arange(header["nmin"], header["nmax"] + 1)
    log_z, _, _ = chain_wham(counts, wins, n, 1/T, mu)
    logp = log_z[None, :] - (fields[:, None]+mu)*n[None, :]/T
    p = np.exp(logp - logp.max(axis=1)[:, None])
    return p @ (1-n/header["L"]**2) / p.sum(axis=1)


def xy_scan(output):
    from analyze_ramps import aggregate, RAW
    root = HERE / "xy_data"
    ramps = {(r["T"], r["grid"], r["D"]): r for r in aggregate(RAW)}
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 4.25), gridspec_kw={"width_ratios": [1.08, 1]})
    fig.subplots_adjust(top=.84, bottom=.21, left=.072, right=.985, wspace=.25)
    style((a, b))
    a.set_title(r"(a)  Equilibrium response,  $L=16$", loc="left")
    fields = np.linspace(1.16, 1.214, 400)
    for d in (1.18, 1.20):
        a.axvline(d, lw=1.1, ls=":", color=INK)
    for temp, color in [(410, ORANGE), (420, BLUE)]:
        v = np.array([equilibrium_curve(root / f"xy{temp}_16{run}", fields)
                      for run in ("a", "b")])
        a.fill_between(fields, v.min(axis=0), v.max(axis=0), color=color, alpha=.25)
        a.plot(fields, v.mean(axis=0), color=color, lw=2, label=f"T = {temp/1000:.3f}")
    a.legend(loc="upper left", frameon=False)
    a.set(xlim=(fields[0], fields[-1]), ylim=(-.03, 1.02),
          xticks=[1.16, 1.17, 1.18, 1.19, 1.20, 1.21],
          xlabel=r"Vacancy potential $D=-\mu$", ylabel="Mean vacancy fraction")
    b.set_title(r"(b)  Metropolis scans,  $L=16$", loc="left")
    b.axhline(0.0, color=INK, lw=1, ls="--")
    cases = [(0.410, "coarse", 1.20), (0.420, "coarse", 1.20),
             (0.420, "shifted", 1.18), (0.420, "added", 1.18)]
    ticks = []
    for i, key in enumerate(cases):
        r = ramps[key]
        color = ORANGE if r["T"] == 0.41 else BLUE
        x = np.linspace(i-.34, i+.14, len(r["diffs"]))
        b.scatter(x, r["diffs"], s=19, facecolors="none", edgecolors=color, lw=1.1, alpha=.88)
        b.errorbar(i+.295, r["lag"], yerr=r["se"], color=INK, capsize=4, marker="D", ms=5)
        ticks.append(f"T = {r['T']:.2f}\nD = {r['D']:.2f}\n{r['grid']}")
    b.set(xlim=(-.48, len(cases)-.52), xticks=range(len(cases)), xticklabels=ticks,
          ylabel=r"Vacancy fraction, $V_{\downarrow}-V_{\uparrow}$")
    b.set_ylim(min(-.10, b.get_ylim()[0]-.02), max(.95, b.get_ylim()[1]+.02))
    b.tick_params(axis="x", labelsize=10)
    fig.savefig(output / "xy_scan.png", dpi=180, facecolor="white")
    plt.close(fig)



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                         "axes.titlepad": 13, "axes.titlesize": 13, "axes.titleweight": "bold",
                         "axes.labelpad": 7, "text.color": INK, "xtick.color": INK,
                         "ytick.color": INK, "axes.labelcolor": INK,
                         "legend.fontsize": 10, "axes.unicode_minus": True})
    barriers(args.output)
    xy_scan(args.output)


if __name__ == "__main__":
    main()

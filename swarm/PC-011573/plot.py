#!/usr/bin/env python3
"""Generate the three comparisons in windows.png from the archive and replay errors."""
import csv
import json
import os
import tempfile

from audit import BASE, HEAD, PAIRS, check_inputs


def make_plot():
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    data = json.loads((BASE/"summary.json").read_text(encoding="utf-8"))
    by_run = check_inputs(data)
    with (BASE/"participation.csv").open(newline="", encoding="utf-8") as src:
        shares = {r["label"]:r for r in csv.DictReader(src)}
    ink = "#142c40"
    muted = "#405569"
    blue, red, green = "#17649a", "#b84919", "#168174"
    style = {256: (blue, "o"), 512: (red, "s"), 1024: (green, "^")}
    mpl.rcParams.update({"font.family":"DejaVu Sans", "font.size":11,
                         "axes.labelcolor":ink, "text.color":ink, "axes.edgecolor":"#a9bbc8",
                         "xtick.color":muted, "ytick.color":muted, "mathtext.fontset":"dejavusans"})
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.55), width_ratios=(1.3, 1, 1))
    fig.subplots_adjust(left=.055, right=.985, bottom=.175, top=.785, wspace=.325)
    titles = ("A   All modes in a fixed window", "B   Same scaled interval", "C   Participation in the fit")
    notes = (r"$0.05\leq\omega/\omega_D\leq0.12$", r"$N=256$ at two pressures per interval",
             r"$N\,\mathrm{PR}\leq 50$ in the window of A")
    for ax, title, note in zip(axes, titles, notes):
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.grid(axis="y", color="#dde6eb", linewidth=.9)
        ax.tick_params(axis="both", which="major", length=0, pad=7)
        ax.set_axisbelow(True)
        ax.text(0, 1.205, title, ha="left", va="top", transform=ax.transAxes,
                fontweight="bold", fontsize=13)
        ax.text(0, 1.095, note, ha="left", va="top", transform=ax.transAxes, color=muted, fontsize=11)
    a, b, c = axes
    for ax in (a,b):
        ax.set(ylim=(-.08,4.12), yticks=[0,1,2,3,4], ylabel=r"Fitted $s$")
    ps = (.3, .1, 1e-2, 1e-3, 1e-4, 1e-5)
    for dx, (n,(color,symbol)) in zip((-.16,0,.16), style.items()):
        obs = [(i+dx, by_run[n,p]["fits"][HEAD]) for i,p in enumerate(ps) if (n,p) in by_run]
        a.errorbar([i for i,_ in obs], [f["s"] for _,f in obs],
                   yerr=[f["se"] for _,f in obs], linestyle="none", marker=symbol,
                   color=color, markersize=6, elinewidth=1.5, capsize=3, label=f"$N={n}$")
    a.set_xticks(range(len(ps)), ["0.3","0.1",r"$10^{-2}$",r"$10^{-3}$",r"$10^{-4}$",r"$10^{-5}$"])
    a.set(xlim=(-.55,len(ps)-.55), xlabel="Target pressure $p$ (decreasing)")
    a.legend(frameon=False, loc="upper right", borderpad=.12, fontsize=10, handletextpad=.2)
    a.xaxis.labelpad = 10
    for j, (tag,p,q) in enumerate(PAIRS):
        for x, pressure in ((j-.19, p), (j+.19, q)):
            f = by_run[256,pressure]["wstar_fits"][tag]
            b.errorbar(x, f["s"], yerr=f["se"], fmt="o", color=blue, markersize=6,
                       elinewidth=1.5, capsize=3)
            exponent = int(f"{pressure:e}".split("e")[1])
            b.annotate(r"$p=10^{%d}$"%exponent, (x, f["s"]-f["se"]), xytext=(0,-9),
                       textcoords="offset points", ha="center", va="top", fontsize=10, color=blue)
    b.axvline(.5, color="#dde6eb", lw=1.0)
    b.set_xticks([0,1], ["[0.05, 0.15]", "[0.03, 0.08]"])
    b.set(xlim=(-.5,1.5), xlabel=r"Interval in $\omega/\Delta Z$")
    b.xaxis.labelpad = 10
    for p, line in ((.1, "-"),(.3, "--")):
        xs, ys = [], []
        for i,N in enumerate(style):
            if (N,p) not in by_run:
                continue
            f = by_run[N,p]["fits"][HEAD]
            x, y = i, f["n_npr_le_50"]/f["n"]
            xs.append(x)
            ys.append(y)
            color, symbol = style[N]
            replay = shares[by_run[N,p]["label"]]
            if (int(replay["n"]), int(replay["n_le_50"])) != (f["n"], f["n_npr_le_50"]):
                raise ValueError(f"Wrong participation sample for N={N}, p={p}")
            err = float(replay["se_fraction_le_50"])
            c.errorbar(x, y, yerr=err, color=color, fmt=symbol, markersize=5.5,
                       capsize=4, elinewidth=1.6, zorder=3)
            c.annotate(f"{y:.1%}", (x,y+err), xytext=(0,6), textcoords="offset points",
                       ha="center", va="bottom", fontsize=10.5,
                       bbox=dict(facecolor="white", edgecolor="none", pad=.6))
        c.plot(xs, ys, color="#718699", linestyle=line, lw=1.4, label=f"$p={p}$")
    c.set_xticks([0,1,2], ["256","512","1,024"])
    c.set(xlim=(-.34,2.32), ylim=(0,1), yticks=[0,.2,.4,.6,.8,1],
          xlabel="Particles $N$", ylabel="Share passing the cut")
    c.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    c.xaxis.labelpad = 10
    c.legend(frameon=False, loc="upper right", borderpad=.12, fontsize=10)
    fig.savefig(BASE/"windows.png", dpi=155, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=BASE) as cache:
        os.environ.setdefault("MPLCONFIGDIR", cache)
        make_plot()

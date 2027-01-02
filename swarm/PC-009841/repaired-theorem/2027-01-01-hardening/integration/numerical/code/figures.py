"""Redraw the publication figures from circuit-level CSVs. No simulation."""
import argparse
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, LogLocator, FixedLocator

ROOT = Path(__file__).resolve().parents[1]
CLOSED = ((1., .5), (1., 2.), (.5, 2.), (.5, 4.))
INFO = ((.5, .5), (.375, 1.), (.25, 1.))
INK, GRID = "#1b2c39", "#d7e0e6"
SLATE, MAUVE, RED, BLUE, GREEN = "#687683", "#845281", "#bc4e24", "#205d95", "#008778"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9,
    "mathtext.fontset": "dejavusans", "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .65,
    "axes.labelcolor": INK, "axes.edgecolor": INK, "text.color": INK,
    "xtick.color": INK, "ytick.color": INK, "xtick.major.width": .6,
    "ytick.major.width": .6, "xtick.major.size": 3, "ytick.major.size": 3,
    "legend.frameon": False, "axes.axisbelow": True, "axes.titlepad": 7,
    "savefig.facecolor": "white"
})


def read(name):
    with (ROOT/"data"/(name+".csv")).open() as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        for k, v in row.items():
            try:
                row[k] = float(v)
            except ValueError:
                pass
    return rows


def subset(rows, **conditions):
    return [x for x in rows if all(x[key] == v for key, v in conditions.items())]


def mean(rows, metric):
    assert len(rows)
    return float(np.mean([x[metric] for x in rows]))


def save(fig, name):
    dest = ROOT/"figures"
    dest.mkdir(parents=True, exist_ok=True)
    fig.savefig(dest/(name+".pdf"), bbox_inches="tight", pad_inches=.04,
                metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(dest/(name+".png"), dpi=300, bbox_inches="tight", pad_inches=.04)
    plt.close(fig)


def decimal(x, _):
    return f"{x:g}"


def style(ax):
    ax.grid(axis="y", color=GRID, lw=.6, zorder=-3)
    ax.yaxis.set_major_formatter(FuncFormatter(decimal))


def params(a, v):
    return rf"$\alpha={a:g},\ \nu={v:g}$"


def by_size(rows, col):
    m = sorted(set(int(r["m"]) for r in rows))
    x = np.array([[r[col] for r in subset(rows, m=i)] for i in m])
    return np.array(m), x


def branch(name):
    closed = name == "closed"
    grid = CLOSED if closed else INFO
    rows = read("closed" if closed else "info")
    cols = len(grid)
    fig, axs = plt.subplots(2, cols, figsize=(7.45, 4.2 if closed else 4.45),
                            sharex=True, sharey=True, squeeze=False)
    fig.subplots_adjust(top=.815, left=.08, right=.989, bottom=.108, wspace=.13, hspace=.18)
    last = 3 if closed else 4
    keys = [("C1", SLATE, "o", "--", None),
            ("Independent", MAUVE, "v", ":", None),
            ("Degree 0", RED, "^", "-", 0), ("Degree 2", BLUE, "s", "-", 2),
            (f"Degree {last}", GREEN, "D", "-", last)]
    if not closed:
        keys.append(("Omitted mass", INK, None, (0, (4, 2)), None))
    for j, (a, v) in enumerate(grid):
        base = subset(rows, alpha=a, nu=v)
        for i, metric in enumerate(("joint", "click")):
            ax = axs[i, j]
            for label, color, marker, ls, d in keys:
                if label == "Independent" and i == 0 or label == "Omitted mass" and i == 1:
                    continue
                col = dict(C1="c1_"+metric, Independent="independent",
                           **{"Omitted mass": "tail"}).get(label, metric)
                m, x = by_size(subset(base, degree=d or 0), col)
                assert x.shape[1] == 6
                mu = x.mean(axis=1)
                if d == last:
                    # Circuit range. No error model for Haar means is assumed.
                    ax.fill_between(m, x.min(1), x.max(1), color=color, alpha=.16, lw=0)
                ax.plot(m, mu, color=color, lw=.9 if d is None else 1.4, ls=ls,
                        marker=marker, ms=3.7, mec="white", mew=.45,
                        mfc=color, zorder=4 if d == last else 2)
            if i == 0:
                ax.set_title(params(a, v))
            if i == 1:
                ax.set_xlabel("Modes  $m$", labelpad=3)
            if j == 0:
                ax.set_ylabel("Joint TV" if i == 0 else "Click TV")
            if closed:
                ax.set(ylim=(0, .535), yticks=np.arange(0, .51, .1), xlim=(3.5, 16.5),
                       xticks=[4, 8, 12, 16])
            else:
                ax.set_yscale("log")
                ax.set(ylim=(8.e-5, .85), yticks=[.0001, .001, .01, .1, .5],
                       xlim=(5.65, 14.35), xticks=[6, 8, 10, 12, 14])
                ax.yaxis.set_minor_locator(FixedLocator([]))
            style(ax)
    handles = [Line2D([], [], lw=1.35, color=c, marker=m, ms=4, ls=ls, label=l)
               for l, c, m, ls, d in keys]
    fig.legend(handles=handles, loc="upper center", ncol=len(handles), fontsize=7.6,
               columnspacing=1.25, handlelength=1.95, handletextpad=.5)
    save(fig, name)


def controls():
    rows = read("calibrate")
    window = read("windows")
    fig, (ax, b) = plt.subplots(1, 2, figsize=(7.35, 2.65))
    fig.subplots_adjust(left=.08, bottom=.22, right=.98, top=.85, wspace=.35)
    ax.set_title("(a)   Sector second moments", loc="left")
    ax.plot([0, .61], [0, .61], lw=1., color=SLATE, ls="--", zorder=0)
    for d, c, m in [(0, RED, "^"), (2, BLUE, "s"), (3, GREEN, "D")]:
        vals = subset(rows, degree=d)
        ax.errorbar([r["mse"] for r in vals], [r["empirical"] for r in vals],
                    yerr=[2*r["se"] for r in vals], fmt=m, c=c, markersize=4.1,
                    elinewidth=.9, capsize=2, label=f"$j={d}$")
    ax.set(xlim=(-.018, .62), ylim=(-.018, .62), xticks=[0, .2, .4, .6],
           yticks=[0, .2, .4, .6], xlabel="Spin prediction", ylabel="Mean squared score error")
    ax.legend(loc="upper left", fontsize=7.5, handletextpad=.35)
    style(ax)
    b.set_title("(b)   Sensitivity to the two windows", loc="left")
    groups = [(6, 3, .5), (8, 4, .5), (8, 3, 1.)]
    for i, (key, label, c) in enumerate([("open", "Open", GREEN),
                                         ("L", "$L$ only", BLUE), ("both", "Both", RED)]):
        vals = [[r["joint"] for r in subset(window, window=key, m=m, k=k, nu=v)]
                for m, k, v in groups]
        pos = np.arange(3)+.236*(i-1)
        b.bar(pos, np.mean(vals, axis=1), width=.206, color=c, label=label, zorder=2)
        b.vlines(pos, np.min(vals, axis=1), np.max(vals, axis=1), color=INK, lw=1.25)
    b.set_xticks(np.arange(3), [f"({m}, {k}, {v:g})" for m, k, v in groups])
    b.set(ylabel="Joint TV", xlabel="$(m,k,\\nu)$", ylim=(0, .37), yticks=[0, .1, .2, .3])
    b.legend(loc="upper left", ncol=3, fontsize=7, handlelength=1.2, columnspacing=1.)
    style(b)
    save(fig, "controls")


def excursion():
    single, fresh = read("excursion"), read("fresh")
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.02))
    fig.subplots_adjust(left=.08, bottom=.25, right=.98, top=.87, wspace=.34)
    labels = []
    a.set_title("(a)   Full excursion sampler", loc="left")
    b.set_title("(b)   Distance to top stationarity", loc="left")
    for j, (alpha, nu) in enumerate(INFO):
        for m in (6, 8, 10):
            if m < 10 and j == 2:
                continue
            p = subset(single, m=m, alpha=alpha, nu=nu)
            f = subset(fresh, m=m, alpha=alpha, nu=nu)
            assert len(p) == len(f) == 6
            x = len(labels)
            labels.append(["A", "B", "C"][j]+str(m))
            lo = mean(f, "joint_lo")
            hi = mean(f, "joint_hi")
            a.errorbar(x-.08, (hi+lo)/2, yerr=(hi-lo)/2, fmt="s", ms=3.5,
                       capsize=3, color=BLUE, label="Fresh paths, interval" if not x else None)
            a.scatter(x+.08, mean(p, "joint"), marker="o", s=21, facecolor="none",
                      edgecolors=RED, zorder=4, label="One path" if not x else None)
            for dx, vals, field, c, marker, title in [
                  (-.09, p, "arrival_tv", RED, "^", "Arrival"),
                  (0, f, "worst_tv", SLATE, "x", "Worst after $m^2$"),
                  (.09, p, "final_tv", GREEN, "D", "After $m^2$")]:
                b.scatter(x+dx, mean(vals, field), s=18, c=c, marker=marker,
                          label=title if not x else None)
    for ax in (a, b):
        ax.set_xticks(range(len(labels)), labels)
        ax.legend(loc="upper center", bbox_to_anchor=(.5, -.14), fontsize=7.15,
                  ncol=3, columnspacing=1., handletextpad=.35, handlelength=1.35)
        ax.set_xlim(-.48, len(labels)-.52)
    a.set_ylim(0, .026)
    a.set_yticks(np.arange(0., .026, .005))
    a.set_ylabel("Joint TV")
    b.set_yscale("log")
    b.set_ylabel("Click TV")
    b.set_ylim(6.e-7, 1.)
    b.yaxis.set_major_locator(FixedLocator([1., .01, 1.e-4, 1.e-6]))
    b.yaxis.set_minor_locator(FixedLocator([]))
    for ax in (a, b):
        ax.grid(axis="y", color=GRID, lw=.6)
    save(fig, "excursion")


def timing():
    rows = read("timing")
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.08))
    fig.subplots_adjust(left=.11, bottom=.2, right=.98, top=.84, wspace=.24)
    records = []
    for j, cases in enumerate([
            [("reject", 0, "Degree 0", RED, "^", [256, 384]),
             ("reject", 3, "Degree 3", BLUE, "s", [256, 384])],
            [("warm", 4, "C1 start", GREEN, "D", [28, 32]),
             ("fresh", 4, "Fresh paths", MAUVE, "o", [14, 16])]]):
        ax = axes[j]
        for method, d, title, c, marker, new in cases:
            part = subset(rows, method=method, degree=d)
            x, vals = by_size(part, "seconds")
            assert vals.shape[1] == 3
            y = np.median(vals, axis=1)
            ax.vlines(x, vals.min(axis=1), vals.max(axis=1), color=c, lw=.7, alpha=.7)
            ax.plot(x, y, c=c, marker=marker, lw=1.25, ms=4, label=title)
            covar = np.log if j == 0 else np.asarray
            slope, intercept = np.polyfit(covar(x[-4:]), np.log(y[-4:]), 1)
            yh = np.exp(intercept+slope*covar(new))
            ax.plot([x[-1]]+new, [y[-1]]+yh.tolist(), ls="--", lw=.95,
                    c=c, marker=marker, markevery=[1, 2], ms=4, mfc="white")
            for m, s in zip(new, yh):
                records.append([method, d, m, s, slope, intercept])
        ax.set_yscale("log")
        if j == 0:
            ax.set_xscale("log", base=2)
            ax.set_xticks([8, 16, 32, 64, 128, 256, 384],
                          ["8","16","32","64","128","256","384"])
            ax.set_ylabel("Seconds per draw")
            ax.set_title("(a)   Capped rejection", loc="left")
        else:
            ax.set_xticks([6, 8, 12, 16, 20, 24, 28, 32])
            ax.set_title("(b)   Fitted field and local moves", loc="left")
        ax.grid(axis="y", color=GRID, lw=.6)
        ax.set_xlabel("Modes  $m$")
        ax.legend(loc="upper left", fontsize=7.5)
        ax.yaxis.set_major_locator(LogLocator(base=10, numticks=7))
        ax.yaxis.set_minor_locator(FixedLocator([]))
    save(fig, "timing")
    with (ROOT/"data"/"forecast.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["method","degree","m","seconds","slope","intercept"])
        w.writerows(records)


if __name__ == "__main__":
    funcs = {"closed": lambda: branch("closed"),
             "informative": lambda: branch("informative"), "controls": controls,
             "excursion": excursion, "timing": timing}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figure", choices=list(funcs)+["all"], default="all", nargs="?")
    args = parser.parse_args()
    for name, fn in funcs.items():
        if args.figure in (name, "all"):
            fn()


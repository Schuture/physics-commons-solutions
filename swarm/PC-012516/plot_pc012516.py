#!/usr/bin/env python3
"""Make diagnostics.png from the delivered tables. Requires Matplotlib."""
import csv
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

BASE = Path(__file__).resolve().parent
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"


def rows(name):
    with (BASE / f"table_{name}.csv").open(newline="") as f:
        return list(csv.DictReader(f))


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    import numpy as np

    ink, grey, teal, blue, amber = "#112e42", "#4d6175", "#006654", "#244b91", "#95410b"
    green_fill, blue_fill, orange_fill = "#afe5d4", "#d7e7fb", "#ffe0b7"
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                         "axes.labelcolor": ink, "axes.edgecolor": grey, "text.color": ink,
                         "xtick.color": grey, "ytick.color": grey, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.titlepad": 16, "axes.labelpad": 8})
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.2, 5.55), width_ratios=[.74, 1.26])
    fig.subplots_adjust(left=.083, bottom=.235, right=.98, top=.876, wspace=.255)
    fig.patch.set_facecolor("white")
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.grid(axis="y", linewidth=.7, color="#dbe5eb")
        ax.tick_params(length=3.4, pad=6)
    a.set_title("A    Band 1 at $T=4$", loc="left", weight="bold", fontsize=14)
    b.set_title("B    Real-pair interval at $T=4$", loc="left", weight="bold", fontsize=14)

    main = sorted([r for r in rows("zak_comparison") if
                   r["series"] in ["main", "sweep"] and float(r["g"]) > 0],
                  key=lambda r: float(r["g"]))
    g = [float(r["g"]) for r in main]
    a.set_yscale("log")
    a.set_ylim(4.e-12, .6)
    a.set_yticks(10.**np.arange(-10, 0, 2))
    a.set_xlim(.012, .262)
    a.set_xticks([.02, .05, .10, .15, .20, .25])
    a.set_xlabel("Loss $g$")
    a.set_ylabel(r"Distance to $0$ or $\pi$  (units of $\pi$)")
    for field, col, marker in [("E", amber, "o"), ("H", blue, "s")]:
        a.plot(g, [float(r["d_"+field+"_pi"]) for r in main], color=col,
               marker=marker, lw=1.6, ms=4.2, mew=.35, mec="white")
    a.text(.023, 9.e-4, "Electric field", color=amber, fontsize=12, weight="bold")
    a.text(.023, 2.e-7, "Magnetic field", color=blue, fontsize=12, weight="bold")
    a.text(.023, 4.2e-8, "numerical residual", color=blue, fontsize=10)
    a.text(.5, -.30, r"$\mathrm{Im}\,\Omega=-g/4$  ·  $M=14$  ·  $N_{\Omega}=160$",
           transform=a.transAxes, ha="center", fontsize=10, color=grey)

    points = rows("matter_thresholds")
    edges = rows("matter_edges")
    marks = json.loads((BASE / "result.json").read_text())["matter_gap_T4"]
    lo0, hi0 = marks["lossless_w_edges"]
    co = marks["numerical_landmarks"]["dominance_meets_close"]
    meet = marks["numerical_landmarks"]["moving_edges_meet"]
    edges.append(dict(g=meet["g"], w_lower=meet["w"], w_upper=meet["w"],
                      w_dominance_lower=meet["w"]))
    edges.append(dict(g=co["g"], w_lower=co["w"], w_upper=np.interp(
        co["g"], [float(r["g"]) for r in edges[:-1]], [float(r["w_upper"]) for r in edges[:-1]]),
                      w_dominance_lower=co["w"]))
    edges.sort(key=lambda x: float(x["g"]))
    g, lo, hi, d = (np.array([float(row[k]) for row in edges])
                    for k in ["g", "w_lower", "w_upper", "w_dominance_lower"])
    b.fill_betweenx(g, lo, d, color=orange_fill, lw=0)
    b.fill_betweenx(g, d, hi, color=blue_fill, lw=0)
    ws = [lo0] + [float(r["w"]) for r in points] + [hi0]
    gs = [0.] + [float(r["g_grow"]) for r in points] + [0.]
    b.fill_between(ws, 0, gs, color=green_fill)
    b.plot(ws, gs, color=teal, lw=2)
    b.plot(d[g <= co["g"]], g[g <= co["g"]], color=amber, lw=1.8, ls="--")
    b.plot(lo, g, color=ink, lw=1.8)
    b.plot(hi, g, color=ink, lw=1.8)
    b.set(xlim=(.602, .863), ylim=(0., .45), xlabel="Momentum $w$", ylabel="Loss $g$")
    b.set_xticks([.62, .66, .7, .74, .78, .82, .86])
    b.set_yticks([0, .10, .20, .30, .40])
    for w in [.622, .749]:
        r = next(x for x in points if float(x["w"]) == w)
        close = float(r["g_close"])
        b.plot([w, w], [0., close], ":", lw=1.4, color=grey)
        for key, col in [("g_close", ink), ("g_dom", amber), ("g_grow", teal)]:
            size = 16 if w == .622 and key != "g_close" else 38
            b.scatter([w], [float(r[key])], color=col, edgecolors="white", lw=.6, s=size, zorder=6)
        leader = dict(arrowstyle="-", lw=.8, color=grey, shrinkB=5)
        b.annotate(f"$w={w:.3f}$", (w, close), xytext=(0, 44) if w == .622 else (-5, 15),
                   arrowprops=leader if w == .622 else None, textcoords="offset points",
                   ha="center", fontsize=10, weight="bold")
    b.text(.613, .37, "Outside the split pair", color=grey, fontsize=10)
    b.text(.67, .218, "$q>r_+$", color=amber, weight="bold", fontsize=11)
    b.text(.776, .238, "$q<r_+<1$", color=blue, weight="bold", fontsize=11)
    b.text(.707, .065, "$r_+>1$", color=teal, weight="bold", fontsize=11)
    legend = [Patch(facecolor=c, edgecolor=l, label=t) for t,c,l in
              [("Gap mode grows", green_fill, teal), ("Gap mode leads, decays", blue_fill, blue),
               ("Companion leads", orange_fill, amber)]]
    b.legend(handles=legend, loc="upper center", ncol=3, fontsize=9.3, frameon=False,
             bbox_to_anchor=(.5,-.245), columnspacing=1.15, handletextpad=.55, handlelength=1.25)
    fig.savefig(BASE / "diagnostics.png", dpi=175, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    with TemporaryDirectory(dir=BASE) as config:
        os.environ.setdefault("MPLCONFIGDIR", config)
        plot()

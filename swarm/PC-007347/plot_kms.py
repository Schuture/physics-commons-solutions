#!/usr/bin/env python3
"""Reproduce the two KMS figures from ed_fss_summary.json. Use no fitted trend lines."""
import json
from itertools import groupby

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from review_tables import ED, HERE, audit

INK = "#182D41"
GRAY = "#556575"
GRID = "#D8E0E6"
BLUE = "#14658C"
RUST = "#AC4B18"
TEAL = "#007368"

plt.rcParams.update({
    "font.size": 11, "font.family": "DejaVu Sans", "text.color": INK,
    "axes.labelcolor": INK, "axes.edgecolor": GRID, "xtick.color": GRAY,
    "ytick.color": GRAY, "axes.spines.right": False, "axes.spines.top": False,
    "legend.frameon": False, "mathtext.fontset": "dejavusans",
    "figure.facecolor": "white", "axes.facecolor": "white"
})


def save(fig, name):
    fig.savefig(HERE / name, dpi=165, facecolor="white",
                metadata={"Software": "Matplotlib, plot_kms.py"})
    plt.close(fig)


def scaled_residual(ed):
    fig, axes = plt.subplots(nrows=1, ncols=2, figsize=(11.2, 4.55), sharey=True)
    fig.subplots_adjust(top=.81, bottom=.26, left=.082, right=.982, wspace=.095)
    fig.text(.082, .931, "Scaled residual for B in the [1, 3] window",
             fontsize=15, weight="bold", va="center")
    fig.text(.982, .931, "Bars show one block SE", color=GRAY, ha="right", va="center")
    palette = {16: (BLUE, "o"), 18: (RUST, "s"), 20: (TEAL, "^")}
    for ax, beta in zip(axes, ("0.0", "0.1")):
        group = ed["kms_ds_nonzero"][f"B_b{beta}_loW_1_3"]["rows"]
        ax.set_title(r"$\beta=$"+beta, fontsize=12, loc="left")
        ax.set_axisbelow(True)
        ax.axvspan(.09, 1/6, facecolor="#EFF4F7", zorder=0)
        ax.set_ylim(12, 64)
        ax.set_xlim(.09, .266)
        ax.set_yticks([15, 25, 35, 45, 55, 65])
        ax.set_xticks([.10, .125, .15, 1/6, .2, .225, .25],
                      ["0.10", "0.125", "0.15", "1/6", "0.20", "0.225", "0.25"])
        ax.tick_params(length=0, labelsize=10, pad=5)
        ax.grid(axis="y", linewidth=.7, color=GRID)
        ax.set_xlabel(r"Spin density $S/L$", labelpad=5)
        for r in group:
            L, S = r["L"], r["S"]
            c, mark = palette[L]
            x, y = S/L, r["scaled_L2_over_S"]
            single = r["nW"] == 1
            ax.errorbar(x, y, yerr=r["neg_GamS_se"]*L**2/S,
                        fmt=mark, color=c, mfc="white" if single else c,
                        ms=7, mew=1.6, elinewidth=1.1, capsize=3, zorder=2)
            if single and beta == "0.0":
                ax.annotate(f"{y:.1f}", (x,y), textcoords="offset points", xytext=(7,0),
                            va="center", color=c, fontsize=10, weight="bold")
    axes[0].set_ylabel(r"$Q=(L^2/S)\,(-\Gamma_S^{\rm KMS})$", labelpad=6)
    handles = [Line2D([],[], ls="", marker=m, ms=7, color=c, label=f"L = {L}")
               for L,(c,m) in palette.items()]
    handles.append(Line2D([],[],ls="", marker="o", mec=INK, mew=1.4, ms=7,
                          mfc="white", label="Open = 1 center, filled = 3"))
    handles.append(Patch(facecolor="#EFF4F7", edgecolor=GRID, label=r"$S/L\leq 1/6$"))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.53,.017),
               ncol=5, fontsize=10.5, handlelength=1.5, columnspacing=1.6, handletextpad=.5)
    save(fig, "kms_scaled.png")


def fixed_y(records):
    fits = {}
    for op, b, window, label, regime, sizes, fit in records:
        if regime != "y":
            continue
        y = label.split("=")[1].split("_")[0]
        fits[op, b, window, y, sizes] = fit
    if len(fits) != 23:
        raise ValueError("Unexpected trajectory count")
    fig = plt.figure(figsize=(11.2, 8.85))
    fig.text(.04,.95, r"Dynamical KMS exponents at fixed $y=S/\sqrt{L}$",
             fontsize=15, weight="bold")
    fig.text(.04,.917, "Each line shows one distinct fit and one formal SE. Fits share input rows.",
             fontsize=11, color=GRAY)
    ax = fig.add_axes([.377,.091,.448,.776])
    ax.set_xlim(-1.6,5.75)
    ax.set_ylim(22.7,-.7)
    ax.set_axisbelow(True)
    ax.set_xticks([-1,0,1,2,3,4,5])
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel(r"Exponent $\alpha$ in $|R|=aL^{-\alpha}$", labelpad=6)
    ax.grid(axis="x", color=GRID, linewidth=.6)
    ax.tick_params(length=0, pad=5)
    trans = ax.get_yaxis_transform()
    def cell(x, y, label, **kw):
        ax.text(x,y,label,ha="center",va="center",transform=trans,clip_on=False,
                **kw)
    columns = [-.715,-.594,-.442,-.263,-.115,1.165]
    for x, title in zip(columns, ("Op", "β", "Window", "y", "L min", "α ± SE")):
        cell(x,-1.15,title,weight="bold",fontsize=10.5,color=GRAY)
    for v, label, c in ((.5, "0.5", RUST), (1.5, "1.5", BLUE)):
        ax.axvline(v, color=c, ls=(0,(4,2.5)), lw=1.3)
        ax.text(v,-1.15,label,color=c,ha="center",va="center",fontsize=10.5,weight="bold",
                clip_on=False)
    idx = 0
    for (op,b,w), rows in groupby(fits.items(), key=lambda it: it[0][:3]):
        if idx:
            ax.plot([-.747,1.328], [idx-.5,idx-.5], transform=trans,
                    color=GRID, lw=.85, clip_on=False, zorder=.5)
        color = INK if op == "B" else TEAL
        for j, ((op,b,w,y,sizes), f) in enumerate(rows):
            if not j:
                for x, text in zip(columns[:3], (op.replace("1","₁"), b, w)):
                    cell(x,idx,text,weight="bold",fontsize=10.5,color=color)
            a, se = f["alpha"], f["alpha_se"]
            cell(columns[3],idx,y,fontsize=10.5)
            cell(columns[4],idx,str(sizes[0]),fontsize=10.5)
            cell(columns[5],idx,f"{a:.2f} ± {se:.2f}",fontsize=10.5)
            ax.errorbar(a,idx,xerr=se,fmt="o",ms=5,color=color,capsize=2.6,elinewidth=1.15)
            idx += 1
    save(fig, "kms_fixed_y.png")


if __name__ == "__main__":
    data = json.loads(ED.read_text(encoding="utf-8"))
    fits = audit(data)
    scaled_residual(data)
    fixed_y(fits)

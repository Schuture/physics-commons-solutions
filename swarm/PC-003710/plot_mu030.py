#!/usr/bin/env python3
"""Optional figures for Section 4.2. Requires Matplotlib, in addition to the standard library."""
import os
from statistics import mean
import tempfile

from review_mu030 import HERE, KERNELS, old_runs, published_reference


def draw():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    runs = old_runs()
    ref = published_reference()[0]["P"][0]
    colors = ["#096584", "#bd481d"]
    ink = "#172b3a"
    muted = "#425a69"
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":10.5,
                         "text.color":ink, "axes.labelcolor":muted,
                         "xtick.color":muted, "ytick.color":muted,
                         "axes.spines.top":False,"axes.spines.right":False,
                         "axes.spines.left":False,"axes.edgecolor":"#a8b6bf",
                         "axes.titleweight":"bold","axes.titlepad":10,
                         "axes.titlelocation":"left", "axes.titlesize":12,
                         "xtick.major.size":0,"ytick.major.size":0,
                         "ytick.minor.visible":False})
    fig = plt.figure(figsize=(11.0,6.9),facecolor="white")
    gs = fig.add_gridspec(2,4,left=.081,right=.975,top=.824,bottom=.124,
                          hspace=.66,wspace=.36,height_ratios=(1.03,1))
    fig.text(.05,.932, r"Archived trajectories at $\mu a=0.30$", weight="bold",size=16.5)
    fig.text(.05,.874, r"Unitarity norm $\mathcal{N}_U$ on a log scale (archived sc_codd and sc_poly used fixed auxiliary signs)",color=muted,size=10.5)
    fig.legend([Line2D([],[],color=c,lw=2.8) for c in colors],
               ["Run 1   (120 records)","Run 2   (100 records)"],
               ncol=2,loc="upper right",frameon=False,bbox_to_anchor=(.984,.979),handlelength=1.9)
    def style(ax):
        ax.set_xlim(-.016,2.42)
        ax.set_xticks([0,.6,1.2,1.8,2.4],["0","0.6","1.2","1.8","2.4"])
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#dce4ea",lw=.8)
        ax.tick_params(axis="both",pad=5)
        ax.minorticks_off()
    def times(t):
        return [(i - t["step"][0])*.002 for i in t["step"]]
    for j,key in enumerate(KERNELS):
        ax=fig.add_subplot(gs[0,j])
        ax.set_yscale("log")
        style(ax)
        ax.set_title(key, fontfamily="DejaVu Sans Mono")
        ax.set_ylim(.00029,.034)
        ax.set_yticks([.0003,.001,.003,.01,.03])
        ax.set_yticklabels(["0.0003","0.001","0.003","0.01","0.03"] if j==0 else [""]*5)
        for t, color in zip(runs[key], colors):
            ax.plot(times(t),t["NU"],color=color,lw=1.8)
    fig.text(.05,.435, "sc_poly",fontfamily="DejaVu Sans Mono",weight="bold",size=12)
    fig.text(.139,.435,"Real parts averaged in successive blocks of ten measurements",color=muted,size=11.3)
    for j, (key,title) in enumerate([("P_re","Plaquette"),("LK_P_re",r"Generator residual $\widetilde L_K P$")]):
        ax=fig.add_subplot(gs[1,2*j:2*j+2])
        style(ax)
        ax.set_title(title)
        if j==0:
            ax.set_ylim(.375,.427)
            ax.set_yticks([.38,.39,.40,.41,.42])
            ax.axhline(ref,color="#5c6871",lw=1.1,ls=(0,(4,3)))
            ax.text(2.38,ref-.0015,"Published RW",ha="right",va="top",size=9,color=muted)
        else:
            ax.set_ylim(-.07,.088)
            ax.set_yticks([-.06,-.03,0,.03,.06])
            ax.axhline(0,color="#5c6871",lw=1.1,ls=(0,(4,3)))
        for t,color in zip(runs["sc_poly"], colors):
            def blocks(xs):
                return [mean(xs[i:i+10]) for i in range(0,len(xs),10)]
            values=blocks(t[key])
            low, high = ax.get_ylim()
            if min(values) <= low or max(values) >= high:
                raise ValueError(f"{key} plot range clips a measurement: {min(values)}, {max(values)}")
            ax.plot(blocks(times(t)),values,color=color,lw=1.65,marker="o",ms=4.1)
    fig.text(.53,.048,"Langevin time since the first recorded sample",color=muted,ha="center",size=11)
    fig.savefig(HERE/"history_mu030.png",dpi=170,metadata={"Software":"plot_mu030.py"})
    plt.close(fig)


def draw_corrected(kernel="sc_poly", out_name="history_corrected.png"):
    """Show the initial cut, all measured excursions and the observable histories."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from review_extended import corrected_trace, hmc, complex_column, ratio

    runs = {tag: corrected_trace(tag, kernel) for tag in ("A", "B")}
    ref = hmc()
    colors = ["#096584", "#bd481d"]
    muted = "#425a69"
    shade = "#e6edf1"
    gray = "#5c6871"
    fig = plt.figure(figsize=(11.0, 6.7), facecolor="white")
    gs = fig.add_gridspec(2,2,left=.087,right=.97,top=.805,bottom=.12,
                          hspace=.55,wspace=.21)
    fig.text(.055,.93, rf"Corrected {kernel} runs at $\mu a=0.30$", weight="bold", size=16)
    fig.text(.055,.871, "The top panels show every measurement. The bottom panels show five-point means.",
             color=muted, size=10.7)
    handles = [Line2D([],[],color=c,lw=2.6) for c in colors] + [
        Patch(facecolor=shade), Line2D([],[],color=gray,lw=1.3,ls=(0,(4,3)))]
    fig.legend(handles, ["Start A", "Start B", "Initial cut", "Full RW (90)"], ncol=2,
               loc="upper right", frameon=False,bbox_to_anchor=(.98,.988),handlelength=1.9,
               columnspacing=1.6)
    panels=[("NU",r"Unitarity norm $\mathcal{N}_U$"),
            ("Nkern",r"Maximum drift $N_{\rm kern}$"),
            ("P_re",r"Plaquette $\mathrm{Re}\,P$"),
            ("pbp_re",r"Condensate $\mathrm{Re}\,\bar\psi\psi$")]
    def blocks(xs):
        return [mean(xs[i:i+5]) for i in range(0,len(xs),5)]
    for j,(key,label) in enumerate(panels):
        ax = fig.add_subplot(gs[j//2,j%2])
        ax.set_title(label)
        ax.set_xlim(0,5.23)
        ticks=[0,.4,1.2,2,2.8,3.6,4.4,5.2]
        ax.set_xticks(ticks,[f"{x:g}" for x in ticks])
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#dce4ea",lw=.8)
        ax.tick_params(axis="both",pad=6)
        ax.axvspan(0,.4,color=shade,lw=0,zorder=-1)
        if j>=2:
            value = ratio(complex_column(ref,"phase"),complex_column(ref,key[:-3]),10)[0]
            ax.axhline(value.real,color=gray,ls=(0,(4,3)),lw=1.2)
        for tag,color in zip(("A","B"),colors):
            t = runs[tag]
            times = [i*.002 for i in t["step"]]
            if j<2:
                ax.plot(times,t[key],color=color,lw=1.45)
            else:
                ax.plot(blocks(times),blocks(t[key]),color=color,lw=1.55,marker="o",ms=3.7)
        ax.margins(y=.10)
        if j==0:
            ax.set_ylim(bottom=0)
    fig.text(.53,.038,"Langevin time from the initial HMC configuration",color=muted,
             ha="center",size=11)
    fig.savefig(HERE/out_name, dpi=170, metadata={"Software":"plot_mu030.py"})
    plt.close(fig)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR", str(HERE))) as cache:
        os.environ["MPLCONFIGDIR"] = cache
        draw()
        draw_corrected("sc_poly", "history_corrected.png")
        draw_corrected("sc_codd", "history_corrected_sc_codd.png")

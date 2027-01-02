#!/usr/bin/env python3
"""Build the revised figures and numerical tables from the shipped data."""
import os
from pathlib import Path
import tempfile

for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"
import analyze_ice0 as A

# Keep local font caches in a temporary directory. No external inputs.
_cache = tempfile.TemporaryDirectory(prefix="ice-plot-",dir=Path.cwd())
os.environ["MPLCONFIGDIR"] = _cache.name
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter, MultipleLocator
import numpy as np

OUT = A.HERE/"figures"
INK, MUTED, GRID = "#162c42", "#455d6c", "#dfe5ea"
TEAL, BLUE, OCHRE, PLUM = "#007969","#20549d","#b84714","#734392"
plt.rcParams.update({"font.size":10, "axes.spines.top":False, "axes.spines.right":False,
                     "axes.labelcolor":INK, "axes.edgecolor":"#9fadb8", "text.color":INK,
                     "xtick.color":MUTED, "ytick.color":MUTED, "axes.titlesize":12,
                     "axes.titleweight":"bold", "axes.axisbelow":True, "font.family":"DejaVu Sans",
                     "legend.frameon":False, "figure.facecolor":"white", "axes.facecolor":"white",
                     "axes.titlepad":12, "lines.linewidth":1.8})


def save(fig,name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT/name,dpi=175,metadata={"Software":"PC-002220"})
    plt.close(fig)


def title(fig,text,sub):
    fig.text(.055,.954,text,fontsize=16,weight="bold",va="top")
    fig.text(.055,.899,sub,fontsize=10.2,va="top",color=MUTED)


def seed_figure(summary):
    data = summary["controls"]["by_size"]
    sizes = [12,20,30,40,80]
    x = np.arange(len(sizes))
    fig, axes = plt.subplots(2,2,figsize=(11.5,8.8),sharex=True,sharey="row")
    fig.subplots_adjust(left=.09,right=.965,bottom=.16,top=.79,hspace=.50,wspace=.16)
    title(fig, "Known seed sites recovered in liquid",
          "Three inserts per size and model. Each point pools the tracked target sites. The cubic support is excluded.")
    Q = [("Ic","held","Cubic ice",BLUE,"o","-"),("Ih","held","Hexagonal ice",TEAL,"s","-"),
         ("I0","held","Ice 0",OCHRE,"^","-"),("I0_on_Ic","held","Ice 0 on Ic",PLUM,"D","-")]
    joint = [("I0","held","Ice 0, held",OCHRE,"^","-"),("I0","free","Ice 0, released",OCHRE,"^","--"),
             ("I0_on_Ic","held","Cap, held",PLUM,"D","-"),("I0_on_Ic","free","Cap, released",PLUM,"D","--")]
    top = max(r["phase_recall"] for r in data if r["phase"].startswith("I0"))
    y_joint = max(.1,np.ceil(100*top/5)*.05+.015)
    for j,(model,meta) in enumerate(A.SYSTEMS.items()):
        for k,items in enumerate((Q,joint)):
            ax = axes[k,j]
            for i,(phase,state,lab,col,mark,style) in enumerate(items):
                g = [r for r in data if (r["model"],r["phase"],r["state"])==(model,phase,state)]
                g.sort(key=lambda r:r["n"])
                assert [r["n"] for r in g] == sizes
                y = [r["Q_recall" if k==0 else "phase_recall"] for r in g]
                ax.plot(x+(i-1.5)*.045, y, linestyle=style, marker=mark, markersize=5.7, color=col,
                        markerfacecolor=col if state=="held" else "white", markeredgewidth=1.4, label=lab)
            ax.set_ylim((-.045,1.01) if k==0 else (-.06*y_joint,y_joint))
            ax.set_xticks(x,labels=sizes)
            ax.set_xlim(-.25,4.25)
            ax.grid(axis="y",color=GRID,linewidth=.8)
            ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
            if k==0:
                ax.set_title(f"{model}   ·   {meta['T']} K",loc="left")
                ax.yaxis.set_major_locator(MultipleLocator(.2))
                ax.tick_params(axis="x",labelbottom=True)
            else:
                ax.yaxis.set_major_locator(MultipleLocator(.03))
                ax.set_xlabel("Target seed size (sites)",labelpad=7)
            if j==0:
                ax.set_ylabel("Q₁₂ site recall, held" if k==0 else "Joint site recall (ice 0)",labelpad=9)
    for i,loc in enumerate([.463,.061]):
        handles,labels = axes[i,0].get_legend_handles_labels()
        fig.legend(handles,labels,ncol=4,loc="center",bbox_to_anchor=(.51,loc),fontsize=10,
                   columnspacing=2.7,handlelength=2.8)
    fig.text(.5,.018,"Released measurements follow 0.5 ps of free motion. Horizontal offsets separate overlapping points.",
             color=MUTED,fontsize=9,ha="center")
    save(fig,"fig1_validation_and_liquid_bg.png")


def surface_figure(summary):
    rows=summary["replay"]["by_stage"]
    fig,axes=plt.subplots(1,2,figsize=(12,6.3))
    fig.subplots_adjust(left=.145,right=.97,bottom=.205,top=.751,wspace=.47)
    title(fig,"First-shell concentration relative to the outside region",
          "Each point averages the included trial means at one stage. Fractions show trials used / eligible in the archive.")
    xmax=max(1.6,max(r[k+"_E"]+(r[k+"_design_se"] or 0) for r in rows for k in ("ring","iso5"))+.07)
    has_se = any((r[k+"_design_se"] or 0) > 0 for r in rows for k in ("iso5", "ring"))
    for ax,(model,m) in zip(axes,A.SYSTEMS.items()):
        sub=[r for r in rows if r["model"]==model]
        y=np.arange(len(sub),dtype=float)
        ax.axvline(1,color="#677b87",ls="--",lw=1.4)
        for k,shift,lab,col,mk in [("iso5",-.14,"Mixed five-ring site",TEAL,"o"),
                                   ("ring",.14,"Exact ring signature",OCHRE,"D")]:
            if has_se:
                ax.errorbar([r[k+"_E"] for r in sub],y+shift,
                            xerr=[r[k+"_design_se"] or 0 for r in sub],
                            fmt=mk,ms=5.6,color=col,elinewidth=1.5,capsize=2.4,label=lab)
            else:
                ax.plot([r[k+"_E"] for r in sub],y+shift,
                        ls="none",marker=mk,ms=5.6,color=col,label=lab)
        ax.set_title(f"{model}   ·   {m['T']} K",loc="left")
        ax.set_yticks(y,labels=[f"S{r['stage']}     {r['sampled']} / {r['eligible']}" for r in sub])
        ax.set_xlim(-.045,xmax)
        ax.set_ylim(len(sub)-.52,-.52)
        ax.set_xlabel("Shell / outside",labelpad=7)
        ax.grid(axis="x",color=GRID,linewidth=.75)
        ax.tick_params(axis="y",length=0,pad=10)
    handles, labels = axes[0].get_legend_handles_labels()
    handles += [Line2D([0],[0],color="#677b87",ls="--",lw=1.3)]
    fig.legend(handles,labels+["Equal concentration"],ncol=3,loc="center",bbox_to_anchor=(.50,.823),
               fontsize=10,columnspacing=3)
    if has_se:
        fig.text(.055,.059,"mW covers descendants of early crossings only. ML-mW bars show one standard error from subsampling within a stage.",
                 color=MUTED,fontsize=9.5)
        fig.text(.055,.025,"The bars exclude uncertainty from shared trajectories, finite size and motif classification.",
                 color=MUTED,fontsize=9.5)
    else:
        fig.text(.055,.059,"Complete census of all retained eligible archived trials at every stage (no finite-list subsampling error).",
                 color=MUTED,fontsize=9.5)
        fig.text(.055,.025,"Points do not quantify run-to-run variability, shared trajectories, finite size or motif classification error.",
                 color=MUTED,fontsize=9.5)
    save(fig,"fig2_ffs_and_pathway_contrast.png")


def shooting_figure(summary):
    series=[("comm16_mw","mW, 200 K",12,40),("comm16_mlmw","ML-mW, 206 K",10,34),
            ("comm20_mlmw_s8","ML-mW, S8",16,33)]
    raw=A.read_csv("tables/shooting_starts.csv")
    fig,ax=plt.subplots(figsize=(11.8,6.5))
    fig.subplots_adjust(left=.255,right=.838,top=.765,bottom=.20)
    title(fig,"Upper-boundary hits in short shooting windows",
          "Each dot is one starting configuration. The outlined square pools decided shots. Starts and trials share ancestry.")
    labels,ticks=[],[]
    for k,(name,label,lo,hi) in enumerate(series):
        center=2.6*k
        if k:
            ax.axhline(center-1.3,color=GRID,lw=1)
        for flag,offset,col in [(0,-.49,BLUE),(1,.49,OCHRE)]:
            y=center+offset
            ticks.append(y)
            labels.append(f"{label}  [{lo}, {hi}]     "+("X ≥ 1" if flag else "X = 0"))
            group=[r for r in raw if r["series"]==name and r["in_window"] and int(r["inQ"]>0)==flag]
            fractions=[r["B"]/(r["A"]+r["B"]) for r in group]
            for val,count in sorted(A.Counter(fractions).items()):
                # Stack tied starts without shifting the measured x value.
                shifts=(np.arange(count)-(count-1)/2)*.109
                ax.scatter([val]*count, y+shifts, marker="o",s=12,linewidths=.3,color=col,alpha=.92,zorder=4)
            pooled=summary["archive"]["shooting"][name]["positive" if flag else "zero"]
            ax.scatter(pooled["decided_fraction"], y, marker="s",s=105,
                       facecolor="none",edgecolor=INK,lw=1.5,zorder=5)
            ax.text(1.025,y, f"{pooled['toB']} / {pooled['decided']}",transform=ax.get_yaxis_transform(),
                    va="center",fontsize=10,weight="bold")
    ax.set_xlim(-.020,.67)
    ax.set_ylim(ticks[-1]+.6,ticks[0]-.6)
    ax.set_yticks(ticks,labels=labels)
    ax.tick_params(axis="y",length=0,pad=11)
    ax.set_xlabel("Fraction of decided shots reaching the upper Q₁₂ boundary first",labelpad=10)
    ax.grid(axis="x",color=GRID,lw=.8)
    ax.text(1.025,1.04,"Hits / decided",transform=ax.transAxes,fontsize=9.5,color=MUTED)
    fig.text(.055,.074,"X counts joint labels inside the largest Q₁₂ component. Only starts strictly inside the indicated boundaries are shown.",
             color=MUTED,fontsize=9.5)
    fig.text(.055,.035,"These milestones have no demonstrated equivalence to commitment to ice I.",
             color=MUTED,fontsize=9.5)
    save(fig,"fig3_committor_and_sensitivity.png")


def main():
    data=A.summary()
    seed_figure(data)
    surface_figure(data)
    shooting_figure(data)
    print("Saved derived tables, JSON summary and three figures.")


if __name__=="__main__":
    main()

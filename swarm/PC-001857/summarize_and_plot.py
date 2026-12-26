#!/usr/bin/env python3
"""Plot retained and event-only targets and print exact headline aggregates."""
import argparse
from pathlib import Path
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
from matplotlib.patches import Rectangle

EVENT, MIXED = "y_cycle1_iso", "y_cum3_iso"
FSETS = ("iso_all","no_rad","motif_theta")
FEATURE_NAMES = ["72 geometric inputs", "50 without radial shells", "1 diameter-aware angle score"]
LABELS = ["First event after reversal", "Third event or end of run"]
ORDER = ["KA2D", "KAWCA2D", "PIPL_hi", "PIPL_lo", "HARM2D"]
COLORS = ["#007568", "#dc692c", "#3e5c9a", "#aa427a", "#705941"]
INK = "#192e36"


def heatmaps(ab, out):
    norm = TwoSlopeNorm(vmin=.36,vcenter=.5,vmax=.80)
    cmap = LinearSegmentedColormap.from_list("signed", ["#b44b28","#ffe7cc","#fbfbf7",
                                                          "#93cfc5","#045251"])
    cmap.set_bad("#e2e6e7")
    fig,axes = plt.subplots(2,3,figsize=(13.9,8.3))
    fig.subplots_adjust(left=.101,right=.907,top=.86,bottom=.102,wspace=.46,hspace=.53)
    for r, target in enumerate((EVENT, MIXED)):
        for c, fset in enumerate(FSETS):
            ax = axes[r,c]
            df = ab[(ab.target==target) & (ab.fset==fset)]
            grid = df.pivot(index="src", columns="dst", values="auc").reindex(index=ORDER,columns=ORDER)
            image = ax.imshow(grid, norm=norm, cmap=cmap, aspect="auto")
            ax.set_xticks(range(5), ORDER, fontsize=8.5, rotation=30, ha="right")
            ax.set_yticks(range(5), ORDER, fontsize=9)
            ax.tick_params(length=0,pad=5)
            if r==0:
                ax.set_title(FEATURE_NAMES[c],fontsize=12,fontweight="bold",pad=13)
            if c==0:
                ax.set_ylabel(LABELS[r],fontsize=11,fontweight="bold",labelpad=12)
            for a in range(5):
                for b in range(5):
                    v = grid.iloc[a,b]
                    label = f"{v:.3f}" if np.isfinite(v) else "—"
                    color = "white" if v>.712 or v<.392 else INK
                    ax.text(b,a,label,ha="center",va="center",color=color,fontsize=9)
                    if a==b and np.isfinite(v):
                        ax.add_patch(Rectangle((b-.48,a-.48),.96,.96,lw=1.15,edgecolor=INK,facecolor="none"))
            for spine in ax.spines.values():
                spine.set_visible(False)
    cax=fig.add_axes([.935,.23,.009,.53])
    cb=fig.colorbar(image,cax=cax,ticks=[.4,.5,.6,.7,.8],extend="both")
    cb.ax.tick_params(labelsize=9)
    cb.ax.set_title("AUC",fontsize=10,pad=12)
    fig.text(.045,.963,"How well does the geometry ranking transfer?",fontsize=17,fontweight="bold")
    fig.text(.045,.928,"N = 400   •   Train on a row and test on a column. Boxes mark within-ensemble scores. "
             "A dash means insufficient eligible configurations.",fontsize=10.5)
    fig.savefig(out/"transfer_heatmaps.png",dpi=170,facecolor="white")
    plt.close(fig)


def learning(tc,out):
    fig,axes = plt.subplots(1,2,figsize=(10.5,4.6),sharey=True)
    fig.subplots_adjust(left=.08,right=.98,top=.76,bottom=.25,wspace=.12)
    for ax,t,label in zip(axes,(EVENT,MIXED),LABELS):
        df = tc[tc.target==t]
        ax.axhline(.5,color="#7d898a",lw=1.2,ls="--")
        for dst,color in zip(ORDER,COLORS):
            part=df[df.dst==dst].sort_values("n_train_cfg")
            ax.plot(part.n_train_cfg,part.auc,marker="o",markersize=5,lw=1.8,color=color,label=dst)
        ax.set_xticks(sorted(df.n_train_cfg.unique()))
        ax.grid(axis="y",color="#e0e5e5",lw=.75)
        ax.set_xlabel("Training configurations")
        ax.set_title(label,loc="left",fontsize=12,pad=10)
    axes[0].set_ylabel("Held-out ROC-AUC")
    fig.text(.05,.926,"Training on nested subsets of KA2D",fontsize=15,fontweight="bold")
    fig.text(.05,.865,"72 geometric inputs, one split per ensemble. The dashed line marks chance.",fontsize=10)
    fig.legend(*axes[1].get_legend_handles_labels(),loc="lower center",ncol=5,frameon=False,fontsize=9)
    fig.savefig(out/"train_convergence.png",dpi=170,facecolor="white")
    plt.close(fig)


def first_step_figure(first,summary,out):
    data = first[first.glass.isin(ORDER)].copy()
    ds = data.dsig/np.where(data.glass=="HARM2D",.0004,.004)
    y = np.log10(data.max_return.clip(lower=1.e-20))
    fig,(a,b) = plt.subplots(1,2,figsize=(11,5.30),gridspec_kw={"width_ratios":[1.4,1.]})
    fig.subplots_adjust(left=.085,right=.98,bottom=.24,top=.79,wspace=.32)
    a.axvline(-1,ls="--",color="#819190",lw=1)
    a.axhline(-5,ls="--",color="#819190",lw=1)
    for mask,marker,color,title in [
        (data.old==0,"o","#afbbbf","Old rule did not flag"),
        ((data.old==1)&(data.candidate==0),"o","#d26932","Energy only"),
        ((data.candidate==1)&(data.event==0),"x","#5b4282","Stress drop, returned"),
        (data.event==1,"D","#007568","Accepted")]:
        a.scatter(ds[mask],y[mask],marker=marker,s=24,alpha=.8,c=color,
                  label=f"{title} ({mask.sum()})",linewidths=.9)
    a.set_xscale("symlog",linthresh=1)
    a.set_xticks([-100,-10,-1,0,1,10],["−100","−10","−1","0","1","10"])
    a.set_xlabel("Signed stress change / drop threshold")
    a.set_ylabel(r"$\log_{10}$ maximum residual $D^2_{\min}$")
    a.set_title("A   Each sign and configuration",loc="left",pad=10,fontsize=11,fontweight="bold")
    a.legend(loc="upper left",bbox_to_anchor=(0.,-.21),ncol=2,frameon=False,fontsize=8)
    a.set_ylim(min(-18,y.min()-.7),max(1,y.max()+.6))
    row = summary.set_index("glass").loc[ORDER]
    pos = np.arange(5)
    for k,dy,color,label in [("old_first_any",-.18,"#d26932","Old stress or energy rule"),
                             ("first_any",.18,"#007568","Stress drop and non-return")]:
        bars=b.barh(pos+dy,100*row[k]/row.n_cfg,.31,color=color,label=label)
        b.bar_label(bars,labels=[f"{u}/{v}" for u,v in zip(row[k],row.n_cfg)],padding=3,fontsize=8)
    b.set_yticks(pos,ORDER,fontsize=9)
    b.set_xlim(0,115)
    b.set_xticks([0,25,50,75,100])
    b.invert_yaxis()
    b.set_xlabel("Configurations flagged (%)")
    b.set_title("B   Either sign flagged",loc="left",fontsize=11,fontweight="bold",pad=10)
    b.legend(loc="upper left",bbox_to_anchor=(0,-.21),frameon=False,fontsize=8)
    fig.text(.045,.933,"First increment of the new trajectories",fontsize=16,fontweight="bold")
    fig.text(.045,.869,f"Both rules use the same {row.n_cfg.sum()} samples of 400 particles. "
             "Accepted steps lie above the horizontal line and left of the vertical line.",fontsize=10)
    fig.savefig(out/"first_steps.png",dpi=170,facecolor="white")
    plt.close(fig)



def summaries(parent, out):
    """Expose denominators, including the effect of eligibility after splitting."""
    tables = [pd.read_csv(parent/"n400_meta.csv")]
    if (parent/"n1024_meta.csv").exists():
        tables.append(pd.read_csv(parent/"n1024_meta.csv"))
    fields = ["r1", "u0", "P0", "G_init"]
    stats = []
    for name, tab in pd.concat(tables, ignore_index=True).groupby("glass", sort=False):
        test = tab.split=="test"
        both = (tab.nd_p>0) & (tab.nd_m>0)
        triple = (tab.nd_p>=3) & (tab.nd_m>=3)
        stats.append(dict(glass=name, N=tab.N.iloc[0], n_cfg=len(tab),
                          train=(~test).sum(), test=test.sum(), event_train=(both & ~test).sum(),
                          event_test=(both & test).sum(), third_train=(triple & ~test).sum(),
                          third_test=(triple & test).sum(), **tab[fields].mean().to_dict()))
    frame = pd.DataFrame(stats)
    es = pd.read_csv(parent/"event_summary.csv")
    rows = frame.merge(es, on=["glass","n_cfg"], how="left", validate="one_to_one")
    if not np.array_equal(rows.both, rows.event_train + rows.event_test):
        raise ValueError("inconsistent event denominators")
    rows.to_csv(out/"ensemble_summary.csv", index=False)
    print(frame.to_string(index=False,float_format=lambda v:f"{v:.4f}"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prefix", type=Path, default=Path("n400"))
    p.add_argument("--outdir", type=Path, default=Path("."))
    args = p.parse_args()
    out=args.outdir
    out.mkdir(parents=True,exist_ok=True)
    parent=args.prefix.parent
    plt.rcParams.update({"text.color":INK,"axes.labelcolor":INK,"xtick.color":INK,"ytick.color":INK,
                         "axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#a0afae"})
    summaries(parent, out)
    heatmaps(pd.read_csv(str(args.prefix)+"_ablation.csv"),out)
    learning(pd.read_csv(str(args.prefix)+"_train_conv.csv"),out)
    first_step_figure(pd.read_csv(parent/"first_steps.csv"),pd.read_csv(parent/"event_summary.csv"),out)
    scores=pd.read_csv(parent/"mean_scores.csv", dtype={"size":str})
    main=scores[(scores.model=="logreg") & (scores.scaling=="r1") &
                scores.target.isin((EVENT,MIXED)) & scores.fset.isin(FSETS)]
    print(main.to_string(index=False,float_format=lambda v:f"{v:.4f}"))


if __name__=="__main__":
    main()

#!/usr/bin/env python3
"""Optional figure for the review example. Input is data_summary.json."""
import json
import os
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
# Keep any newly generated Matplotlib font cache temporary.
cache = tempfile.TemporaryDirectory(dir=".")
os.environ.setdefault("MPLCONFIGDIR", cache.name)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
import numpy as np


def render(source, output):
    series = json.loads(source.read_text())["series"]["lam1o3"]
    table = series["fits"]["0.25"]
    n = np.array(series["ns"])
    p, se = np.array([row["P"]["0.25"][1:] for row in series["rows_compact"]]).T
    w, beta, sigma, chi = np.array([[fit[k] for k in ("w","beta","se","chi2")]
                                    for fit in table["mult_free_beta"].values()]).T
    pure, power, log = [table[key] for key in ("power_P","pade_P","log_corrected_P")]

    def predict(t):
        return (pure["C"]*t**(-pure["beta"]),
                1/(power["c1"]+power["c2"]*t**power["beta"]),
                1/(log["c1"]+log["c2"]*np.log(t)**log["k"]))

    ink, gray = "#142D43", "#5A6A78"
    teal, blue, orange = "#00776B","#1C60A4","#B5470C"
    styles = [(gray, (0,(1.5,2.2)), "^"), (blue, "-", "o"), (orange, (0,(5,2)), "s")]
    names = ["Pure power (shifted-log limit)", "Reciprocal power", "Reciprocal log"]
    plt.rcParams.update({
        "font.family":"DejaVu Sans", "font.size":10, "axes.titlesize":12,
        "axes.titleweight":"bold", "axes.labelsize":11,
        "axes.labelcolor":ink, "axes.edgecolor":"#A7B9C6",
        "axes.spines.top":False, "axes.spines.right":False,
        "text.color":ink,"xtick.color":gray,"ytick.color":gray,
        "xtick.labelsize":9.5,"ytick.labelsize":9.5,
        "legend.fontsize":9.5,"legend.frameon":False,"mathtext.fontset":"dejavusans"
    })
    fig, axes = plt.subplots(2,2,figsize=(11.4,7.8))
    fig.subplots_adjust(left=.088,right=.975,bottom=.15,top=.84,wspace=.23,hspace=.54)
    fig.text(.034,.949,"Avalanche extent at one quarter of the box length",
             fontsize=17,weight="bold")
    fig.text(.035,.912,r"Stationary ARW    /    $\lambda=1/3$    /    Seven sizes, $n=101$ to $6401$    /    Fits weighted on the probability scale",
             fontsize=10.5,color=gray)
    a,b,c,d = axes.flat
    for ax in axes.flat:
        ax.grid(axis="y",color="#DFE7EC",linewidth=.7)
        ax.set_axisbelow(True)
        ax.tick_params(axis="both",length=3,pad=5)
    for ax in [a,b]:
        ax.set_xlabel("Fixed correction exponent  $w$",labelpad=7)
        ax.set_xlim(.075,1.025)
        ax.set_xticks(np.arange(1,11)/10)
    for ax in [c,d]:
        ax.set_xscale("log",base=2)
        ax.set_xlim(n[0]/1.18,n[-1]*1.18)
        ax.set_xticks(n,labels=[str(i) for i in n])
        ax.set_xlabel("Box size  $n$",labelpad=6)
    a.set_title("A   Fitted exponent and local error",loc="left",pad=12)
    a.axhline(.25,color=gray,ls=":",lw=1.3)
    a.fill_between(w,beta-sigma,beta+sigma,color="#B5E5D7",label="±1 SE at fixed $w$")
    a.plot(w,beta,marker="o",ms=3.6,lw=1.9,color=teal,label=r"Fitted $\beta$")
    a.set_ylim(.218,.29)
    a.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    a.set_ylabel(r"Power $\beta$")
    a.legend(loc="upper right")
    a.text(.984,.251,"¼",ha="right",va="bottom",color=gray)
    b.set_title("B   Fit quality as the correction changes",loc="left",pad=12)
    b.set_ylim(1.6,3.18)
    b.set_ylabel(r"Weighted sum $\chi_P^2$")
    b.plot(w,chi,marker="o",ms=3.6,lw=1.9,color=teal)
    for k,fit,at in [(1,power,.095),(2,log,.095)]:
        b.axhline(fit["chi2"],color=styles[k][0],ls=styles[k][1],lw=1.4)
        b.text(at,fit["chi2"]+.04,names[k],va="bottom",color=styles[k][0],fontsize=9)
    b.text(.10,1.675,r"$C n^{-\beta}(1+b n^{-w})$",color=teal,fontsize=10)

    c.set_title("C   Measured tail and fitted curves",loc="left",pad=12)
    d.set_title("D   Residuals in standard error units",loc="left",pad=12)
    c.set_ylabel(r"$n^{1/4}\, P_{n,1/4}$")
    d.set_ylabel(r"$(p_i-f(n_i))/s_i$")
    d.set_ylim(-3.2,3.2)
    d.axhline(0,color="#95A7B6",lw=1.)
    x = np.geomspace(n[0],n[-1],400)
    lines = []
    for y,mu,style,label in zip(predict(x),predict(n),styles,names):
        color, ls, marker = style
        line, = c.plot(x, y*x**.25,color=color,ls=ls,lw=2.,label=label)
        lines.append(line)
        d.plot(n,(p-mu)/se,ls=ls,marker=marker,ms=4.2,color=color,lw=1.35)
    obs = c.errorbar(n,p*n**.25,yerr=se*n**.25,fmt="o",capsize=2.6,ms=4.4,
                     color=ink,mfc="white",mew=1.35,lw=1.,zorder=10,label="Data ±1 SE")
    fig.legend(handles=[obs,*lines],loc="lower center",ncol=4,bbox_to_anchor=(.51,.017),
               columnspacing=2.4,handlelength=2.8,fontsize=10)
    fig.savefig(output,dpi=170,facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    data = Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/"data_summary.json"
    out = Path(sys.argv[2]) if len(sys.argv)>2 else ROOT/"sensitivity.png"
    render(data,out)

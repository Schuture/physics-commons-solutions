#!/usr/bin/env python3
"""Draw the figures directly from the published arrays and case summaries."""
import argparse
import os
from pathlib import Path
for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
os.environ.setdefault("MPLCONFIGDIR", str(Path(".tmp/mpl").resolve()))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import LogLocator, NullFormatter
import analyze_spectra as A
from review_spectra import (ARCHIVE as S, DATA, STATIC, ECHO, MOVING, CASES,
                            read_map, band, integrate_angles, completed, DEG, ORDERS)
from print_tables import errors

OUT = Path(__file__).resolve().parent / "figures"
INK, BLUE, RED, GREEN, GRAY, GOLD = "#192e43", "#1f64b4", "#c64132", "#008073", "#65748a", "#bc7210"

plt.rcParams.update({"font.size": 10, "axes.titlesize": 12, "axes.titleweight": "bold",
                     "axes.titlelocation": "left", "axes.titlepad": 10,
                     "axes.edgecolor": "#bcc6d1", "axes.labelcolor": INK,
                     "xtick.color": INK, "ytick.color": INK, "text.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.axisbelow": True, "axes.grid": True,
                     "grid.color": "#dce2ea", "grid.linewidth": .65,
                     "legend.frameon": False, "legend.fontsize": 8.7,
                     "lines.linewidth": 1.9, "lines.markersize": 5,
                     "axes.formatter.use_mathtext": True, "savefig.dpi": 165})


def save(fig, key):
    OUT.mkdir(exist_ok=True, parents=True)
    fig.savefig(OUT / f"{key}.png", bbox_inches="tight", pad_inches=.12, facecolor="white")
    plt.close(fig)
    print("Wrote", key, flush=True)


def fig1():
    with np.load(DATA/"benchmarks_fig.npz") as f:
        d = dict(f)
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.15), layout="constrained")
    ax = axes[0]
    z = d["vac_z"]
    ax.plot(z, d["vac_ex"]/S["bench_vac2"]["meta"]["E0_Vm"], color=BLUE, label="Cylindrical grid")
    ax.plot(z, 1/np.sqrt(1+(z/(np.pi*2.5**2/2))**2), "--", color=RED, label="Paraxial Gaussian")
    ax.set(title="a   Vacuum propagation", xlabel="Distance from focus (µm)", ylabel="Peak field / incident peak")
    ax.legend(loc="lower left")
    ax = axes[1]
    for tag, model, color in [("bench_linA3", "A", BLUE), ("bench_linB", "B", RED)]:
        x = d[tag+"_we"]
        r, t = A.airy_slab_rt(x, 1.e-6, model=model)
        ax.plot(x, d[tag+"_R"], color=color, label=f"Model {model}, R")
        ax.plot(x, d[tag+"_T"], color=color, ls="--", label=f"Model {model}, T")
        for a in (r, t):
            ax.plot(x[::4], np.abs(a[::4])**2, ".", color=INK, ms=3.5)
    ax.plot([], [], ".", color=INK, label="Airy")
    ax.set(title="b   Linear 1 µm slab", xlabel="Photon energy (eV)", ylabel="Spectral power ratio", ylim=(-.03,1.20))
    ax.legend(ncol=3, loc="upper center", columnspacing=.8, handlelength=1.6, fontsize=8)
    ax = axes[2]
    x = np.linspace(.4,6,800)
    for key,col in (("A",BLUE),("B",RED)):
        n = np.sqrt(A.eps_si_model(x, model=key))
        ax.plot(x,n.real,color=col,label=f"Model {key}, n")
        ax.plot(x,n.imag,color=col,ls="--",label=f"Model {key}, k")
    ax.set(title="c   Linear model targets", xlabel="Photon energy (eV)", ylabel="Complex index components")
    ax.legend(loc="upper left")
    save(fig,"fig1_benchmarks")


def fig2():
    fig, axes = plt.subplots(3,2,figsize=(12.5,8.9),sharex=True,sharey=True)
    fig.subplots_adjust(left=.085,right=.86,bottom=.13,top=.87,hspace=.36,wspace=.075)
    samples = [("conv_ref_L5", 5), (CASES[20][0],20), (CASES[50][0],50)]
    for row, (name,L) in enumerate(samples):
        m = read_map(name)
        q, theta = m["q"],m["theta_deg"]
        for col,key in enumerate(["SR_avg","ST_avg"]):
            ax = axes[row,col]
            ax.grid(False)
            a = m[key].T
            # Show the same absolute scale in all panels, including the background.
            im = ax.pcolormesh(q,theta,np.log10(np.maximum(a,1.e-38)),
                               shading="auto", vmin=-36,vmax=-21,cmap="inferno",rasterized=True)
            ax.set(xlim=(.40,11.85),ylim=(0,45),xticks=range(1,12,2),yticks=[0,10,20,30,40])
            label = ("Reflection" if row==0 else "Prompt reflection") if col==0 else (
                       "Transmission" if row==0 else "First transmission")
            ax.set_title(f"{'abcdef'[2*row+col]}   {L} µm   ·   {label}",fontsize=11)
            if col == 0:
                ax.set_ylabel("Polar angle (°)")
            if row == 2:
                ax.set_xlabel(r"Frequency ratio $q=\omega/\omega_0$")
    cb = fig.colorbar(im,cax=fig.add_axes([.885,.182,.016,.66]),ticks=np.arange(-36,-20,3))
    cb.set_label(r"$\log_{10}$ spectral density in J s sr$^{-1}$",labelpad=10)
    fig.text(.085,.957,"Angular spectra on the original grids",fontsize=16,weight="bold")
    fig.text(.085,.925,"Azimuthal means at a 2.5 µm waist. The 5 µm run is static. The 20 and 50 µm runs use stride 4 and no return pass.",fontsize=10)
    fig.text(.085,.031,"Only H1 and H3 are assigned in thick-slab transmission. At 50 µm, H5, H7 and H9 do not stand out from the background.",fontsize=9.5,color=GRAY)
    save(fig,"fig2_angular_spectra")


def fig3():
    fig, axes = plt.subplots(1,3,figsize=(14,4.35),layout="constrained")
    ax=axes[0]
    for h,color in (("3",BLUE),("7",RED)):
        for model, names in (("A",["siA_w5_L0.05","nl_L1_strong","siA_w5_L5.0"]),
                             ("B",["siB_w5_L1.0","siB_w5_L5.0"])):
            for side,fmt in (("T","o-"),("R","s--")) if model=="A" else (("T","^:"),):
                ax.loglog([S[n]["meta"]["L_um"] for n in names],
                          [S[n]["h"+side][h]["U_J"] for n in names],
                          fmt,color=color,label=f"{model} {side} H{h}",markerfacecolor="white" if side=="R" else color)
    ax.set(title="a   Thin slabs, 5 µm waist",xlabel="Thickness (µm)",ylabel="Band integral (J)",xlim=(.038,6.5),ylim=(1e-20,1e-11))
    ax.set_xticks([.05,.1,.5,1,5],["0.05","0.1","0.5","1","5"])
    ax.legend(ncol=2, loc="lower left",columnspacing=1,handlelength=2.1)
    ax=axes[1]
    for name,L,col in (("conv_ref_L5",5,INK),(STATIC,10,GOLD),(CASES[20][0],20,GREEN),(CASES[50][0],50,BLUE)):
        with np.load(DATA/(name+"_axial.npz")) as d:
            z=d["z_um"]
            m=(z>=0)&(z<=L)
            ax.plot(z[m], d["peak_Ex"][m]/1e9, color=col, label=f"{L} µm",lw=1.45)
    ax.set(title="b   On-axis peak field",xlabel="Depth in slab (µm)",ylabel="Sampled peak (GV/m)")
    ax.legend(ncol=2)
    ax=axes[2]
    names=["c1_sr2","conv_ref_L5",STATIC,CASES[20][0],CASES[50][0]]
    for h,col in (("1",INK),("3",BLUE),("5",GOLD),("7",RED)):
        selected=names if int(h)<=3 else names[:3]
        ax.plot([S[n]["meta"]["L_um"] for n in selected],
                [S[n]["hT"][h]["theta_rms_deg"] for n in selected],
                "o-",color=col,label=f"H{h}")
    ax.set(title="c   Transmission, 2.5 µm waist",xlabel="Thickness (µm)",ylabel="Band RMS angle (°)",ylim=(0,21))
    ax.set_xticks([1,5,10,20,35,50])
    ax.legend(ncol=2,loc="lower right")
    ax.text(.5,.39,"H5 and H7 series\nend at 10 µm",transform=ax.transAxes,color=GRAY,fontsize=9)
    save(fig,"fig3_thickness_evolution")


def fig4():
    fig, axes=plt.subplots(1,3,figsize=(14.6,4.4),layout="constrained")
    groups=[("Static, ungated",["c1_ref","scale_naive_L2.0","conv_ref_L5"],INK,"s-"),
            ("Static, stride 4",["scale_ms4_L1.0","scale_ms4_L2.0","scale_ms4_L5.0"],GRAY,"o--"),
            ("Window, stride 4",[CASES[20][0],CASES[50][0]],BLUE,"o-"),
            ("Static, stride 2",[STATIC],GOLD,"s"),
            ("Window, stride 2",[MOVING],GREEN,"D"),
            ("Window + echo, stride 4",[ECHO],RED,"^")]
    for i, (field,label) in enumerate([("wall_s","Solver wall time (s)"),("peak_rss_mb","Peak resident memory (MiB)")]):
        ax=axes[i]
        for group,names,col,fmt in groups:
            ax.semilogx([S[n]["meta"]["L_um"] for n in names],
                        [S[n]["meta"][field] for n in names],fmt,color=col,label=group,lw=1.6,ms=6)
        ax.set_xticks([1,2,5,10,20,50],[1,2,5,10,20,50])
        ax.set(xlabel="Thickness (µm)",ylabel=label)
        if i==0:
            ax.set_title("a   Measured time")
            ax.set_ylim(0,1100)
            ax.legend(loc="upper left",fontsize=8.0,handlelength=2.0,labelspacing=.44)
        else:
            ax.set_title("b   Measured memory")
            ax.set_ylim(90,325)
    tests=[("z, t","c1_sr2","c1_dz5"),("r, t","c1_sr2","c1_dr50"),
           ("t","c1_sr2","c1_dt10"),("stride","c1_sr4","c1_eps1e-3"),("gating","c1_eps1e-3","c1_ref"),
           ("k mesh","c1_sr2","c1_Nk64"),("poles","c1_sr2","c1_M24")]
    ax=axes[2]
    x=np.arange(len(tests))
    for side,marker,col in [("T","o",BLUE),("R","s",RED)]:
        ax.semilogy(x,[np.max(errors(case,ref,side)) for _,case,ref in tests],
                    marker,color=col,label=f"{side}, H1–H7",ms=6)
    ax.set_xticks(x,[name for name,_,_ in tests],rotation=32,ha="right")
    ax.set(title="c   1 µm sensitivity only",ylabel="Largest absolute yield change (%)",ylim=(1.e-4,2.e2))
    ax.legend(loc="lower left")
    save(fig,"fig4_scaling_and_convergence")


def fig5():
    fig, axes = plt.subplots(1,2,figsize=(12.3,4.6))
    fig.subplots_adjust(left=.08,bottom=.20,top=.86,right=.98,wspace=.23)
    ax=axes[0]
    for n,c,l,fmt in [(STATIC,INK,"Static, stride 2","-"),(ECHO,RED,"Window + echo, stride 4","--")]:
        d=read_map(n)
        h=band(d,"T",7)
        ax.plot(d["theta_deg"], h["profile"]*1.e17,fmt,color=c,label=l)
        i=np.argmax(h["profile"])
        ax.scatter([d["theta_deg"][i]],[h["profile"][i]*1e17],s=26,color=c,zorder=4)
    ax.set(xlabel="Polar angle (°)",ylabel=r"H7 band fluence ($10^{-17}$ J/sr)",title="a   10 µm transmission",xlim=(-.7,45),ylim=(0,5.2))
    ax.legend(loc="upper right")
    ax=axes[1]
    m=read_map(CASES[50][0])
    q=m["q"]
    intensity=integrate_angles(m["ST_avg"], m["theta_deg"]*DEG)
    for h in ORDERS:
        ax.axvspan(h-.45,h+.45,fc=BLUE,alpha=.08,linewidth=0)
        for sign in (-1,1):
            ax.axvspan(h+sign*.50,h+sign*.80,fc=GOLD,alpha=.14,linewidth=0)
    ax.semilogy(q,intensity,color=INK,lw=1.5)
    for h in ORDERS:
        b=band(m,"T",h)
        ax.scatter([b["q_in"]],[b["I_in_Js"]],color=BLUE,s=25,zorder=5)
        ax.scatter([b["q_adj"]],[b["I_adj_Js"]],color=GOLD,marker="D",s=18,zorder=5)
    ax.set(xticks=list(ORDERS),xlim=(.18,9.82),ylim=(1.e-36,3.e-23),
           xlabel=r"Frequency ratio $q=\omega/\omega_0$",ylabel=r"Cone-integrated $I(q)$ (J s)",
           title="b   50 µm transmission, stride 4")
    ax.yaxis.set_major_locator(LogLocator(base=10,numticks=8))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.legend(handles=[Line2D([],[],ls="",marker="o",color=BLUE,label="Band maximum"),
                       Line2D([],[],ls="",marker="D",color=GOLD,label="Adjacent maximum")],loc="upper right")
    fig.text(.08,.046,"Dots on the left mark the angular maxima. On the right, blue bands span ±0.45 in q and tan regions span offsets of 0.50–0.80.",fontsize=9,color=GRAY)
    save(fig,"fig5_review_diagnostics")


def fig6():
    fig, axes = plt.subplots(2,2,figsize=(11.8,7.5),sharex=True)
    fig.subplots_adjust(left=.09,right=.98,bottom=.10,top=.855,wspace=.19,hspace=.31)
    labels = ["Posted · stride 4, 10 nm","Stride 2, 10 nm","Stride 4, 20 nm","Stride 2, 20 nm","Stride 4, 40 nm"]
    fmt = [(INK,"-",None),(GREEN,"-.","s"),(RED,":","^"),(BLUE,"--","o"),(GOLD,"--","D")]
    available = completed()
    legend = {}
    for i,(L,names) in enumerate(CASES.items()):
        spectra = {k:read_map(n) for k,n in enumerate(names) if n in S or n in available}
        for j,h in enumerate((1,3)):
            ax = axes[i,j]
            for k,d in spectra.items():
                color,ls,mk = fmt[k]
                label = labels[k]
                a=band(d,"T",h)
                legend[k], = ax.plot(d["theta_deg"],a["profile"]/a["U_J"],color=color,ls=ls,marker=mk,
                        ms=4,markevery=(k,5),markerfacecolor="white",lw=1.9,label=label)
            suffix = "   ·   posted grid only" if len(spectra) == 1 else ""
            if set(spectra) == {0,4}:
                suffix = "   ·   stride 4, 10 and 40 nm"
            ax.set_title(f"{'abcd'[2*i+j]}   {L} µm   ·   H{h}{suffix}",fontsize=11)
            ax.set(xlim=(-.5,45.5),xticks=np.arange(0,46,5),ylim=(0,None))
            if not j:
                ax.set_ylabel(r"$A_h(\theta) / U_h$ (sr$^{-1}$)")
            if i:
                ax.set_xlabel("Polar angle (°)")
    fig.text(.088,.95,"Shape of the transmitted bands",weight="bold",fontsize=16)
    fig.legend(handles=[legend[k] for k in sorted(legend)],ncol=len(legend),loc="upper left",
               bbox_to_anchor=(.08,.934),fontsize=10,handlelength=3.4)
    save(fig,"fig6_thick_profiles")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("figures",nargs="*",type=int,help="figure numbers (by default all)")
    args=p.parse_args()
    for number in args.figures or range(1,7):
        {1:fig1,2:fig2,3:fig3,4:fig4,5:fig5,6:fig6}[number]()

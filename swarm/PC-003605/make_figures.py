"""Plot the physical comparisons and the tests requested in review."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogFormatterMathtext, NullLocator
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
BLUE, GOLD, GREEN, INK, GREY = "#21508F", "#B94D1B", "#007C70", "#182C40", "#5B6977"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
    "font.size": 10, "axes.labelcolor": INK, "text.color": INK,
    "axes.spines.right": False, "axes.spines.top": False,
    "axes.edgecolor": "#B8C4CF", "xtick.color": GREY, "ytick.color": GREY,
    "legend.frameon": False, "legend.fontsize": 9,
    "lines.linewidth": 2., "lines.markersize": 5.,
    "axes.titlepad": 12, "axes.titleweight": "bold", "axes.titlesize": 12.,
    "axes.titlelocation": "left", "axes.labelpad": 5,
    "savefig.dpi": 175, "savefig.facecolor": "white",
})


def load(stem):
    return json.loads((DATA / (stem+".json")).read_text())


def make_panels(title):
    fig, axs = plt.subplots(2, 2, figsize=(12.5, 8.6))
    fig.subplots_adjust(left=.089, bottom=.088, right=.97, top=.868, wspace=.255, hspace=.445)
    fig.text(.055, .943, title, fontsize=17., fontweight="bold", color=INK)
    for ax in axs.ravel():
        ax.grid(axis="y", color="#DFE6EB", linewidth=.75)
        ax.tick_params(length=3)
        ax.set_axisbelow(True)
    return fig, axs.ravel()


def finish(fig, name):
    fig.savefig(HERE / name)
    plt.close(fig)


def loss_axis(ax, high=1e-2, low=1e-4):
    # Show falling loss from left to right in all the loss panels.
    ax.set_xscale("log")
    ax.set_xlim(high*1.35,low/1.35)
    ax.xaxis.set_major_formatter(LogFormatterMathtext())
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlabel(r"Material loss $\chi^{\prime\prime}$ (decreasing)")


def make_fig1():
    s1 = load("suite1_1d")
    stack = load("suite_polish")["1d_catchup_bragg_exact"]
    strip = load("review_strip")
    sweeps = strip["main"]
    L = [r["L"] for r in sweeps]
    fig, (a,b,c,d) = make_panels("Plane-wave absorption    /    Slabs and strips at fixed loss")
    a.set_title("A   Posted slab gaps around the crossing")
    for rec, color, marker in zip(s1["dark_thresholds"], (BLUE,GOLD,GREEN), ("o","s","^")):
        xs = [p["L"]/rec["L_dark"] for p in rec["points"]]
        ys = [p["B_glob"]/p["B_loc"] for p in rec["points"]]
        a.semilogy(xs, ys, marker=marker, color=color, label=rf"$\chi^\prime={rec['chi_re']:g}$")
    a.axvline(1., ls=":", lw=1.1, color=GREY)
    a.set(xticks=[.85,.96,1.,1.04,1.15], ylim=(2.,2.1e4),
          xlabel=r"Slab length $L/L_{\rm dark}$ (64-cell reference)",
          ylabel=r"$B_g/B_{\rm pix}$  (24 cells)")
    a.legend(loc="upper left", title=r"$\chi^{\prime\prime}=10^{-4}$", title_fontsize=9)

    b.set_title("B   Bragg stack absorption at fixed loss")
    b.axhline(1., color=INK, ls="--", lw=1.5, label="One-sided limit")
    b.plot([p["L"] for p in stack], [p["P_best"] for p in stack], "o-", color=BLUE,
           label=r"$\chi=4+10^{-4}i$")
    b.annotate(f"{stack[-2]['P_best']:.4f} at "+r"$L/\lambda=8$",
               xy=(8,stack[-2]["P_best"]), xytext=(6.75,.65), color=BLUE,
               arrowprops=dict(arrowstyle="-",color=BLUE,lw=1.))
    b.set(ylim=(-.045,1.12), xticks=[1,2,3,4,5,6,7,8,9,10], xlabel=r"Allowed length $L/\lambda$",
          ylabel="Absorbed fraction")
    b.legend(loc="center left",bbox_to_anchor=(0.,.69))

    c.set_title("C   Strip sign change depends on filter and grid")
    c.axhline(0.,ls="--",lw=1.2,color=INK)
    c.plot(L,[r["suite5"]["mu_minus"] for r in sweeps],"o-",color=BLUE, label="One layer, Suite 5 filter")
    c.plot(L,[r["strict"]["mu_minus"] for r in sweeps],"s--",color=GOLD,
           label=r"One layer, $\rho\leq 10^{-3} b$")
    fine = [r for r in strip["mesh_checks"] if r["nx"]==2]
    c.plot([r["L"] for r in fine],[r["suite5"]["mu_minus"] for r in fine],marker="D",ls="none",mfc="white",
           mec=GREEN, mew=1.7, label="Two layers, Suite 5 filter")
    c.set(ylim=(-.19,.065),yticks=[-.15,-.10,-.05,0.,.05],ylabel=r"Reactive diagnostic $\mu_-$")
    c.legend(loc="lower right")

    d.set_title("D   Global absorption rises before the sign change")
    d.semilogy(L,[r["B_rp"] for r in sweeps],ls="--",color=GOLD,label=r"Real power only, $B_{\rm rp}$")
    d.semilogy(L,[r["B_glob"] for r in sweeps],"o-",color=BLUE,label=r"Both global balances, $B_g$")
    d.semilogy(L,[r["P_unif"] for r in sweeps],"^:",color=GREEN,label="Uniform strip")
    d.set(ylim=(1.3e-5,2.),ylabel=r"Absorption cross section divided by $L$")
    d.legend(loc="lower right",bbox_to_anchor=(1.,.185))
    for ax in (c,d):
        ax.set(xlim=(1.1,10.35), xticks=[1.5,3,4,5,6,7,8,9,10],
               xlabel=r"Broadside length $L/\lambda$   ($t=0.08\lambda$, $\chi=4+10^{-4}i$)")
    finish(fig,"fig1_dark_mode_and_asymptotics.png")


def make_fig2():
    model = load("review_spectral")["dielectric"][-3:]
    square = load("review_square")["realspace"]
    checked = [r for r in load("review_te_lifts")["rows"] if r["nx"]==6]
    split = load("review_splitter")["loss_sweep"]
    sphere = load("suite4_3d_sphere")["rows"]
    fig, (a,b,c,d) = make_panels("Dipoles and angular channels    /    What the comparisons measure")

    a.set_title("A   Ratio growth as loss decreases")
    loss_axis(a)
    for series, key, color, label, marker in (
        (model,"ratio",BLUE,r"Decoupled $k_\parallel=10k_0$ model","o"),
        (checked,"ratio_low",GOLD,r"Checked TE square, $6\times6$ pixels","s")):
        y = [p[key]/series[0][key] for p in series]
        a.semilogy([p["chi_im"] for p in series], y, color=color,marker=marker,label=label)
        a.annotate(f"{y[-1]:,.1f}"+r"$\times$" if y[-1]<1000 else r"$\approx 10^4\times$",
                   xy=(series[-1]["chi_im"],y[-1]), xytext=(-8,6),
                   textcoords="offset points",color=color,ha="right",va="bottom")
    a.set(ylim=(.45,6e4),ylabel=r"Ratio relative to its value at $\chi^{\prime\prime}=10^{-2}$")
    a.legend(loc="upper left")

    b.set_title(r"B   TE square pixel bounds, $6\times6$ grid")
    loss_axis(b)
    for key, color, style, label in (("B_warm",BLUE,"o--","Original solver, global start"),
                                      ("B_cold",GREEN,"^:","Original solver, default start")):
        b.plot([p["chi_im"] for p in square],[p[key] for p in square],style,color=color,label=label)
    b.plot([p["chi_im"] for p in checked],[p["pixel"]["dual"] for p in checked],
           "s-",color=GOLD,label="Checked against lifted primal")
    b.set(ylim=(6.,81.),ylabel="Total Purcell factor, pixel dual")
    b.legend(loc="upper left",title=r"$L=0.8\lambda$, $d=0.03\lambda$",title_fontsize=9)

    c.set_title("C   Disk splitter, 12 radial shells")
    loss_axis(c)
    for mt,color,marker in [(4,BLUE,"o"),(3,GOLD,"^"),(2,GREEN,"s")]:
        rows = [r for r in split if r["M_t"]==mt]
        c.semilogy([r["chi_im"] for r in rows],[r["es_over_eg"] for r in rows],marker=marker,
                   color=color,label=rf"$M_t={mt}$",mfc="white" if mt==2 else color,mew=1.25)
    case = next(r for r in split if r["M_t"]==4 and r["chi_im"]==1.e-3)
    c.annotate(f"{case['es_over_eg']:.2f}"+r"$\times$", xy=(case["chi_im"],case["es_over_eg"]),
               xytext=(20,-18),textcoords="offset points",color=BLUE,
               arrowprops=dict(arrowstyle="-",lw=1.,color=BLUE))
    c.set(ylim=(.45,1.3e5),ylabel=r"Squared-error bounds $E_{\rm sh}/E_g$")
    c.legend(loc="upper left",ncol=1,title=r"$R=0.25\lambda$",title_fontsize=9)
    c.text(.53,.132,r"$M_t=2,3$ near 1",transform=c.transAxes,ha="center",color=GREY)

    d.set_title("D   3D sphere, propagating channels only")
    rows = [r for r in sphere if r["mat"]=="lossy_diel"]
    d.axhline(1.,ls=":",color=GREY,lw=1.25,label="Geometric reference")
    d.semilogx([r["R"] for r in rows],[r["B_rp_Qabs"] for r in rows],"o-",color=BLUE,label="Channel benchmark")
    d.semilogx([r["R"] for r in rows],[r["Mie_Qabs"] for r in rows],"s--",color=GOLD,label="Uniform sphere (Mie)")
    d.set(xlabel=r"Radius $R/\lambda$",ylabel=r"Absorption cross section divided by $\pi R^2$")
    d.set_xticks([.05,.1,.25,.5,1,2,4],labels=["0.05","0.1","0.25","0.5","1","2","4"])
    d.xaxis.set_minor_locator(NullLocator())
    d.legend(loc="upper right", title=r"$\chi=4+i$",title_fontsize=9)
    finish(fig,"fig2_te_splitter_and_3d.png")


if __name__=="__main__":
    make_fig1()
    make_fig2()

"""Optional figure from already computed, dose-matched samples (Matplotlib)."""
import os
import tempfile
from pathlib import Path
from measure import DATA, read

def draw():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import LogFormatterMathtext, NullLocator
    ratios = read(DATA/"phase_ratios.csv")
    densities = read(DATA/"phase.csv")
    fig, (a,b) = plt.subplots(1,2,figsize=(11,4.3))
    fig.subplots_adjust(left=.084,right=.981,bottom=.18,top=.75,wspace=.29)
    a.set_title("Inclusive clustered-vacancy ratio (bare ≥ 2, He–V ≥ 1)",fontsize=10.5,loc="left",pad=11)
    b.set_title("He₁V₁ concentration (m⁻³)",fontsize=11,loc="left",pad=11)
    a.axhline(1,ls="--",lw=1,color="#475569")
    a.set_ylim(1e-6,1.2e3)
    a.set_yticks([])
    b.set_ylim(1.e6,5.e16)
    for ax in (a,b):
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(LogFormatterMathtext())
        ax.yaxis.set_minor_locator(NullLocator())
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xlabel("Time since pulse 200 ended (s)",labelpad=6)
        ax.spines[["top","right"]].set_visible(False)
        ax.spines[["left","bottom"]].set_color("#bac1cd")
        ax.tick_params(which="both",length=0,pad=5,labelsize=9)
        ax.grid(which="major",axis="both",lw=.6,color="#dbe3ea")
        ax.set_axisbelow(True)
    a.set_xticks([1e-4,1e-3,1e-2,.1,1])
    a.set_yticks([1.e-6,1.e-4,1.e-2,1.,100])
    b.set_xticks([10.**j for j in range(-7,1)])
    b.set_yticks([10.**j for j in range(6,17,2)])
    styles=[("noHe","No He","#595f69","s"), ("xol","0.873 eV","#b44913","^"),
            ("dft","2.30 eV","#036e91","o")]
    for kind,label,color,marker in styles:
        for plot,rows,key,min_delay in [(a,ratios,"sw_pc",1.e-4),(b,densities,"N_He1V1",1.e-7)]:
            if plot is b and kind=="noHe":
                continue
            data = sorted((float(r["delay_s"]),float(r[key])) for r in rows
                          if r["tag"].startswith(kind+"_") and float(r["delay_s"])>=min_delay)
            assert len(data)==(6 if plot is a else 9)
            plot.plot(*zip(*data),color=color,label=label,lw=1.55,
                      marker=marker,markersize=5.7,markeredgecolor="white",markeredgewidth=.45)
    fig.text(.084,.917,"Fe–9Cr model    /    573 K    /    1 Hz",fontsize=13,fontweight="bold",color="#172b38")
    fig.legend(*a.get_legend_handles_labels(),loc="upper right",bbox_to_anchor=(.987,.974),
               ncol=3,frameon=False,handlelength=2,columnspacing=1.25)
    fig.savefig(DATA/"phase.png",dpi=175)
    plt.close(fig)

if __name__=="__main__":
    with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as cache:
        os.environ["MPLCONFIGDIR"]=cache
        os.environ["XDG_CACHE_HOME"]=cache
        os.environ["OPENBLAS_NUM_THREADS"]="1"
        draw()

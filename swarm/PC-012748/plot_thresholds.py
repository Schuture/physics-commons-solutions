"""Optional threshold figure from saved 573 K, 1 Hz, 200 s states (Matplotlib)."""
import os
import tempfile
from pathlib import Path
from measure import DATA, read


def draw():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import LogFormatterMathtext, NullLocator

    rows = [r for r in read(DATA / "thresholds.csv") if float(r["time_s"]) == 200.0]
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.4, 4.55))
    fig.subplots_adjust(left=0.078, right=0.985, bottom=0.165, top=0.74, wspace=0.27)

    a.set_title("Pulsed / continuous vacancy inventory", fontsize=11, loc="left", pad=11)
    b.set_title("Clustered-vacancy inventory (m⁻³)", fontsize=11, loc="left", pad=11)
    a.axhline(1.0, ls="--", lw=1.0, color="#475569", zorder=1)
    a.set_ylim(2e-6, 1.2e7)
    b.set_ylim(2e0, 6e16)

    for ax in (a, b):
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(LogFormatterMathtext())
        ax.yaxis.set_minor_locator(NullLocator())
        ax.set_xlim(0.6, 12.4)
        ax.set_xticks(range(1, 13))
        ax.set_xlabel("Minimum vacancy count $m_{\\min}$", fontsize=9.5, labelpad=6)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#bac1cd")
        ax.tick_params(which="both", length=0, pad=5, labelsize=9)
        ax.grid(which="major", axis="both", lw=0.6, color="#dbe3ea")
        ax.set_axisbelow(True)

    a.set_yticks([1e-6, 1e-4, 1e-2, 1e0, 1e2, 1e4, 1e6])
    b.set_yticks([1e0, 1e3, 1e6, 1e9, 1e12, 1e15])

    styles = [
        ("noHe", "No He", "#595f69", "s"),
        ("xol", "0.873 eV", "#b44913", "^"),
        ("dft", "2.30 eV", "#036e91", "o"),
    ]
    for kind, label, color, marker in styles:
        sub = sorted((int(r["cutoff"]), float(r["R_S"]), float(r["M_tot_p"]), float(r["M_tot_c"]))
                     for r in rows if r["kind"] == kind)
        ms, rs, mp, mc = zip(*sub)
        a.plot(ms, rs, color=color, label=label, lw=1.6, marker=marker, markersize=5.6,
               markeredgecolor="white", markeredgewidth=0.45, zorder=3)
        b.plot(ms, mp, color=color, lw=1.6, ls="-", marker=marker, markersize=5.5,
               markeredgecolor="white", markeredgewidth=0.45, zorder=3)
        b.plot(ms, mc, color=color, lw=1.25, ls="--", marker=marker, markersize=4.8,
               markerfacecolor="white", markeredgecolor=color, markeredgewidth=1.0, zorder=2)

    a.annotate("2.30 eV: 0.918\n(no reversal)", xy=(3, 0.9178), xytext=(1.1, 180),
               fontsize=8.2, color="#036e91", ha="left",
               arrowprops=dict(arrowstyle="->", color="#036e91", lw=0.95, shrinkA=2, shrinkB=5))
    a.annotate("No He: 1.505\n(no suppression)", xy=(4, 1.505), xytext=(4.8, 0.015),
               fontsize=8.2, color="#475569", ha="left",
               arrowprops=dict(arrowstyle="->", color="#475569", lw=0.95, shrinkA=2, shrinkB=5))
    a.annotate("No He > 2.30 eV\n($m_{\\min}\\geq 7$)", xy=(7, 13416), xytext=(4.9, 6.5e5),
               fontsize=8.1, color="#334155", ha="center",
               arrowprops=dict(arrowstyle="->", color="#595f69", lw=0.95, shrinkA=2, shrinkB=5))

    b.text(11.9, 2.5e15, "Solid: pulsed\nDashed: steady", fontsize=8.3, color="#334155",
           ha="right", va="top", bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cbd5e1", lw=0.7))

    fig.text(0.078, 0.915, "Fe–9Cr model    /    573 K    /    1 Hz    /    200 s (end of cycle)",
             fontsize=12.5, fontweight="bold", color="#172b38")
    fig.legend(*a.get_legend_handles_labels(), loc="upper right", bbox_to_anchor=(0.988, 0.972),
               ncol=3, frameon=False, handlelength=2.0, columnspacing=1.25)
    fig.savefig(DATA / "thresholds.png", dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as cache:
        os.environ["MPLCONFIGDIR"] = cache
        os.environ["XDG_CACHE_HOME"] = cache
        os.environ["OPENBLAS_NUM_THREADS"] = "1"
        draw()

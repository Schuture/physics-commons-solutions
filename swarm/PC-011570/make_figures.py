"""Rebuild the three paper figures from the shipped numerical records."""
from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

BASE = Path(__file__).resolve().parent
DATA, FIG = BASE / "data", BASE / "figures"
INK = "#15283F"
BLUE = "#1067AF"
TEAL = "#00836F"
RUST = "#C54A12"
VIOLET = "#7450A1"
SLATE = "#536373"
GRID = "#DBE4EB"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10,
    "text.color": INK, "axes.labelcolor": INK, "axes.titlecolor": INK,
    "axes.titleweight": "bold", "axes.titlesize": 11.5, "axes.titlepad": 11,
    "axes.spines.right": False, "axes.spines.top": False,
    "axes.edgecolor": "#A5B5C2", "axes.linewidth": .8,
    "xtick.color": SLATE, "ytick.color": SLATE, "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5, "xtick.major.size": 3.5, "ytick.major.size": 0,
    "ytick.major.pad": 6, "axes.labelsize": 10.5, "axes.labelpad": 6,
    "lines.linewidth": 2.05, "lines.markersize": 5,
    "legend.fontsize": 9, "legend.frameon": False, "legend.handlelength": 2.3,
    "savefig.facecolor": "white", "savefig.dpi": 165,
})


def read(name):
    return json.loads((DATA / name).read_text())


def panels(title, subtitle, width=11.2, height=8):
    fig, aa = plt.subplots(2, 2, figsize=(width, height))
    fig.subplots_adjust(left=.09, right=.977, bottom=.095, top=.823, hspace=.54, wspace=.26)
    fig.text(.043, .951, title, fontsize=16, weight="bold", va="center")
    fig.text(.043, .906, subtitle, fontsize=10.5, va="center", color=SLATE)
    for ax in aa.ravel():
        ax.grid(axis="y", color=GRID, lw=.85)
        ax.set_axisbelow(True)
    return fig, aa


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / name, metadata={"Title": name.split(".")[0]})
    plt.close(fig)


def synthetic():
    sb = read("synthetic_benchmark.json")
    checks = read("review_checks.json")
    fig, axes = panels("How the cutoff changes the spring-network estimate",
                       "The first two panels use the same 1,024-node triangular network. "
                       "Each point in the last two panels is one unplanted sample.")
    ax, bx, cx, dx = axes.ravel()
    mc = sb["main_curves"]
    g = np.array(mc["grid"])
    ax.set_title(r"A    Planted spectrum at $\gamma_h=1$", loc="left")
    ax.plot(g, mc["D_true"], color=INK, lw=2.5, label="Planted target")
    ax.plot(g, mc["D_Q_A_d_15"], "--", color=TEAL, label=r"Raw, $\kappa=1.5$")
    ax.plot(g, mc["D_Q_A_d_2"], color=BLUE, label=r"Raw, $\kappa=2$")
    ax.plot(g, mc["D_Q_pr_010"], ":", color=RUST, lw=2.35, label="PR < 0.10")
    ax.set(xlim=(.20, 1.25), ylim=(-.001, .034), xlabel=r"Frequency $\omega$",
           ylabel=r"Weight density $D_Q$ per node")
    ax.set_yticks([0, .01, .02, .03])
    ax.legend(loc="upper left", ncol=2, columnspacing=1.1, borderaxespad=.2)

    bx.set_title(r"B    Signed window error at $\sigma_k=0.35$", loc="left")
    sweep = sorted((x for x in sb["cases"] if x["label"].startswith("2D_L32_sk035_g")),
                   key=lambda c: c["gamma_h"])
    xs = [c["gamma_h"] for c in sweep]
    bx.axhline(0, color=INK, lw=.9)
    for k, col, marker, ls, size, label in (
        ("A_d_15", TEAL, "o", "--", 9, r"Raw, $\kappa=1.5$"),
        ("A_d_2", BLUE, "s", "-", 4.7, r"Raw, $\kappa=2$")):
        ys = [c["methods"][k]["rel_int_err"] * 100 for c in sweep]
        bx.plot(xs, ys, marker=marker, color=col, ls=ls, ms=size,
                mec=col, mew=1.6, mfc="white" if marker == "o" else col, label=label)
    bx.set(xlim=(-.055, 1.055), ylim=(-50, 3), xlabel=r"Coupling $\gamma_h$",
           ylabel="Error relative to planted target")
    bx.set_xticks(xs, ["0", "0.25", "0.60", "1"])
    bx.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
    bx.legend(loc="upper left", bbox_to_anchor=(0, .91), borderaxespad=.35)

    cx.set_title("C    Directions selected without a plant", loc="left")
    dx.set_title("D    Window weight without a plant", loc="left")
    for axis, var, ylabel, top in (
        (cx, "rank", "Rank out of 510 directions", 123),
        (dx, "integral_d", r"Integrated $D_Q$ per node", .182)):
        for k, offset, col, marker in (("1.5", -.23, TEAL, "o"), ("2.0", 0, BLUE, "s"), ("3.0", .23, VIOLET, "^")):
            for j, s in enumerate((.35, .50, .70)):
                vals = [c["cuts"][k][var] for c in checks["hosts"] if c["sigma_k"] == s]
                xpos = j + offset + np.linspace(-.075, .075, len(vals))
                axis.scatter(xpos, vals, s=25, color=col, marker=marker, linewidth=.4,
                             edgecolors="white", label=rf"$\kappa={float(k):g}$" if j == 0 else None, zorder=3)
        axis.set_xticks([0, 1, 2], ["0.35", "0.50", "0.70"])
        axis.set(xlim=(-.5, 2.5), ylim=(-.05*top, top), ylabel=ylabel,
                 xlabel=r"Stiffness disorder $\sigma_k$   (2D, $N=256$)")
        axis.legend(loc="upper left", borderaxespad=.6, markerscale=1.25, handlelength=1.1)
    dx.set_yticks([0, .04, .08, .12, .16])
    save(fig, "fig1_synthetic_ground_truth.png")


def dispersion():
    fig, axes = panels("Transverse phase velocities in model glasses",
                       "The current-peak fits use only resolved shells. "
                       "The imposed-wave estimate weights low frequencies through inverse moments.")
    specs = ((2, 1000, "0.70"), (2, 4000, "0.70"), (2, 1000, "0.40"), (3, 1000, "0.70"))
    for letter, ax, (d, n, t) in zip("ABCD", axes.ravel(), specs):
        data = read(f"glass_{d}d_N{n}_Tp{t}.json")
        f = data["disp"]
        q, wi = (np.asarray(f[k], dtype=float) for k in ("q", "w_s_iw"))
        qs, ws = (np.asarray(f[k], dtype=float) for k in ("q_sq", "w_s_sq"))
        fit = f["fit_s_odd"]
        c, b = fit["params"]
        ok = (qs <= fit["q_max"] + 1.e-8) & np.isfinite(ws)
        use = q <= 1.5
        ax.plot(q[use], wi[use]/q[use], "s-", color=RUST, lw=1.25, ms=4,
                label="Imposed wave")
        ax.plot(qs[ok], ws[ok]/qs[ok], "o", color=BLUE, ms=5, markeredgecolor="white",
                markeredgewidth=.4, zorder=4, label="Current peak")
        line = np.linspace(qs[ok].min(), qs[ok].max(), 150)
        ax.plot(line, c+b*line**2, color=BLUE, lw=1.9, label=r"Fit $c_s+b_s q^2$")
        ax.axhline(data["elastic"]["cs_el_mean"], color=INK, ls="--", lw=1.5,
                   label="Elastic estimate")
        ax.set_title(rf"{letter}    {d}D,  $N={n}$,  $T_p={t}$", loc="left")
        ax.set(xlabel=r"Wavenumber $q$", ylabel=r"Phase velocity $\omega_s(q)/q$",
               xlim=(0, max(q[use].max(), qs[ok].max())*1.05))
        ax.set_ylim(bottom=0)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.51, .89),
               ncol=4, fontsize=10)
    fig.subplots_adjust(top=.775, hspace=.53)
    save(fig, "fig2_dispersion_iw_vs_sq.png")


def glasses():
    fig, axes = panels("Frequency-resolved glass weights and method correlations",
                       r"Archived PIPL ensembles at $T_p=0.70$ and $N=1000$. "
                       "The acoustic curve is a separate estimate. The shaded band spans two cutoffs.",
                       height=8.5)
    for c, d in enumerate((2, 3)):
        ax, bx = axes[:, c]
        data = read(f"glass_{d}d_N1000_Tp0.70.json")
        s = data["spectra"]
        g = np.asarray(s["grid"])
        ax.set_title(f"{'AB'[c]}    {d}D spectrum, {data['n_cfg']} samples", loc="left")
        ax.plot(g, s["D_tot"], color=INK, label=r"Total $D$")
        ax.plot(g, s["D_ph_nl_odd"], "--", color=TEAL, label="Acoustic fit")
        ax.fill_between(g, s["D_Q_A_d_2"], s["D_Q_A_d_8"], color=BLUE, alpha=.12, lw=0)
        ax.plot(g, s["D_Q_A_d_2"], color=BLUE, label=r"Raw, $\kappa=2$")
        ax.plot(g, s["D_Q_A_d_8"], "-.", color=VIOLET, lw=1.9, label=r"Raw, $\kappa=8$")
        ax.plot(g, s["D_Q_pr_010"], ":", color=RUST, lw=2.5, label="PR < 0.10")
        ax.set(xlim=(g[0], g[-1]), ylim=(-.025*max(s["D_tot"]), 1.08*max(s["D_tot"])),
               xlabel=r"Frequency $\omega$", ylabel="Density per particle")
        sc = data["slice_corr"]
        xs = np.arange(len(sc))
        labels = [name.replace("-", "–") for name in sc]
        bx.set_title(f"{'CD'[c]}    {d}D correlations by frequency bin", loc="left")
        for key, name, color, style in (("A_d_2_vs_cr", r"Raw CR norm squared", TEAL, "o-"),
                                         ("A_d_2_vs_sq_ad", "Adaptive SQ", BLUE, "s--"),
                                         ("A_d_2_vs_negPR", "Negative PR", RUST, "^:")):
            ys = [bin_data.get(key, np.nan) for bin_data in sc.values()]
            bx.plot(xs, ys, style, color=color, ms=6.5, lw=1.8, label=name)
        bx.set_xticks(xs, labels, fontsize=8.6)
        bx.set(xlim=(-.36, len(sc)-.64), ylim=(0, 1.07), xlabel=r"Frequency bin",
               ylabel=r"Pearson $r$ with raw $\kappa=2$")
        if d == 3:
            bx.text(0, .13, "SQ missing", ha="center", color=BLUE, fontsize=8.5)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=5, fontsize=9.5,
               bbox_to_anchor=(.52, .889))
    handles, labels = axes[1, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=9.5,
               bbox_to_anchor=(.52, .005))
    fig.subplots_adjust(top=.785, bottom=.135, hspace=.54)
    save(fig, "fig3_real_glass_decomposition.png")


if __name__ == "__main__":
    synthetic()
    dispersion()
    glasses()
    print("Rebuilt three figures in figures/")

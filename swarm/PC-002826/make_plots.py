#!/usr/bin/env python3
"""Figures for PC-002826 using only the regenerated numerical results."""
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FuncFormatter, LogFormatterMathtext, NullLocator

HERE = Path(__file__).resolve().parent
RES = HERE/"results"
FIG = HERE/"figures"
INK, GRAY = "#172d42", "#506174"
BLUE, ORANGE, RED, GREEN, PURPLE = "#096b9d", "#be590c", "#a92f53", "#00806e", "#73509d"
COLORS = dict(sun=BLUE, hb=RED, sn=PURPLE)

plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 10.5, "axes.titlesize": 11.5,
    "legend.fontsize": 9.5, "legend.frameon": False, "xtick.labelsize": 9,
    "ytick.labelsize": 9, "savefig.dpi": 185, "figure.facecolor": "white",
    "axes.spines.top": False, "axes.spines.right": False, "text.color": INK,
    "axes.edgecolor": "#91a5b3", "axes.labelcolor": INK, "xtick.color": INK,
    "ytick.color": INK, "axes.titlecolor": INK, "axes.linewidth": .75,
    "axes.titlepad": 8, "axes.grid": True, "axes.axisbelow": True,
    "grid.color": "#e1e9ee", "grid.linewidth": .7,
    "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42, "ps.fonttype": 42
})


def save(fig, name):
    fig.savefig(FIG/(name+".png"), bbox_inches="tight", pad_inches=.14)
    fig.savefig(FIG/(name+".pdf"), bbox_inches="tight", pad_inches=.14,
                metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)
    print("Updated", name)


def axis_log(ax, lo, hi, step=1):
    ax.set_xscale("log")
    ax.set_xlim(10.**lo, 10.**hi)
    ax.xaxis.set_major_locator(FixedLocator(10.**np.arange(lo, hi+1, step)))
    ax.xaxis.set_major_formatter(LogFormatterMathtext())
    ax.xaxis.set_minor_locator(NullLocator())


def header(fig, heading, caption):
    fig.text(.085, .978, heading, va="top", fontsize=16, weight="bold")
    fig.text(.085, .933, caption, fontsize=10.5, va="top", color=GRAY)


def chameleon_landscape(cham):
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 7.3))
    fig.subplots_adjust(left=.09, right=.98, bottom=.12, top=.79, hspace=.52, wspace=.23)
    header(fig, "Chameleon photon scales across matter couplings",
           "Cooling edges assume transparency. The CAST curve gives a sensitivity estimate only.")
    panels = [("2.4meV", "0.5", "1/2", 7), ("2.4meV", "2.0", "2", 9),
              ("2.4meV", "4.0", "4", 10), ("1ueV", "4.0", "4", 5)]
    lines = [
        ("Mg_hb_GeV", RED, "-", "HB calibration", "o"),
        ("Mg_cast_GeV", ORANGE, "--", "CAST proxy", "s"),
        ("Mg_sol_GeV", BLUE, "-", "Solar P + B", "D"),
        ("Mg_primakoff_only_GeV", GREEN, ":", "Solar Primakoff only", None),
    ]
    for ax, (tag, key, n, last) in zip(axes.flat, panels):
        curve = cham["curves"][tag][key]
        beta = np.array(curve["beta_m"])
        unit = r"2.4\,\mathrm{meV}" if tag == "2.4meV" else r"1\,\mu\mathrm{eV}"
        ax.set_title(rf"$n={n}$     $\Lambda={unit}$", loc="left", weight="bold")
        axis_log(ax, 0, last, 1 if last < 8 else 2)
        ax.set_yscale("log")
        ax.set_ylim(.085, 27.)
        ax.set_yticks([.1, .2, .5, 1., 2., 5., 10., 20.])
        ax.yaxis.set_major_formatter(FuncFormatter(lambda t, _: f"{t:g}"))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.set_ylabel(r"$M_\gamma$  [$10^9$ GeV]")
        ax.set_xlabel(r"Matter coupling  $\beta_m$")
        p_only = np.asarray(curve["Mg_primakoff_only_GeV"], float)
        both = np.asarray(curve["Mg_sol_GeV"], float)
        sensitive = both > 1.1*p_only
        for k, color, ls, label, marker in lines:
            y = np.asarray(curve[k], dtype=float) / 1.e9
            if k in ("Mg_cast_GeV", "Mg_sol_GeV"):
                ax.plot(beta[sensitive], y[sensitive], marker="^", linewidth=0,
                        mfc="none", mec=color, mew=1.35, ms=6 if k == "Mg_cast_GeV" else 9, zorder=6)
                y = np.where(sensitive, np.nan, y)
            ax.plot(beta, y, color=color, label=label, marker=marker, lw=1.75,
                    markersize=3, linestyle=ls)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper left", ncol=4, bbox_to_anchor=(.078, .902),
               columnspacing=2.8, handlelength=3.)
    fig.text(.09, .016, "Open triangles mark field-sensitive samples (solar edge >10% above Primakoff only). "
             "They are diagnostics.", fontsize=9.2, color=GRAY)
    save(fig, "chameleon_Mgamma_vs_betam")


def symmetron_landscape(sym):
    fig, axes = plt.subplots(2, 2, figsize=(11.1, 8.4))
    fig.subplots_adjust(left=.095, right=.975, bottom=.162, top=.81, hspace=.42, wspace=.23)
    header(fig, "Symmetron production and escape",
           "Upper panels show isolated linear levels. Lower panels require excess pair cooling and "
           r"$\tau_N+\tau_\gamma<1$.")
    specs = [
        ("log10_bg_tach", GRAY, ":", "Magnetic shell"),
        ("log10_bg_full", BLUE, "-", "Full Sun"),
        ("log10_bg_hb", RED, "-", "HB"),
        ("log10_bg_cast", ORANGE, "--", "CAST proxy"),
    ]
    for j, (name, mu, left, right, floor) in enumerate([
        ("1meV", r"1\,\mathrm{meV}", 22, 31, 38.), ("1eV", r"1\,\mathrm{eV}", 25, 35, 35.)]):
        linear, pairs = axes[:, j]
        rows = sym["curves"][name]
        bm = np.array([r["beta_m"] for r in rows])
        for ax in (linear, pairs):
            axis_log(ax, left, right, 2)
        linear.set_title(rf"$\mu={mu}$", loc="left")
        linear.set_ylabel(r"$\log_{10}D$ at the linear level")
        linear.set_ylim(floor, floor+6.3)
        for k, col, ls, label in specs:
            v = np.array([r[k] for r in rows], dtype=float)
            linear.plot(bm, v, color=col, lw=1.9, ls=ls, label=label)
        # The column test may end earlier than the sampled beta_m range.
        beta_sun = sym["opacities"]["sun"]["beta_m_tauN1"]
        if beta_sun < 10.**right:
            linear.axvspan(beta_sun, 10.**right, color="#e9ebee", alpha=.76)
            linear.text((beta_sun * 10.**right)**.5, floor+3., "Core cut", ha="center",
                        va="center", rotation=90, color=GRAY, fontsize=9)
        pairs.set_xlabel(r"Matter coupling  $\beta_m$")
        pairs.set_ylabel(r"$M_\gamma$  [GeV]")
        pairs.set_yscale("log")
        pairs.set_ylim(.006, 8000.)
        pairs.yaxis.set_major_locator(FixedLocator(10.**np.arange(-2, 4)))
        pairs.yaxis.set_minor_locator(NullLocator())
        for star, col in COLORS.items():
            windows = np.array([r["pair_prod"][star]["window_GeV"] or [np.nan, np.nan]
                                for r in rows], dtype=float)
            low, high = windows.T
            pairs.fill_between(bm, low, high, color=col, alpha=.13)
            pairs.plot(bm, high, lw=1.55, color=col)
            pairs.plot(bm, low, lw=1.35, ls="--", color=col)
            crit = sym["opacities"][star]["beta_m_tauN1"]
            if 10.**left < crit < 10.**right:
                pairs.axvline(crit, color=col, ls=":", lw=1.)
        pairs.text(.04, .815, "SN1987A", transform=pairs.transAxes, fontsize=9, va="bottom",
                   weight="bold", color=PURPLE)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper left",
               bbox_to_anchor=(.08, .902), ncol=4, columnspacing=3., handlelength=3)
    h = [Patch(fc=col, alpha=.22, label=lab) for col, lab in
         [(BLUE, "Sun"), (RED, "HB"), (PURPLE, "SN1987A")]]
    h += [Line2D([], [], color=INK, lw=1.6, ls=ls, label=label) for ls, label in
          [("-", "Cooling edge"), ("--", "Escape edge"), (":", r"$\tau_N=1$")]]
    fig.legend(handles=h, loc="lower left", bbox_to_anchor=(.085, .052), ncol=6, columnspacing=2.)
    fig.text(.095, .028, "Bands assume light, dilute scalars with negligible additional opacity; no cooling estimate extends into an opaque core.",
             fontsize=8.6, color=GRAY)
    fig.text(.095, .008, "Pair windows refine Gan et al. (2504.11522, Eq. F4/197), Cox et al. (2412.17308) & OP (0709.3825) via Bose stats, plasma mass, AGSS09 & escape.",
             fontsize=8.1, color=GRAY)
    save(fig, "symmetron_bounds_vs_betam")


def worked_intervals(fig, model, example):
    """Separate photon tests within the transparent example ranges of §6.4."""
    ax = fig.add_axes([.105, .148, .84, .180])
    if model == "chameleon":
        factor = 1.e9
        description = r"$n=4,\ \Lambda=2.4\ \mathrm{meV},\ \beta_m=100$"
        unit = r"$10^9$ GeV"
        edges = example["edges_GeV"]
        ticks, xmax = [1,2,3,5,10,20], 21.
        value = lambda x: f"{x:.4g}"
    else:
        factor = 1.
        description = r"$\mu=1\ \mathrm{meV},\ \beta_m=9.143\times10^{23},\ \lambda=10^{-16}$"
        unit = "GeV"
        edges = example["linear_edges_GeV"]
        ticks, xmax = [100,200,400,700,1000,2000,4000], 4400.
        value = lambda x: f"{x:.0f}"
    start = example["test_start_GeV"]/factor
    rows = [(label,col,start,edges[key]/factor) for key,label,col in
            [("sun","Sun",BLUE), ("hb","HB",RED)]]
    if model == "symmetron":
        rows.append(("SN pairs",PURPLE,*example["sn_pair_window_GeV"]))
    ax.set_xscale("log")
    ax.set_xlim(start/1.08, xmax)
    ax.set_ylim(len(rows)-.42,-.58)
    ax.set_yticks(range(len(rows)),[r[0] for r in rows])
    ax.tick_params(axis="y",length=0)
    ax.grid(axis="y",visible=False)
    ax.set_xticks(ticks, [str(x) for x in ticks])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlabel(r"Photon scale  $M_\gamma$  ["+unit+"]")
    ax.spines["left"].set_visible(False)
    for y,(name,col,lo,hi) in enumerate(rows):
        ax.plot([lo,hi],[y,y],color=col,lw=5.,solid_capstyle="butt")
        ax.scatter(hi,y,fc="white",ec=col,lw=1.5,s=38,zorder=3)
        ax.annotate(value(hi), (hi,y), xytext=(8,0),textcoords="offset points",
                    va="center",color=col, fontsize=9.5,weight="bold")
        if name == "SN pairs":
            ax.scatter(lo,y,fc="white",ec=col,lw=1.5,s=38,zorder=3)
            ax.annotate(value(lo), (lo,y), xytext=(-8,0),textcoords="offset points",
                        va="center",ha="right",color=col, fontsize=9.5,weight="bold")
    ax.set_title("Photon-only exclusions in the tested range",loc="left")
    ax.set_title(description,loc="right",fontsize=10)
    if model == "symmetron":
        fig.text(.088, .036, "Each bar shows a separate test assuming negligible electron opacity. Flat ends denote the chosen test scale.",
                 color=GRAY, fontsize=8.9)
        fig.text(.088, .013, "SN pairs refines OP (0709.3825), Cox et al. (2412.17308) & Gan et al. (2504.11522, Eq. F4/197) with Bose stats, plasma mass & escape.",
                 color=GRAY, fontsize=8.4)
    else:
        fig.text(.088,.035, "Each bar shows a separate test assuming negligible electron opacity. "
                 "Flat ends denote the chosen test scale.", color=GRAY,fontsize=9.3)


def relative_rate(model, power, recoil, example):
    """Show the scaling and recoil check without fitting or shading data limits."""
    fig, (ax, k) = plt.subplots(1, 2, figsize=(10.8, 7.9))
    fig.subplots_adjust(left=.09, right=.97, top=.84, bottom=.493, wspace=.27)
    fig.text(.085, .97, model.capitalize()+" photon and electron scales", va="top",
             fontsize=16, weight="bold")
    fig.text(.085, .917, "Fixed scalar background and optically thin disformal detection. "
             "Rate normalization is arbitrary. No detector fit.", va="top", color=GRAY)
    x = np.geomspace(.18, 5.5, 300)
    ax.set_title("Equal-rate directions", loc="left")
    for val, color, ls in [(1.e-4, ORANGE, "--"), (1., BLUE, "-"), (1.e4, GREEN, ":")]:
        y = (val*x**8)**(-1./power)
        lv = int(np.log10(val))
        label = r"$R/R_0=1$" if lv == 0 else r"$R/R_0=10^{%d}$" % lv
        ax.plot(x, y, ls=ls, lw=2.15, color=color, label=label)
    ax.set(xscale="log", yscale="log", xlim=(.18, 5.5), ylim=(.006, 160))
    ax.xaxis.set_major_locator(FixedLocator([.2, .5, 1., 2., 5.]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda val, _: f"{val:g}"))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.scatter([1.], [1.], color=BLUE, edgecolors="white", s=40, zorder=5)
    ax.set_xlabel(r"Electron scale  $M_e/M_{e,0}$")
    ax.set_ylabel(r"Photon scale  $M_\gamma/M_{\gamma,0}$")
    ax.text(.035, .05, r"$R\propto M_\gamma^{-%d}\,M_e^{-8}$" % power,
            transform=ax.transAxes, fontsize=11,
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=.9))
    handles, labels = ax.get_legend_handles_labels()
    ax.legend([handles[i] for i in (1, 0, 2)], [labels[i] for i in (1, 0, 2)],
              loc="upper right", facecolor="white", frameon=True, edgecolor="none", framealpha=.9)

    k.set_title("Elastic scattering on a free electron", loc="left")
    energy = np.geomspace(1., 40., 250)
    endpoint = 2*energy**2/(recoil["electron_mass_keV"] + 2*energy)
    k.loglog(energy, endpoint, lw=2.1, color=BLUE, label=r"$E_R^{\rm max}$")
    k.plot(energy, energy, color=GRAY, ls=":", lw=1.8, label=r"Full deposition $E_R=\omega$")
    center = recoil["bin_centers_keV"][0]
    k.axhline(center, color=RED, ls="--", lw=1.5, label="First bin center")
    k.set(xlim=(1., 40.), ylim=(.002, 65.))
    k.set_xticks([1., 3., 10., 20., 40.])
    k.xaxis.set_major_formatter(FuncFormatter(lambda val, _: f"{val:g}"))
    k.xaxis.set_minor_locator(NullLocator())
    k.set_xlabel(r"Incoming energy  $\omega$  [keV]")
    k.set_ylabel("Energy transfer  [keV]")
    x1 = recoil["incident_keV"]
    y1 = recoil["ER_max_keV"]
    x2 = recoil["incident_min_keV_for_each_center"][0]
    k.scatter([x1, x2], [y1, center], color=[BLUE, RED], edgecolors="white", s=40, zorder=5)
    k.annotate(f"{y1:.3f} keV", (x1, y1), xytext=(9, -9), textcoords="offset points",
               color=BLUE, fontsize=9)
    k.annotate(f"{x2:.2f} keV", (x2, center), xytext=(0, 10), ha="center",
               textcoords="offset points", color=RED, fontsize=9)
    k.legend(loc="upper left", frameon=True, framealpha=.9, edgecolor="none", fontsize=8.7)
    fig.text(.09, .388, "The free-electron endpoint checks the recoil assumption. "
             "Bound xenon requires a differential ionization response.", color=GRAY, fontsize=9.5)
    worked_intervals(fig, model, example)
    save(fig, model+"_degeneracy_Mgamma_Me")


def main():
    FIG.mkdir(exist_ok=True)
    cham = json.loads((RES/"chameleon_results.json").read_text())
    sym = json.loads((RES/"symmetron_results.json").read_text())
    worked = json.loads((RES/"transparent_benchmarks.json").read_text())
    chameleon_landscape(cham)
    symmetron_landscape(sym)
    for model, power in (("chameleon", 2), ("symmetron", 4)):
        relative_rate(model, power, cham["validation"]["recoil_kinematics"], worked[model])


if __name__ == "__main__":
    main()

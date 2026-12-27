#!/usr/bin/env python3
"""Plot the thermal, fitting, comparison and independent spacing outputs."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
import numpy as np

from match_and_analyze import curve

BASE = Path(__file__).resolve().parent
FIG = BASE / "figures"
INK = "#172d46"
SLATE = "#51667c"
SEA = "#006c72"
MINT = "#ceebed"
CLAY = "#b84011"
PEACH = "#ffdfc8"
GRAPE = "#6a499b"
BLUE = "#3767a0"
SAND = "#fbf0d8"
GRID = "#c5d2da"


def read_csv(name):
    with (BASE / name).open() as f:
        return list(csv.DictReader(f))


def array(rows, key):
    return np.array([float(row[key]) for row in rows])


def style():
    plt.rcParams.update({
        "font.size": 10, "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
        "axes.titlesize": 12.0, "axes.titleweight": "bold", "axes.titlepad": 12,
        "axes.spines.right": False, "axes.spines.top": False, "axes.edgecolor": SLATE,
        "axes.labelsize": 11, "axes.labelcolor": INK, "axes.labelpad": 6,
        "axes.axisbelow": True, "text.color": INK, "xtick.color": SLATE, "ytick.color": SLATE,
        "axes.grid": True, "grid.linewidth": .65, "grid.color": GRID, "grid.alpha": .6,
        "legend.frameon": False, "legend.fontsize": 9, "legend.labelspacing": .6,
        "savefig.dpi": 180, "lines.solid_capstyle": "round",
    })


def xtemp(ax, low, high):
    ax.set_xscale("log")
    ax.set_xlim(low, high)
    ax.set_xlabel(r"Temperature $T$ (GeV)")


def linear_labels(axis, ticks):
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axis.set_minor_formatter(NullFormatter())


def save(fig, name):
    fig.savefig(FIG / name, bbox_inches="tight", pad_inches=.13, facecolor="white")
    plt.close(fig)


def plot_poster(summary):
    pts = read_csv("poster_comparison.csv")
    match = read_csv("extrapolation_check.csv")
    t = array(match, "T_GeV")
    tp = array(pts, "T_GeV")
    p, dp = array(pts, "poster"), array(pts, "poster_coeff_err")
    t4, v4, e4 = np.asarray(summary["data_2308"]).T
    fig, (ax, right) = plt.subplots(1, 2, figsize=(12.2, 4.7), layout="constrained",
                                    gridspec_kw={"width_ratios": [1.13, 1.]})
    ax.set_title(r"a    $N_f=2+1$ rates and extrapolations", loc="left")
    ax.set_yscale("log")
    xtemp(ax, .2, 10.4)
    linear_labels(ax.xaxis, [.2, .3, .5, 1, 2, 3, 5, 10])
    ax.set_ylim(5e-5, 1.45)
    ax.set_ylabel(r"$\Gamma_s/T^4$")
    ax.fill_between(t, array(match, "mu4piT"), array(match, "mu1piT"),
                    facecolor=MINT, label=r"Model scale range, $\pi T$ to $4\pi T$")
    ax.plot(t, array(match, "c"), color=SEA, lw=2.35, label=r"Model at $2\pi T$")
    mask = t >= .57
    ax.plot(t[mask], array(match, "ans_log")[mask], ls="--", color=BLUE, lw=1.9,
            label="Bonanno et al., log fit")
    ax.plot(t[mask], array(match, "ans_pow")[mask], ls=":", color=GRAPE, lw=2.2,
            label="Bonanno et al., power fit")
    ax.fill_between(tp, p-dp, p+dp, color=PEACH)
    ax.plot(tp, p, color=CLAY, lw=2.1, label="Lattice 2023, preliminary fit")
    ax.errorbar(t4, v4, e4, fmt="D", capsize=2.5, ms=5.3, color=INK,
                label="Bonanno et al., 4D data", zorder=5)
    ax.legend(loc="lower left", fontsize=8.7, handlelength=2.0, borderaxespad=.7)

    right.set_title("b    Poster relative to the upper scale edge", loc="left")
    valid = [r for r in pts if r["c"]]
    x = array(valid, "T_GeV")
    den = array(valid, "mu1piT")
    ratio = array(valid, "poster_over_scale_hi")
    error = array(valid, "poster_coeff_err") / den
    joint = array(valid, "scale_plateau_hi") / den
    right.set_xlim(.46, 3.12)
    right.set_ylim(.63, 1.75)
    right.set_xlabel(r"Temperature $T$ (GeV)")
    right.set_ylabel(r"Ratio to $R(T;\pi T,G_0)$")
    right.set_xticks([.5, 1, 1.5, 2, 2.5, 3])
    right.fill_between(x, .63, 1, facecolor=MINT, alpha=.83)
    right.axhline(1, lw=1.55, color=SEA)
    right.plot(x, joint, color=SEA, ls=(0, (4, 3)), lw=1.55)
    upper = summary["plateau_scenarios"]["upper"]
    right.text(.56, 1.65, fr"Upper edge with $G={upper:.2f}$", fontsize=9.4, color=SEA)
    right.text(3., .957, "Upper edge at fitted plateau", color=SEA, ha="right", va="top", fontsize=9.4)
    right.fill_between(x, ratio-error, ratio+error, color=PEACH)
    right.plot(x, ratio, lw=2.2, color=CLAY)
    for temp in [1, 2, 3]:
        v = ratio[x == temp][0]
        right.scatter([temp], [v], s=34, c=CLAY, edgecolors="white", lw=.8, zorder=5)
        right.annotate(f"{v:.3f}", xy=(temp, v), xytext=(-7 if temp == 3 else 0, 17),
                       textcoords="offset points", ha="center", color=CLAY, fontsize=9.5,
                       fontweight="bold")
    right.text(3., .72, "Orange band shows the poster coefficient error only",
               ha="right", color=INK, fontsize=8.8)
    save(fig, "fig1_rate_matching.png")


def plot_inputs(summary):
    rows = [r for r in read_csv("pert_tables.csv")
            if r["scheme"] == "NLL_sc" and r["model"] == "Nf2p1"
            and .5 <= float(r["T_GeV"]) <= 1e12]
    sets = [[r for r in rows if float(r["mu_mult_piT"]) == scale and int(r["order_mD"]) == 1]
            for scale in (1., 2., 4.)]
    t = array(sets[1], "T_GeV")
    st1, st, st4 = [array(s, "sigma_over_Ncg2T") for s in sets]
    g = summary["plateau_scenarios"]
    G = g["nominal"]
    k = summary["kappa_ovd_MT"][0]
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.75, 4.25), layout="constrained")
    for ax in [left, right]:
        xtemp(ax, .5, 1e12)
        ax.set_xticks([1, 100, 1e4, 1e6, 1e8, 1e10, 1e12])
    left.set_title(r"a    Three-flavor inputs at $\mu=2\pi T$", loc="left")
    left.set_ylim(.12, 2.36)
    left.plot(t, array(sets[1], "mD_LO_over_T"), lw=2.1, color=SEA, label=r"$m_D/T$ (leading order)")
    left.plot(t, array(sets[1], "g"), lw=1.95, ls="--", color=INK, label=r"$g$")
    left.plot(t, array(sets[1], "gamma_over_T"), lw=1.95, ls="-.", color=GRAPE, label=r"$\gamma/T$")
    left.set_ylabel("Dimensionless inputs")
    left.legend(loc="upper right")
    right.set_title("b    Approach imposed by the interpolation", loc="left")
    right.set_ylim(0, 1.101)
    right.set_ylabel(r"$R/R_{\rm MT}$  at $\mu=2\pi T$")
    right.axhline(1, ls="--", color=INK, lw=1.15)
    right.text(1., 1.032, "Overdamped limit", color=INK, fontsize=9)
    def ratio(G0):
        return curve(st, G0) * st / k
    right.fill_between(t, ratio(g["lower"]), ratio(g["upper"]),
                       facecolor=MINT, label="Plateau variation")
    right.plot(t, ratio(G), color=SEA, lw=2.2, label="Central ratio")
    for T in [1., 100., 1e12]:
        value = ratio(G)[t == T][0]
        right.scatter([T], [value], s=25, color=SEA, clip_on=False, zorder=5)
        right.annotate(f"{value:.3f}", (T, value), xytext=(4 if T < 1e12 else -5, -17),
                       ha="left" if T < 1e12 else "right", textcoords="offset points", color=SEA)
    right.legend(loc="upper left", bbox_to_anchor=(0., .87))
    save(fig, "fig2_nf_correction_and_mD.png")
    return t, st1, st, st4


def plot_fit(summary, t, st1, st, st4):
    fit = [r for r in summary["lattice_runs"] if r["in_fit"]]
    g = summary["plateau_scenarios"]
    k = summary["kappa_ovd_MT"][0]
    ss = np.geomspace(.027, 7., 300)
    fig, (left, right) = plt.subplots(1, 2, figsize=(12.3, 4.9), layout="constrained")
    left.set_title("a    Finite-spacing fit to 23 runs", loc="left")
    left.set_xscale("log")
    left.set_yscale("log")
    left.set_xlim(.03, 6.6)
    left.set_ylim(.58, 42.)
    linear_labels(left.xaxis, [.04, .08, .15, .3, .6, 1, 2.5, 5])
    linear_labels(left.yaxis, [1., 2., 4., 7., 10., 20., 40.])
    left.set_xlabel(r"$\tilde\sigma=\sigma_c/(N_c g^2 T)$")
    left.set_ylabel(r"Rescaled $F=\Gamma_s/(\alpha_s^4 T^4)$")
    left.axvspan(.03, .29, color=SAND, zorder=-1)
    left.axvline(.29, color="#ab8134", ls=":", lw=1.2)
    left.text(.036, 25., "One spacing\n" + r"$A=1.5$ for $\tilde\sigma<0.29$", fontsize=8.8,
              color="#71490b", linespacing=1.4)
    left.fill_between(ss, curve(ss, g["lower"]), curve(ss, g["upper"]),
                      color=MINT, label="Plateau variation")
    left.plot(ss, curve(ss, g["nominal"]), color=SEA, lw=2., label="Fitted curve")
    left.plot(ss, k / ss, ls=(0, (5, 3)), lw=1.2, color=INK, label=r"$4.889/\tilde\sigma$")
    # Different shapes encode exact bare lattice spacing, without horizontal jitter.
    for a, col, marker in [(1., BLUE, "s"), (1.5, CLAY, "o"), (2., GRAPE, "^"), (1.467, INK, "D")]:
        sample = [r for r in fit if r["a_Ncg2T"] == a]
        left.errorbar(array(sample, "sigma_tilde"), array(sample, "gamma_oa"),
                      yerr=array(sample, "gamma_oa_err"), color=col, ms=5.2,
                      markeredgecolor="white", markeredgewidth=.6,
                      fmt=marker, lw=1.0, capsize=2.2, label=f"$A={a:g}$", zorder=4)
    left.legend(loc="lower left", ncol=2, columnspacing=.72, handlelength=1.55, fontsize=8.05)

    right.set_title(r"b    Conductivity needed for $N_f=2+1$", loc="left")
    xtemp(right, .5, 1e12)
    right.set_xticks([1, 100, 1e4, 1e6, 1e8, 1e10, 1e12])
    right.set_ylim(.01, .81)
    right.set_ylabel(r"$\tilde\sigma(T)$")
    right.axhspan(0., .29, color=SAND, zorder=-1)
    right.axhline(.29, color="#ab8134", ls=":", lw=1.2)
    right.fill_between(t, st1, st4, color=MINT)
    right.plot(t, st, color=SEA, lw=2., label=r"$\mu=2\pi T$")
    right.axhline(k / g["nominal"], ls="--", color=INK, lw=1.15)
    right.text(1., .726, r"Fitted turnover $\kappa/G_0=0.693$", color=INK, fontsize=9.4)
    right.text(3.e11, .246, r"Single-spacing fit region", ha="right", color="#71490b", fontsize=9.3)
    right.plot(t[t <= 100], st[t <= 100], color=CLAY, lw=2.6)
    right.scatter([.5, 100], st[(t == .5) | (t == 100)], color=CLAY, s=25, clip_on=False, zorder=5)
    right.annotate("0.5–100 GeV", (10., st[t == 10][0]), xytext=(23, -22),
                   textcoords="offset points", fontsize=9.4, color=CLAY)
    right.legend(handles=[Line2D([], [], lw=2., color=SEA, label=r"Central scale, $2\pi T$"),
                          Patch(facecolor=MINT, label=r"Scale range, $\pi T$ to $4\pi T$")],
                 loc="upper left", bbox_to_anchor=(0., .83))
    save(fig, "fig3_universal_bodeker_curve.png")


def plot_checks(summary):
    d = {r["file"]: r for r in summary["lattice_runs"]}
    mid = d["bod_a1.5_N12_sa0.45.log"]
    a = [d["bod_a1.0_N18_sa0.30.log"], mid, d["bod_a2.0_N9_sa0.60.log"]]
    length = [d["conv_vol_N8_a1.5_sa0.45.log"], mid, d["conv_vol_N16_a1.5_sa0.45.log"]]
    timestep = [d["conv_dt0.02_a1.5_sa0.45.log"], mid, d["conv_dt0.08_a1.5_sa0.45.log"]]
    fig, axs = plt.subplots(1, 3, figsize=(11.9, 3.85), layout="constrained")
    opts = [(a, "a_Ncg2T", "a    Lattice spacing", r"$A=aN_cg^2 T$"),
            (length, "L_Ncg2T", "b    Box size", r"$LN_cg^2T$"),
            (timestep, "dt", "c    Integration step", r"$\delta t/a$")]
    for i, (rows, key, title, xlabel) in enumerate(opts):
        ax = axs[i]
        ax.set_title(title, loc="left")
        if i == 0:
            ax.errorbar(array(rows, key), array(rows, "gamma_bare"),
                        yerr=array(rows, "gamma_bare_err"), fmt="s", color=SLATE,
                        capsize=4, ms=5., lw=1.5, label="Bare")
        ax.errorbar(array(rows, key), array(rows, "gamma_oa"),
                    yerr=array(rows, "gamma_oa_err"), fmt="o", color=SEA,
                    capsize=4, ms=6., lw=1.6, label="Rescaled")
        ax.set_xlabel(xlabel)
        ax.set_ylim(0., 28. if i == 0 else 12.)
        ax.set_ylabel(r"$F$")
        ax.margins(x=.2)
        ax.set_xticks(array(rows, key))
        ax.text(.04, .95, [r"$LN_cg^2T=18$", r"$A=1.5$", r"$A=1.5,\ N_s=12$"][i],
                ha="left", va="top", transform=ax.transAxes, fontsize=9.2)
    axs[0].legend(loc="upper left", bbox_to_anchor=(0., .87))
    fig.suptitle(r"Original checks at $\tilde\sigma=0.30$", fontsize=13.5, fontweight="bold")
    save(fig, "fig4_convergence_checks.png")


def plot_spacing(summary):
    """Show the chain spread and correlations in lag from the separate s=0.1 check."""
    checks = read_csv("spacing_check.csv")
    runs = json.loads((BASE / "spacing_chains.json").read_text())
    scenarios = summary["plateau_scenarios"]
    low, center, high = [curve(.1, scenarios[k]) for k in
                         ("low_slope", "nominal", "high_Hamiltonian")]
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.8, 4.6), layout="constrained")
    left.set_title(r"a    Independent chains at lag $\ell=12$", loc="left")
    right.set_title("b    Dependence on measurement lag", loc="left")
    left.set_xlabel(r"Bare spacing $A=aN_c g^2 T$")
    left.set_ylabel("Rescaled $F$")
    right.set_xlabel(r"Time lag $\ell=\Delta t\,N_c g^2 T$")
    right.set_ylabel("Rescaled $F$")
    left.set_xticks([1.2, 1.5, 2.])
    left.set_xlim(1.035, 2.16)
    linear_labels(right.xaxis, [1.5, 3, 6, 12, 18, 24])
    right.set_xlim(.0, 25)
    right.axvline(12, ymax=.86, color=SLATE, ls=":", lw=1.25)
    for ax in [left, right]:
        ax.axhspan(low, high, color=SAND, zorder=0)
        ax.axhline(center, ls="--", color=INK, lw=1.15)
    for n, col, symbol, dx in [(15, SEA, "o", -.22), (12, GRAPE, "s", 0.), (9, CLAY, "^", .22)]:
        A = 18/n
        vals = [r["lags"]["8"]["F"] for r in runs[str(n)]]
        x = np.linspace(-.068, .068, len(vals)) + A
        left.scatter(x, vals, marker=symbol, s=33, edgecolors=col,
                     facecolors="white", lw=1.4, zorder=3)
        rows = [r for r in checks if int(r["Ns"]) == n]
        r = next(r for r in rows if int(r["lag_steps"]) == 8)
        left.errorbar(A, float(r["gamma_oa"]), yerr=float(r["gamma_oa_err"]),
                      color=INK, ms=6, fmt="D", capsize=5, lw=1.8, zorder=4)
        right.errorbar(array(rows, "lag_Ncg2T")+dx, array(rows, "gamma_oa"),
                       yerr=array(rows, "gamma_oa_err"), color=col, fmt=symbol+"-",
                       label=fr"$A={A:.1f}$", capsize=3, ms=5., lw=1.45,
                       alpha=.9, mfc="white")
    left.legend(handles=[
        Line2D([], [], marker="D", ls="", color=INK, ms=5.5, label="Mean ± chain SE"),
        Line2D([], [], ls="--", color=INK, lw=1.15, label="Original fit"),
        Patch(fc=SAND, label="Slope to Hamiltonian"),
    ], ncol=3, loc="upper center", fontsize=8.4, columnspacing=1.1, handlelength=1.6)
    right.legend(ncol=3, loc="upper center")
    for ax in (left, right):
        ax.set_ylim(0, 1.17*ax.get_ylim()[1])
    fig.suptitle(r"Separate spacing check at $\tilde\sigma=0.10$  ·  $L N_c g^2 T=18$",
                 fontsize=13.5, fontweight="bold")
    save(fig, "fig5_spacing_check.png")


def main():
    style()
    FIG.mkdir(exist_ok=True)
    summary = json.loads((BASE / "matching_summary.json").read_text())
    plot_poster(summary)
    plot_fit(summary, *plot_inputs(summary))
    plot_checks(summary)
    plot_spacing(summary)
    print("Wrote Figures 1–5")


if __name__ == "__main__":
    main()

"""Regenerate the PC-011971 figures from the archived numerical products."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import ScalarFormatter
import numpy as np

BASE = Path(__file__).resolve().parent
RES = BASE / "results"
FIG = BASE / "figures"
NAVY, BLUE, TEAL, ORANGE, RED, VIOLET, GREY = (
    "#172D46", "#235DA2", "#00806D", "#C55B0C", "#B72448", "#6948A7", "#768798")
ORDER_COLORS = {2: ORANGE, 3: GREY, 4: TEAL, 5: VIOLET}


def load(name):
    return json.loads((RES / name).read_text())


def read_csv(name):
    with (RES / name).open() as f:
        return list(csv.DictReader(f))


def plot_setup():
    FIG.mkdir(exist_ok=True)
    plt.rcParams.update({
        "font.size": 10, "axes.labelsize": 10, "axes.titlesize": 11,
        "axes.titleweight": "bold", "axes.titlecolor": NAVY, "text.color": NAVY,
        "axes.labelcolor": NAVY, "axes.edgecolor": "#94A4B4",
        "xtick.color": NAVY, "ytick.color": NAVY,
        "legend.fontsize": 9, "figure.dpi": 160, "legend.frameon": False,
        "axes.spines.right": False, "axes.spines.top": False,
        "axes.grid": True, "grid.color": "#DCE4EC", "grid.linewidth": .7,
        "axes.axisbelow": True, "axes.titlepad": 8.,
    })


def save(fig, filename, handles=None, ncol=4, top=.83, bottom=.15):
    if handles:
        fig.legend(handles=handles, ncol=ncol, loc="upper center",
                   bbox_to_anchor=(.5, .995), columnspacing=1.45, handlelength=2.35)
    fig.subplots_adjust(top=top, bottom=bottom, left=.075, right=.982, wspace=.21, hspace=.45)
    fig.savefig(FIG / filename, bbox_inches="tight", pad_inches=.1)
    plt.close(fig)


def mark(color, label, marker="", ls="-", lw=1.65, **kw):
    return Line2D([], [], lw=lw, ls=ls, marker=marker, color=color, label=label, **kw)


def range_marks(ax, positions, bounds, color, horizontal=False, lw=2.1):
    # The center used for rendering is not a point estimate.
    lo, hi = np.asarray(bounds, float).T
    mid = .5*(lo+hi)
    kw = dict(fmt="none", capsize=3, color=color, elinewidth=lw, capthick=1.25)
    if horizontal:
        ax.errorbar(mid, positions, xerr=mid-lo, **kw)
    else:
        ax.errorbar(positions, mid, yerr=mid-lo, **kw)


def mass_plot(data, ranges):
    run = sorted((r for r in data if max(abs(r["chi1z"]), abs(r["chi2z"])) < 1.e-3
                  and (r["ecc"] or 0) < .01 and r["sid"] != "1132"), key=lambda r:r["q"])
    assert len(run) == 17
    q = np.array([r["q"] for r in run])
    fig, axes = plt.subplots(1, 2, figsize=(11.7, 4.65), sharey=True)
    for ax, rho in zip(axes, ("50", "100")):
        for f, shift, color in (("R2", -.073, ORANGE), ("R45", .073, GREY)):
            vals = [ranges[r["sid"]]["joint"][f]["X"]["N2"][rho] for r in run]
            range_marks(ax, q + shift, vals, color, lw=1.8)
        for metric, sym, col in (("beta_gof", "o", BLUE), ("beta_kerr_max", "s", TEAL)):
            ax.plot(q, [r["X_table"]["N2"][metric][rho] for r in run],
                    marker=sym, color=col, lw=1.45, ms=4.2, markeredgewidth=.45, mec="white")
        ax.set(xlim=(.45, 15.55), xticks=[1, 3, 5, 7, 9, 11, 13, 15],
               xlabel=r"Mass ratio $q$", title=rf"Nonspinning N2  ·  $\rho_{{\rm peak}}={rho}$")
        ax.set_ylim(-1., 21.)
    axes[0].set_ylabel(r"Start after the $|h_{22}|$ peak  [$M_f$]")
    handles = [mark(BLUE, "Residual G", "o"), mark(TEAL, "Remnant K", "s"),
               mark(ORANGE, r"$X_2$, R2 range", lw=3.),
               mark(GREY, r"$X_2$, R45 range (unstable)", lw=3.)]
    save(fig, "fig1_nonspinning_Xq.png", handles, top=.825)


def spin_plot(data, ranges):
    run = sorted((r for r in data if r["q"] < 1.05 and abs(r["chi1z"]-r["chi2z"]) < .02
                  and (r["ecc"] or 0) < .01 and r["sid"] != "1132"), key=lambda r:r["chi_eff"])
    assert len(run) == 12
    y = np.arange(len(run))
    fig, axes = plt.subplots(1, 2, figsize=(11.7, 5.95), sharey=True)
    for m, ax, name in zip(("N2", "N2_mix"), axes, ("N2", "N2 + (3,2,0)")):
        ax.grid(False, axis="y")
        for j in y[::2]:
            ax.axhspan(j-.5, j+.5, color="#F4F7FA", zorder=-2)
        for f, dy in (("R2", -.30), ("R45", .30)):
            for i, r in enumerate(run):
                info = ranges[r["sid"]]
                # Low-order references are a truncation diagnostic throughout.
                color = ORANGE if f == "R2" else VIOLET if info["R45_within_tolerance"] else GREY
                range_marks(ax, [i+dy], [info["joint"][f]["X"][m]["100"]], color, True)
        for metric, sym, col, dy in (("beta_gof", "o", BLUE, .105), ("beta_kerr_max", "s", TEAL, -.105)):
            ax.scatter([r["X_table"][m][metric]["100"] for r in run], y+dy,
                       s=30., color=col, marker=sym, linewidths=.55, edgecolors="white", zorder=6)
        ax.set(title=rf"{name}  ·  $\rho_{{\rm peak}}=100$", xlabel=r"Start after peak  [$M_f$]",
               xlim=(-2.7, 24.8), ylim=(-.5, 11.5), xticks=np.arange(0, 25, 4))
    axes[0].set_yticks(y, [f"{r['sid']}    {r['chi_eff']:+.3f}" for r in run], fontfamily="monospace", fontsize=9)
    axes[0].set_ylabel(r"SXS ID and effective spin $\chi_{\rm eff}$")
    handles = [mark(BLUE, "G", "o", "None"), mark(TEAL, "K", "s", "None"),
               mark(ORANGE, "R2 sensitivity", lw=3),
               mark(VIOLET, r"R45 ($D\leq 10\%$)", lw=3),
               mark(GREY, r"R45 ($D>10\%$)", lw=3)]
    save(fig, "fig2_aligned_spin_Xchi.png", handles, ncol=5, top=.864, bottom=.11)


def projection_plot(by_id):
    r = by_id["1155"]
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.7, 4.7))
    rho = [10, 20, 30, 50, 100, 200, 500, 1000]
    for m, color, sym in (("N0_mix", BLUE, "o"), ("N1_mix", TEAL, "s"),
                          ("N2_mix", VIOLET, "^"), ("N3_mix", RED, "D"), ("N2", NAVY, "v")):
        xs = r["X_table"][m]["beta_kerr_max"]
        left.plot(rho, [xs[str(k)] for k in rho], marker=sym, ms=4, lw=1.6,
                  color=color, ls="--" if m == "N2" else "-", label=m.replace("_mix", " + (3,2,0)"))
    left.set(xscale="log", title="1155  ·  Remnant bias by target model",
             xlabel=r"Peak-to-end SNR $\rho_{\rm peak}$", ylabel=r"Remnant start $K$  [$M_f$]")
    left.legend(loc="upper left", fontsize=8.2)
    rows = [z for z in read_csv("reference_projection.csv") if z["sid"] == "1155" and z["family"] == "R2"]
    t = np.array([float(z["t0"]) for z in rows])
    for field, color, label in (("projected", ORANGE, "In the model space"),
                                ("beta_A222", VIOLET, r"Magnitude bias $\beta_2$")):
        lo, hi = [np.array([float(z[field + "_" + edge]) for z in rows]) for edge in ("min", "max")]
        right.fill_between(t, lo, hi, color=color, alpha=.18, label=label)
        right.plot(t, lo, color=color, lw=1.1)
        right.plot(t, hi, color=color, lw=1.1)
    right.plot(t, [float(z["res"]) for z in rows], color=BLUE, lw=2, label="Fixed-Kerr residual")
    right.axhline(.01, color=NAVY, ls=":", lw=1.2, label="SNR 100 threshold")
    right.set(yscale="log", xlim=(-2, 22), ylim=(4.e-7, 35.),
              title="1155  ·  Fixed Kerr N2, Lev3, R2 range",
              xlabel=r"Trial start $t_0$  [$M_f$]", ylabel=r"Norm / peak norm, or bias per unit SNR")
    right.legend(loc="upper right", fontsize=8.1)
    save(fig, "fig3_snr_pythagorean_1155.png", top=.91)


def supplementary(by_id):
    comparison = load("convergence_and_dw.json")["direct_wave_comparison"]
    validation = load("validation_mcmc_lsa_colored.json")["mcmc_vs_mle_lsa"]
    fig, (ax, bayes) = plt.subplots(1, 2, figsize=(12.6, 4.9))
    rows = [r for r in comparison if r["sid"] in ("1155","1166","1179","1220","0296","0185","2477")]
    q = [r["q"] for r in rows]
    for k, label, col in (("beta_kerr_max", "K", TEAL), ("beta_gof", "G", BLUE)):
        ax.plot(q, [by_id[r["sid"]]["X_table"]["N2_mix"][k]["100"] for r in rows],
                "o-", ms=4, color=col, label=f"{label}, N2 + (3,2,0)")
        dw_k = "X_kerr_100" if label == "K" else "X_gof_100"
        ax.plot(q, [r["models"]["N1_mix_DW"][dw_k] for r in rows],
                "s--", ms=4, color=col, label=f"{label}, N1 + (3,2,0) + DW")
    ax.set(title=r"Ancillary comparison  ·  $\rho_{\rm peak}=100$", xlabel="Mass ratio q",
           ylabel=r"Start after peak  [$M_f$]")
    ax.legend(fontsize=8.3, loc="lower right")
    idx = np.arange(len(validation))
    for name, sym, color, label in (("mcmc", "o", NAVY, "MCMC"), ("mle", "s", BLUE, "Nonlinear fit"),
                                   ("lsa", "^", ORANGE, "Linearized")):
        v = [max(r[f"b_{name}_M"], r[f"b_{name}_c"]) for r in validation]
        shift = {"mcmc":-.18, "mle":0., "lsa":.18}[name]
        bayes.semilogy(idx+shift, v, sym, ms=4.7, color=color, label=label)
    bayes.axhline(1., color=GREY, lw=1., ls="--")
    bayes.set_xticks(idx, [f"{r['sid']} {r['model']}\n{r['t0']:.0f}, {r['rho_peak']:.0f}" for r in validation],
                     rotation=52, ha="right", fontsize=7.3)
    bayes.set(title="Remnant spot checks", ylabel=r"Larger of mass and spin biases  [$\sigma$]",
              xlabel=r"SXS ID, model, $t_0$ and $\rho_{\rm peak}$")
    bayes.legend(fontsize=8, loc="lower left")
    save(fig, "fig4_dw_and_mcmc_validation.png", top=.91, bottom=.24)


def reference_plot(rows):
    fig, axes = plt.subplots(2, 3, figsize=(12.5, 7.15))
    for ax, sid, source in zip(axes.flat, ("1155", "2477", "1497", "0176", "0172", "0178"),
                               ("q = 1", "q = 15", "+0.675", "+0.960", "+0.979", "+0.994")):
        for n in (2, 3, 4, 5):
            for rank, style in ((2, "--"), (1, "-")):
                # Show the reference intervals for n=4,5 and the longer
                # diagnostic histories at n=2,3.
                pts = [r for r in rows if r["sid"] == sid and r["s"] and int(r["N_ref"]) == n
                       and int(r["resolution_rank"]) == rank and (n < 4 or r["family"] == "R45")]
                ax.plot([float(r["s"]) for r in pts], [float(r["A222"]) for r in pts],
                        ls=style, lw=1.65 if rank == 1 else 1.3, color=ORDER_COLORS[n])
        if sid in ("1155", "2477"):
            ax.set_yscale("log")
            ax.set_yticks([1, 2, 5, 10, 20, 30] if sid == "2477" else [4, 6, 10, 15, 20])
            ax.yaxis.set_major_formatter(ScalarFormatter())
            ax.yaxis.set_minor_formatter(plt.NullFormatter())
            ax.set_ylim((.5, 33) if sid == "2477" else (3.7, 23))
        else:
            ax.set_ylim((0, 53) if sid == "1497" else (0, 118))
        label = source if source.startswith("q") else r"$\chi_{\rm eff}=$" + source
        ax.set(title=f"SXS {sid}  ·  {label}", xlim=(5.8, 20.2), xticks=np.arange(6, 21, 2))
    for ax in axes[-1]:
        ax.set_xlabel(r"Reference start $s$  [$M_f$]")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"Peak magnitude $|C_{222}|$")
    handles = [mark(c, f"N{n} + (3,2,0)") for n, c in ORDER_COLORS.items()]
    handles += [mark(NAVY, "Highest level"), mark(NAVY, "Next level", ls="--")]
    save(fig, "fig5_amplitude_stability.png", handles, ncol=6, top=.894, bottom=.09)


def crossing_plot(rows):
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.4, 4.35))
    for sid, col in (("1155", BLUE), ("2477", ORANGE)):
        for rank, style in ((1, "-"), (2, "--")):
            pts = [r for r in rows if r["sid"] == sid and r["s"] and
                   r["family"] == "R2" and int(r["resolution_rank"]) == rank]
            left.plot([float(z["s"]) for z in pts], [float(z["X_N2_100"]) for z in pts],
                      ls=style, color=col, lw=1.65, marker="o" if rank == 1 else "s", ms=3)
    left.set(title="N2 target  ·  Matched R2 reference starts", xlabel=r"Reference start $s$  [$M_f$]",
             ylabel=r"Magnitude start at SNR 100  [$M_f$]", xticks=[8, 10, 12, 14, 16, 18])
    left.legend(handles=[mark(BLUE, "1155, q = 1"), mark(ORANGE, "2477, q = 15"),
                         mark(NAVY, "Highest level", "o", ms=3), mark(NAVY, "Next level", "s", "--", ms=3)],
                loc="upper left", fontsize=8.1)
    for m, ls in (("N2", "-"), ("N2_mix", "--")):
        for n in (4, 5):
            pts = [z for z in rows if z["sid"] == "0178" and z["family"] == "R45" and int(z["N_ref"]) == n]
            for rank in ("1", "2"):
                series = [z for z in pts if z["resolution_rank"] == rank]
                right.plot([float(z["s"]) for z in series], [float(z[f"X_{m}_100"]) for z in series],
                           ls=ls, color=ORDER_COLORS[n], lw=1.5 if rank == "1" else .9,
                           marker="o" if rank == "1" else None, ms=3)
    right.set(title="0178  ·  R45 references on both levels", xlabel=r"Reference start $s$  [$M_f$]",
              xticks=[8, 10, 12, 14, 16], ylabel=r"Magnitude start at SNR 100  [$M_f$]",
              ylim=(20.93, 22.95))
    right.legend(handles=[mark(TEAL, "N4 reference"), mark(VIOLET, "N5 reference"),
                          mark(NAVY, "N2 target"), mark(NAVY, "N2 + (3,2,0) target", ls="--")],
                 ncol=2, loc="center", columnspacing=1.2, fontsize=8.15)
    save(fig, "fig6_reference_dependence.png", top=.89)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-only", action="store_true")
    args = parser.parse_args()
    plot_setup()
    rows = read_csv("reference_curves.csv")
    reference_plot(rows)
    crossing_plot(rows)
    if not args.reference_only:
        data = load("sxs_validity_map.json")
        ranges = load("reference_ranges.json")
        by_id = {r["sid"]: r for r in data}
        mass_plot(data, ranges)
        spin_plot(data, ranges)
        projection_plot(by_id)
        supplementary(by_id)


if __name__ == "__main__":
    main()

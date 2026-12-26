#!/usr/bin/env python3
"""Draw only the rate comparisons calculated in the two supplied JSON tables."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

ROOT = Path(__file__).resolve().parent
INK, MUTED, LINE = "#162c42", "#40576b", "#dce5eb"
BLUE, TEAL, ORANGE, PURPLE = "#125b9c", "#087967", "#b95314", "#774a9c"
COUPLING = r"$|\lambda^\prime_{211}(m)|$"


def style(ax, title, subtitle):
    ax.text(0, 1.16, title, transform=ax.transAxes, fontsize=13,
            color=INK, fontweight="bold", va="bottom")
    ax.text(0, 1.045, subtitle, transform=ax.transAxes,
            fontsize=10, color=MUTED, va="bottom")
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color("#8da1b2")
    ax.tick_params(which="both", color="#8497a7")
    ax.grid(which="major", linewidth=.7, color=LINE)


def prompt(ax, rows):
    style(ax, "A    Resonant dijets", r"Equal masses   ·   $K_{\rm res}=1.30$   ·   bands span 1.20 to 1.45")
    ax.set_yscale("log")
    ax.set_ylim(.018, .65)
    ax.set_xlim(350, 4100)
    ax.set_xticks([500, 1000, 1500, 2000, 2500, 3000, 3500, 4000])
    ax.set_yticks([.02, .05, .1, .2, .5], ["0.02", "0.05", "0.1", "0.2", "0.5"])
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_ylabel(COUPLING + "  at the rate limit")
    ax.set_xlabel("Common mass  [GeV]")
    for key, label, color, ls in [("tla", "ATLAS trigger-level", BLUE, "-"),
                                  ("cms19", "CMS 137 fb$^{-1}$", ORANGE, "-"),
                                  ("cms18", "CMS 27 / 36 fb$^{-1}$", TEAL, "--")]:
        pts = [r for r in rows if key + "_lam_NLO_K130" in r]
        x = [r["m_GeV"] for r in pts]
        if key != "cms18":
            ax.fill_between(x, [r[key + "_lam_K145"] for r in pts],
                            [r[key + "_lam_K120"] for r in pts], color=color, alpha=.20)
        ax.plot(x, [r[key + "_lam_NLO_K130"] for r in pts], ls, lw=1.9,
                color=color, label=label, marker="o" if key != "cms18" else None, ms=3.5)
    ax.legend(loc="upper left")


def displaced(ax, rows, roots):
    style(ax, "B    Displaced dijets", "Equal masses   ·   CMS neutral-scalar efficiency assumed")
    ax.set_yscale("log")
    ax.set_xlim(260, 1110)
    ax.set_ylim(3.8e-10, 3.6e-7)
    ax.set_xticks([300, 500, 700, 900, 1100])
    ax.set_xlabel("Common mass  [GeV]")
    ax.set_ylabel(COUPLING)
    # Only draw interpolated windows in the common support of the two
    # dense lifetime curves. Additional points mark the 30 mm crossings.
    for key, prefix, color in [("obs_lam", "obs", BLUE), ("snu_only_lam", "snu_only", TEAL)]:
        pts = [r for r in rows if 300 <= r["m_GeV"] <= 1000 and r[key][0] is not None]
        x = [r["m_GeV"] for r in pts]
        y = np.array([r[key] for r in pts])
        ax.fill_between(x, *y.T, color=color, alpha=.16 if key == "obs_lam" else .24)
        for col in (0, 1):
            for i in range(len(x)-1):
                clipped = any(r[prefix + "_ct_clipped"][1-col] for r in pts[i:i+2])
                ax.plot(x[i:i+2], y[i:i+2, col], ":" if clipped else "-", lw=1.8, color=color)
    for key, color in [("degenerate", BLUE), ("neutral_only", TEAL)]:
        row = roots[key]
        ax.scatter(row["m_N_GeV"], row["lambda_abs"], s=62, c=color,
                   marker="D", edgecolors="white", zorder=6)
    ax.legend(handles=[Patch(color=BLUE, alpha=.22, label="All pairs"),
                       Patch(color=TEAL, alpha=.36, label="Neutral only"),
                       Line2D([], [], color=INK, ls="", marker="D", ms=5, label="30 mm crossings")],
              ncols=3, loc="upper center", columnspacing=1.3, handlelength=1.5)
    ax.text(.985, .04, "Dotted edges are scan boundaries", transform=ax.transAxes,
            ha="right", va="bottom", color=MUTED, fontsize=9)


def charged(ax, data):
    style(ax, "C    Heavy charged tracks", "Imposed exact degeneracy only   ·   simplified model")
    ax.set_yscale("log")
    ax.set_xlim(190, 935)
    ax.set_ylim(2e-11, 9.5e-9)
    ax.set_xticks([200, 300, 400, 500, 600, 700, 800, 900])
    ax.set_ylabel(COUPLING)
    ax.set_xlabel("Common mass  [GeV]")
    a = data["atlas_hscp_2502_06694_reint"]
    ax.plot([r["reint_m_L_GeV"] for r in a], [r["lam_at_m_L"] for r in a],
            "-o", color=PURPLE, lw=2.0, ms=4.5, label=r"ATLAS pair rate")
    peak = max(a, key=lambda r: r["reint_m_L_GeV"])
    ax.text(227, 1.82e-10, f"ATLAS peak\n{peak['reint_m_L_GeV']:.0f} GeV at 30 ns",
            fontsize=9.6, color=PURPLE, linespacing=1.35)
    series = data["cms_hscp_2410_09164_finite_lifetime"]
    for key, label, color in [("smuL", "CMS pairs", BLUE), ("doublet05", r"CMS incl. associated, $\rho=0.5$", TEAL)]:
        lam = "lam_max_" + key + "_R5m"
        pts = [r for r in series if r[lam] is not None]
        ax.plot([r["m_GeV"] for r in pts], [r[lam] for r in pts],
                "--o", color=color, lw=1.65, ms=3.8, label=label)
    ax.legend(loc="upper right", borderaxespad=.4, fontsize=8.8)
    stable = data["cms_hscp_2410_09164_stable_GeV"]
    ax.text(.985, .04,
            "CMS stable limit  (GeV)\n"
            + f"Pairs  {stable['smuL_only_ioniz_GeV']:.1f}    "
            + r"$\rho=0.5$–$1$  " + f"{stable['doublet_rho05_ioniz_GeV']:.1f}–{stable['doublet_rho10_ioniz_GeV']:.1f}",
            transform=ax.transAxes, va="bottom", ha="right", size=9.0, color=INK, linespacing=1.55,
            bbox=dict(boxstyle="round,pad=.45", fc="#f0f5f9", ec="none"))


def split(ax, roots):
    style(ax, "D    Displaced reach after conversion",
          r"CMS   ·   $c\tau_N=30$ mm   ·   split input from $\tan\beta=10$")
    ax.set_xlim(716, 1120)
    ax.set_ylim(-.56, 4.6)
    ax.grid(False, axis="y")
    ax.set_xticks([750, 800, 850, 900, 950, 1000, 1050, 1100])
    ax.set_xlabel("Sneutrino mass at the rate crossing  [GeV]")
    ax.tick_params(axis="y", length=0, pad=9)
    labels = ["Degenerate", r"Split, $\eta=1$", r"Split, $\eta=0.9$", r"Split, $\eta=0.5$", "Neutral only"]
    ax.set_yticks(np.arange(4, -1, -1), labels)
    for i, (key, color) in enumerate([("degenerate", BLUE), ("split_eta1", ORANGE),
                                      ("split_eta0.9", ORANGE), ("split_eta0.5", ORANGE),
                                      ("neutral_only", TEAL)]):
        m = roots[key]["m_N_GeV"]
        y = 4 - i
        ax.hlines(y, 716, m, color=color, alpha=.45, lw=2.25)
        ax.scatter(m, y, s=58, color=color, zorder=4)
        ax.text(m+10, y, f"{m:.1f}", color=color, fontsize=10.3, weight="bold", va="center")


def main():
    data = json.loads((ROOT / "data/rpv_lambda211_results.json").read_text())
    roots = json.loads((ROOT / "data/conversion_30mm.json").read_text())["crossings"]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
                         "axes.labelcolor": INK, "axes.labelpad": 6, "xtick.color": MUTED,
                         "ytick.color": MUTED, "xtick.labelsize": 9, "ytick.labelsize": 9.3,
                         "legend.frameon": False, "legend.fontsize": 9, "savefig.facecolor": "white"})
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.5))
    fig.subplots_adjust(left=.082, right=.975, top=.812, bottom=.15, wspace=.32, hspace=.68)
    fig.text(.061, .945, r"Run 2 rate limits on $|\lambda^\prime_{211}|$",
             size=20, fontweight="bold", color=INK)
    fig.text(.975, .945, r"$pp$  at  13 TeV", ha="right", size=14, color=MUTED)
    fig.text(.062, .905,
             r"Panels A–C impose $m_{\tilde\mu_L}=m_{\tilde\nu_\mu}$.  "
             r"Panel D tests $\tilde\mu_L\rightarrow\tilde\nu_\mu W^*$ before the displaced decay.",
             color=MUTED, size=11.5)
    prompt(axes[0, 0], data["prompt_resonant_limits"])
    displaced(axes[0, 1], data["displaced_dijet_limits"], roots)
    charged(axes[1, 0], data)
    split(axes[1, 1], roots)
    fig.text(.062, .061, r"Panel C shows a 5 m survival projection of CMS ionization limits (dashes).  "
             r"$\rho$ is the associated-to-pair efficiency ratio.", fontsize=10.0, color=MUTED)
    fig.text(.062, .033, r"In D, $\eta$ is the relative efficiency for converted events.  "
             "The results depend on the efficiency assumptions in the text.", fontsize=10.0, color=MUTED)
    fig.savefig(ROOT / "exclusion_lambda211.png", dpi=170)
    plt.close(fig)
    print("Wrote exclusion_lambda211.png")


if __name__ == "__main__":
    main()

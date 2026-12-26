#!/usr/bin/env python3
"""Generate the optional finite-K figure in Section 2.3 from the same quadrature."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
import numpy as np

from level1_fld_mosaic import Mosaic

DATA = Path(__file__).resolve().parent / "data"


def main():
    rows = json.loads((DATA / "level1_data.json").read_text())["tables"]
    rows = [r for r in rows if r["K"] == 0.01 and r["valid_Lstar_ge_xi0"]]
    plt.rcParams.update({"font.size": 11, "text.color": "#172533",
                         "axes.labelcolor": "#172533", "axes.edgecolor": "#86929e",
                         "xtick.color": "#364b60", "ytick.color": "#364b60",
                         "axes.spines.right": False, "axes.spines.top": False,
                         "axes.titlesize": 13, "axes.titlepad": 11, "axes.titleweight": "bold",
                         "legend.frameon": False, "axes.axisbelow": True,
                         "grid.color": "#dce3eb", "grid.linewidth": 0.8,
                         "mathtext.fontset": "dejavusans"})
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.4))
    fig.subplots_adjust(left=.085, right=.977, bottom=.082, top=.865,
                        hspace=.56, wspace=.21)
    fig.text(.03, .949, "Independent domains at fixed frustration",
             fontsize=17, fontweight="bold")
    fig.text(.97, .950, r"$K=0.01$", ha="right", fontsize=15)
    titles = ["a    Excess specific heat", "b    Maximum over lag",
              "c    KKT relaxation", "d    Coulomb-strain relaxation"]
    for ax, title in zip(axes.flat, titles):
        ax.set_title(title, loc="left")
        ax.grid(axis="y")
        ax.tick_params(length=3.5)
    for ax, key, label, lim in zip(axes[0], ("c_exc", "chi4_nvt_pk"),
                                   (r"$c_{\rm exc}$", r"$\chi_4^\star$"), (3.6, 32)):
        for mode, title, color, marker in [
                ("KKT", "KKT", "#154E79", "o"),
                ("Coulomb", "Coulomb strain", "#B65025", "s")]:
            r = [z for z in rows if z["mode"] == mode]
            ax.plot([z["T"] for z in r], [z[key] for z in r], label=title,
                    marker=marker, markersize=7, linewidth=2.3, markeredgecolor="white",
                    markeredgewidth=1, color=color)
        ax.set_xlim(.813, .537)
        ax.set_ylim(0, lim)
        ax.set_xticks([.80, .75, .70, .65, .60, .55])
        ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        ax.set_xlabel(r"$T/T^*$     (cooling $\rightarrow$)")
        ax.set_ylabel(label, fontsize=13)
    axes[0, 0].legend(loc="upper right", fontsize=10, handlelength=2.1)

    for ax, mode, right, ymax in zip(axes[1], ("KKT", "Coulomb"), (46, 23), (32, 12)):
        logs = np.linspace(-4., right, 501)
        for T, color, marker, ls in [(.75, "#C85A12", "o", (0, (3, 1.4))),
                                     (.65, "#00836E", "^", (0, (6, 1.8))),
                                     (.55, "#51458F", "s", "solid")]:
            record = next(r for r in rows if r["mode"] == mode and r["T"] == T)
            model = Mosaic(T, record["K"], mode=mode)
            trace = [model.at(t - model.center)["nvt"] for t in logs]
            ax.plot(logs, trace, color=color, lw=2.2, linestyle=ls, label=f"{T:.2f}")
            peak_h, peak = record["ln_t_pk_nvt"], record["chi4_nvt_pk"]
            assert max(trace) <= peak * (1 + 1.e-9)
            assert abs(model.at(peak_h - model.center)["nvt"] / peak - 1.) < 1.e-9
            ax.plot(peak_h, peak, color=color, marker=marker, ms=8, markeredgecolor="white")
        ax.set_xlim(-4, right)
        ax.set_ylim(0, ymax)
        ax.set_xlabel(r"Log lag, $\ln(t/\tau_\infty)$")
        ax.set_ylabel(r"$\chi_4(t)$", fontsize=13)
        ax.legend(loc="upper right", title=r"$T/T^*$", handlelength=2.4, fontsize=10)
    out = DATA / "mosaic_profiles.png"
    fig.savefig(out, dpi=160, facecolor="white", metadata={"Software": "Matplotlib"})
    plt.close(fig)
    print(f"Saved {out.name}")


if __name__ == "__main__":
    main()

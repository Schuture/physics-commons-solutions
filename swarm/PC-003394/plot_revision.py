"""Make the two-panel diagnostic in solution.md. Requires Matplotlib.

Use only the numerical tables and the temperature-dependent integrand.
Linear segments on the left join samples and the refined minima. No
roots or extrema are inferred from the display.
"""

from pathlib import Path
from dataclasses import replace
import json
import os
from tempfile import TemporaryDirectory

import washout
from run_revision import F2, DATA
import numpy as np
from scipy.integrate import cumulative_simpson


def load_table(name):
    return json.loads((DATA / (name + ".json")).read_text())


def plot():
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.ticker import PercentFormatter

    ink = "#162f43"
    gray = "#566779"
    teal = "#00796d"
    blue = "#215b9a"
    orange = "#b45615"
    plt.rcParams.update(
        {
            "font.size": 11,
            "axes.labelcolor": ink,
            "text.color": ink,
            "xtick.color": gray,
            "ytick.color": gray,
            "axes.edgecolor": "#91a0ab",
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.titleweight": "bold",
            "axes.titlesize": 13,
            "mathtext.fontset": "dejavusans",
        }
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.4, 4.65))
    fig.subplots_adjust(left=0.077, right=0.978, top=0.845, bottom=0.17, wspace=0.28)
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dbe3e9", linewidth=0.8)
        ax.tick_params(length=3.5, pad=5)

    a.set_title("A   Nucleation after mass matching", loc="left", pad=15)
    scans = {s["M_S"]: s for s in load_table("bounce_check")}
    a.axhline(140, color=gray, ls=(0, (4, 3)), lw=1.25)
    for M, color in [(215.0, blue), (215.5, orange), (216.0, teal)]:
        r = scans[M]
        points = sorted([(s[0], s[1]) for s in r["samples"]] + [(r["T_min"], r["B_min"])])
        t, act = np.array(points).T
        a.plot(t, act, color=color, lw=2, label=f"{M:.1f} GeV")
        a.scatter([r["T_min"]], [r["B_min"]], color=color, ec="white", lw=1, s=44, zorder=4)
        a.annotate(
            f"{r['B_min']:.1f}",
            (r["T_min"], r["B_min"]),
            xytext=(0, 7 if M != 216 else -15),
            textcoords="offset points",
            color=color,
            ha="center",
            fontsize=10,
            weight="bold",
        )
    crossing = next(r for r in load_table("central")["F2"] if r["M_S"] == 216.0)
    a.scatter(crossing["T_n"], 140, marker="D", s=40, ec="white", lw=1, color=teal, zorder=4)
    a.annotate(
        r"$T_n$" + f" = {crossing['T_n']:.2f}",
        xy=(crossing["T_n"], 140),
        xytext=(102, 121.7),
        ha="center",
        color=teal,
        arrowprops={"arrowstyle": "-", "color": teal},
        fontsize=10,
    )
    a.annotate(
        r"$B=140$",
        (67.7, 140),
        xytext=(0, 5),
        textcoords="offset points",
        color=gray,
        fontsize=10,
    )
    a.set(
        xlim=(67, 110),
        ylim=(115, 245),
        xticks=[70, 80, 90, 100, 110],
        yticks=range(120, 241, 20),
        xlabel="Temperature  (GeV)",
        ylabel=r"Bubble action $B$",
    )
    a.legend(
        loc="upper center",
        ncols=3,
        columnspacing=0.95,
        handlelength=1.45,
        handletextpad=0.45,
        fontsize=9.8,
        frameon=True,
        framealpha=1.0,
        facecolor="white",
        edgecolor="none",
    )

    b.set_title("B   Washout at the revised threshold", loc="left", pad=15)
    r = load_table("thresholds")["F2"][0]
    m = replace(F2, M_S=r["M_S"])
    tn = r["T_n"]
    d = np.linspace(0.0, 5.0, 1251)
    density = washout.integrands(m, tn - d)[0][:, 0]
    frac = cumulative_simpson(density, x=d, initial=0.0) / r["W"]["LO"]
    checks = load_table("checks")["F2"]["fraction_from_last_GeV"]
    for i in (1, 3, 5):
        if abs(frac[250 * i] - checks[str(float(i))]) > 3.0e-8:
            raise ValueError("cumulative fraction check")
    b.fill_between(d, 0, frac, color=blue, alpha=0.06)
    b.plot(d, frac, lw=2.6, color=blue)
    b.vlines(1.0, 0, frac[250], ls=(0, (2, 2)), lw=1.3, color=blue)
    b.scatter([1.0, 3.0], [frac[250], frac[750]], ec="white", lw=1, s=50, color=blue, zorder=4)
    b.annotate(
        f"{frac[250]:.1%} after 1 GeV",
        (1.0, frac[250]),
        xytext=(12, -8),
        textcoords="offset points",
        color=blue,
        weight="bold",
        fontsize=10.2,
    )
    b.annotate(
        f"{frac[750]:.1%}",
        (3.0, frac[750]),
        xytext=(-5, -22),
        ha="right",
        textcoords="offset points",
        color=blue,
        weight="bold",
        fontsize=10.2,
    )
    step = 0.7 * tn / 27
    b.axvline(step, color=orange, ls=(0, (4, 3)), lw=1.35)
    b.text(
        step + 0.10,
        0.21,
        f"Old grid step\n{step:.2f} GeV",
        fontsize=10.2,
        color=orange,
        va="bottom",
    )
    b.set(
        xlim=(0, 5),
        ylim=(0, 1.055),
        xticks=range(6),
        xlabel=r"Cooling since nucleation  $T_n-T$  (GeV)",
        ylabel=r"Accumulated fraction of $W_0$",
    )
    b.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    fig.savefig(DATA / "revision.png", dpi=175, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    with TemporaryDirectory(dir=Path(__file__).resolve().parent) as temp:
        os.environ["MPLCONFIGDIR"] = temp
        plot()

"""Plot the actual calculated rate branches, speed residuals and film outputs."""

import csv
import json
from pathlib import Path
import os
import tempfile

here = Path(__file__).resolve().parent
# Permit a clean, offline run even if the home directory is read-only.
# ruff: noqa: E402
mpl_temp = None
if __name__ == "__main__" and "MPLCONFIGDIR" not in os.environ:
    mpl_temp = tempfile.TemporaryDirectory(dir=here)
    os.environ["MPLCONFIGDIR"] = mpl_temp.name

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import ScalarFormatter, LogLocator
import numpy as np


def read_json(file):
    return json.loads((here / file).read_text())


def read_csv(file):
    with (here / file).open() as stream:
        return list(csv.DictReader(stream))


def column(rows, name):
    return np.array([float(row[name]) for row in rows])


data = read_json("prx15_digitized.json")
atoms = read_json("results_two_hop.json")
film = read_json("results_crossover.json")
comparison = read_json("results_velocity.json")
velocities = read_csv("velocity_comparison.csv")
samples = read_csv("uncertainty_samples.csv")

ink, faint = "#182939", "#536273"
teal, blue, orange, plum = "#087968", "#1967ad", "#c9491c", "#7a49a5"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.labelsize": 10.5,
        "axes.titlesize": 12.5,
        "axes.titleweight": "bold",
        "axes.titlepad": 12,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#a6b3c1",
        "axes.labelcolor": ink,
        "text.color": ink,
        "axes.axisbelow": True,
        "axes.grid": True,
        "grid.color": "#e2e8ee",
        "grid.linewidth": 0.7,
        "xtick.color": faint,
        "ytick.color": faint,
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
        "legend.fontsize": 9,
        "legend.frameon": False,
        "legend.handlelength": 2.2,
        "legend.borderaxespad": 0.35,
        "figure.dpi": 120,
        "savefig.dpi": 170,
        "mathtext.fontset": "dejavusans",
    }
)


def panel(ax, letter, title):
    ax.set_title(letter + "   " + title, loc="left")


def log_ticks_x(ax, ticks):
    ax.set_xscale("log")
    ax.set_xticks(ticks)
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.tick_params(axis="x", which="minor", length=0)


def barrier(ax):
    panel(ax, "A", "Wall channels at 300 K")
    law = comparison["ramp_comparison"]["cases"]["corrected"]["parameters"]
    row = atoms["xc_functional_table"][0]
    h = law["h"]
    lo, hi = 0.090, 0.220
    x = np.linspace(lo, hi, 700)
    y = np.linspace(h + 0.0005, hi, 700)
    uh = law["C"] + law["A"] / (y - h)
    ax.plot(x, law["lambda_full"] * law["B"] / x, color=blue, lw=2.5, label=r"Full cell  $U_b$")
    ax.plot(y, law["lambda_half"] * uh, color=orange, lw=2.5, label=r"Half cell  $0.5\,U_h$")
    ax.plot(y, uh, ls="--", color=faint, lw=1.5, label=r"Unscaled  $U_h$")
    ax.axvline(h, ymin=0.23, ls=":", lw=1.2, color=faint)
    ax.text(
        h - 0.002,
        1.63,
        r"$h$ = " + f"{h:.4f}",
        fontsize=9,
        color=faint,
        ha="right",
        va="center",
        rotation=90,
    )
    for index, key, xy in [
        (0, "equal_rate_roots_MVcm", (0.154, 2.52)),
        (1, "bare_barrier_roots_MVcm", (0.174, 1.93)),
    ]:
        e = row[key][0]
        z = law["B"] / e
        ax.scatter([e], [z], s=42, zorder=10, facecolor="white", edgecolor=ink, lw=1.5)
        ax.annotate(
            ("Equal rates" if index == 0 else "Equal barriers") + f"\n{e:.4f}",
            (e, z),
            xytext=xy,
            fontsize=9.0,
            ha="left",
            arrowprops=dict(arrowstyle="-", color=ink, lw=0.9, shrinkB=5),
        )
    ax.set(
        xlim=(lo, hi), ylim=(0.3, 3.08), xlabel="[001] field (MV/cm)", ylabel="Barrier term (eV)"
    )
    ax.text(
        0.975,
        0.95,
        r"$\Delta\sigma=0.14$ meV/Å$^2$",
        transform=ax.transAxes,
        ha="right",
        va="top",
        color=faint,
    )
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, -0.002), ncol=1, fontsize=8.5)


def md(ax):
    panel(ax, "B", "Direct test against Fig. 5c")
    colors = ["#184c91", "#0c77a4", "#18806b", "#a77a13", "#ca5520", "#903c74"]
    handles = []
    for t, color in zip(sorted({int(float(r["T_K"])) for r in velocities}), colors):
        series = sorted(
            [r for r in velocities if float(r["T_K"]) == t], key=lambda r: float(r["E_MVcm"])
        )
        x = column(series, "E_MVcm")
        ax.plot(x, column(series, "v_MD_m_s"), "o", ms=4.8, mfc="white", mew=1.35, color=color)
        ax.plot(x, column(series, "corrected"), "-", marker=".", ms=4, lw=1.65, color=color)
        handles.append(Line2D([], [], color=color, lw=2, label=f"{t} K"))
    ax.text(0.409, 517, "MD points", fontsize=10, color=ink, fontweight="bold")
    ax.text(0.409, 270, "Transferred barrier", fontsize=10, color=ink, fontweight="bold")
    ax.set(
        xlim=(0.406, 0.495), ylim=(45, 618), xlabel="[001] field (MV/cm)", ylabel="Wall speed (m/s)"
    )
    ax.legend(
        handles=handles,
        loc="upper left",
        ncol=3,
        bbox_to_anchor=(0.0, 1.008),
        columnspacing=1.35,
        handlelength=1.3,
        fontsize=8.7,
    )
    ax.set_xticks(np.arange(0.41, 0.50, 0.02))


def boundary(ax):
    panel(ax, "C", "Equal contributions at 1 kHz")
    pb = film["phase_boundary_d_vs_rho"]
    d = column(pb, "d_nm")
    for k, c, style, marker, label in [
        ("PRX6e_0p14", teal, "-", "o", "0.14"),
        ("PRX5b_0p26", orange, "--", "^", "0.26"),
        ("SCAN_0p80", plum, "-.", "D", "0.80"),
        ("PBE_2p20", blue, ":", "s", "2.20 and 3.50"),
    ]:
        ax.plot(
            d,
            column(pb, k),
            marker=marker,
            ms=4.8,
            lw=1.9,
            ls=style,
            color=c,
            mfc="white",
            mew=1.2,
            label=label,
        )
    log_ticks_x(ax, [5, 10, 20, 40, 60, 100])
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(LogLocator(base=10))
    ax.set(
        xlim=(4.5, 110.0),
        ylim=(3.0, 3.0e5),
        xlabel="Film thickness (nm)",
        ylabel=r"Equal-contribution density $\rho_c$ (m$^{-1}$)",
    )
    ax.legend(
        title=r"$\Delta\sigma$ (meV/Å$^2$)",
        loc="upper left",
        ncol=1,
        title_fontsize=9.0,
        columnspacing=0.8,
    )
    ax.text(22.0, 4.0e4, "Wall growth", ha="center", fontsize=9, color=faint)
    ax.text(52.0, 9.5, "Fresh domains", ha="center", fontsize=9, color=faint)


def sweep(ax):
    panel(ax, "D", "Frequency sweep at 60 nm")
    fs = film["kai_frequency_sweep"]
    f = column(fs, "f_Hz")
    for k, color, s, m, label in [
        ("PRX6e", teal, "-", "o", "0.14"),
        ("PRX5b", orange, "--", "^", "0.26"),
        ("SCAN", plum, "-.", "D", "0.80 and 2.20"),
        ("PRX_mu2", faint, ":", "s", r"Empirical $\mu=2$"),
    ]:
        ax.semilogx(
            f,
            column(fs, k + "_001"),
            ls=s,
            color=color,
            lw=2.1,
            marker=m,
            ms=5,
            mfc="white",
            mew=1.2,
            label=label,
        )
    ax.plot(f[-2:], column(fs, "SCAN_G_001")[-2:], ":", lw=1.4, color=plum)
    ax.scatter(f[-1], fs[-1]["SCAN_G_001"], marker="+", s=52, color=plum)
    ax.annotate(
        "Walls only",
        xy=(f[-1], fs[-1]["SCAN_G_001"]),
        xytext=(4.0e5, 0.681),
        arrowprops=dict(arrowstyle="-", color=plum, shrinkB=5, lw=0.8),
        color=plum,
        fontsize=9,
        ha="right",
        va="center",
    )
    ax.legend(title=r"$\Delta\sigma$ (meV/Å$^2$)", title_fontsize=9, loc="upper left")
    ax.set(
        xlim=(0.7, 1.6e7),
        ylim=(0.068, 0.739),
        xlabel="Ramp frequency (Hz)",
        ylabel=r"[001] half-reversal field $E_c$ (MV/cm)",
    )
    ax.text(
        0.98,
        0.035,
        r"$\rho=10^8$ m$^{-1}$",
        ha="right",
        va="bottom",
        transform=ax.transAxes,
        color=faint,
    )


def fits(ax):
    panel(ax, "A", "Two barrier fits")
    a = atoms["audit_prx15"]
    red = a["fig6e_models"]["A/(E-Eth)+C"]["params"]
    for key, marker, col, label in [
        ("blue", "s", blue, "No penalty"),
        ("red", "o", orange, "With penalty"),
    ]:
        x, y = np.array(data["dw_lgd_e_" + key + "_dots"]).T
        ax.plot(x, y, marker, color=col, ms=5, mfc="white", mew=1.4, zorder=5, label=label)
        xx = np.linspace(min(x), max(x), 200)
        pred = (
            a["fig6e_blue_A_eVMVcm"] * xx
            if key == "blue"
            else red["C"] + red["A"] / (1.0 / xx - red["Eth_MVcm"])
        )
        ax.plot(xx, pred, color=col, lw=1.65)
    ax.set(xlabel=r"Inverse field (cm/MV)", ylabel="Fig. 6e barrier (eV)")
    ax.legend(loc="upper left")


def thickness(ax):
    panel(ax, "B", "Fresh-only thickness test")
    for i, key in enumerate(
        [
            "sd_lgd_d_HZO_this_work",
            "sd_lgd_d_La_HfO2_red_sq",
            "sd_lgd_d_HZO_YSZ_Si_orange",
            "sd_lgd_d_La_HZO_STO_green",
            "superlattice_hfo2_zro2_3uc",
        ]
    ):
        x, y = np.array(data[key]).T
        ax.plot(
            x,
            y,
            "o" if i != 4 else "s",
            ms=4.5,
            color=ink,
            mfc="white",
            mew=1.2,
            label="19 film points" if i == 0 else ("2 superlattices" if i == 4 else None),
            zorder=5,
        )
    rows = film["thickness_predictions"]
    for k, col, ls, lab in [("ls0pm", blue, "-", r"$l_s=0$"), ("ls2pm", teal, "--", r"$l_s=2$ pm")]:
        ax.plot(
            column(rows, "d_nm"),
            column(rows, "KG_UM_DFT18p8_" + k + "_Ec111"),
            lw=1.9,
            ls=ls,
            color=col,
            label=lab,
        )
    log_ticks_x(ax, [5, 10, 20, 40, 60])
    ax.set(xlabel="Film thickness (nm)", ylabel="(111) normal field (MV/cm)", ylim=(0.6, 4.4))
    ax.legend(loc="upper right", fontsize=8.5)


def cdf(ax):
    panel(ax, "C", "400 paired input draws")
    for k, col, ls, lab in [
        ("Ec_G_001", plum, "--", "Walls only"),
        ("Ec_001", teal, "-", "Combined"),
    ]:
        x = np.sort(column(samples, k))
        ax.step(
            x, np.arange(1, len(x) + 1) / len(x), where="post", lw=1.8, color=col, ls=ls, label=lab
        )
    q = film["uncertainty_60nm_1kHz"]
    ax.axvspan(q["p05_001_MVcm"], q["p95_001_MVcm"], color=teal, alpha=0.08)
    ax.plot([q["median_001_MVcm"]], [0.5], "o", color=teal, ms=5)
    ax.text(
        q["median_001_MVcm"] + 0.05,
        0.46,
        f"Median {q['median_001_MVcm']:.3f}",
        color=teal,
        fontsize=9.0,
    )
    ax.set(xlabel=r"[001] $E_c$ (MV/cm)", ylabel="Cumulative fraction", ylim=(0, 1.05))
    ax.legend(loc="lower right")


def main():
    fig, axs = plt.subplots(2, 2, figsize=(11.6, 8.55), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.14, h_pad=0.12, wspace=0.07, hspace=0.07)
    for ax, draw in zip(axs.flat, [barrier, md, boundary, sweep]):
        draw(ax)
    fig.savefig(here / "fig_pc002639_summary.png")
    plt.close(fig)
    fig, axs = plt.subplots(1, 3, figsize=(13.9, 4.05), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.08, h_pad=0.09, wspace=0.04)
    for ax, draw in zip(axs, [fits, thickness, cdf]):
        draw(ax)
    fig.savefig(here / "fig_pc002639_checks.png")
    plt.close(fig)
    print("Saved summary and checks plots.")


if __name__ == "__main__":
    try:
        main()
    finally:
        if mpl_temp is not None:
            mpl_temp.cleanup()

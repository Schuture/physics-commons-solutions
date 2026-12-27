#!/usr/bin/env python3
"""Draw the revised summary from the numerical records, without fitting curves."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
INK = "#152d42"
NAVY = "#175888"
OCHRE = "#ad4a0c"
TEAL = "#00796e"
MUTED = "#546677"


def load(name):
    return json.loads((ROOT / name).read_text())


def setup(ax, title, subtitle, xlabel, ylabel, unit=True):
    ax.set_title(title, loc="left", fontweight="bold", fontsize=14, pad=27, color=INK)
    ax.text(0., 1.025, subtitle, transform=ax.transAxes, color=MUTED, fontsize=10.5,
            va="bottom")
    ax.set_axisbelow(True)
    ax.grid(axis="y", lw=.8, color="#dfe6ec")
    for pos in ("right", "top"):
        ax.spines[pos].set_visible(False)
    for pos in ("bottom", "left"):
        ax.spines[pos].set_color("#b1bdc6")
    ax.tick_params(length=3, width=.75, colors=MUTED, labelsize=10)
    ax.set_xlabel(xlabel, color=INK, labelpad=6)
    ax.set_ylabel(ylabel, color=INK, labelpad=6)
    if unit:
        ax.axhline(1, color=MUTED, lw=1.15, ls=(0, (4, 3)), zorder=1)


def legend(ax, where="best", **kw):
    ax.legend(loc=where, fontsize=9.5, facecolor="white", edgecolor="none",
              framealpha=.94, borderaxespad=.35, labelcolor=INK, **kw)


def layer_plot(ax, table):
    setup(ax, "a   Layer comparison", "0.1 K, constant coupling, cap of 180",
          "Layer number", r"$\mu_Z$")
    ns = [r["n"] for r in table]
    selected = [r["g0"]["1"]["mu_Z"] for r in table]
    single = [load(f"grid/n_{n}.json")["summary"]["mu_Z"]["single"]["value"] for n in ns]
    ax.scatter(ns, selected, s=55, color=NAVY, edgecolors="white", linewidth=.7, zorder=4,
               label=r"Static selections ($m=+1$)")
    ax.scatter(ns, single, s=40, facecolors="none", edgecolors=TEAL, marker="s",
               linewidth=1.5, zorder=5, label="Best with one crossing per ray")
    j = np.argmax(selected)
    ax.annotate(f"{selected[j]:.3f} at n = {ns[j]}", (ns[j], selected[j]), (-8, 9),
                textcoords="offset points", ha="center", fontsize=10, color=NAVY,
                weight="semibold")
    ax.set_xticks(ns)
    ax.set(xlim=(3.5, 20.5), ylim=(0, 2.06))
    ax.set_yticks([0., .5, 1., 1.5, 2.])
    legend(ax, "upper right")


def temperature_plot(ax, data):
    setup(ax, "b   Temperature crossings", "Same band state at each temperature, cap of 280",
          "Temperature (K)", r"$\mu_Z$ at $g_0$, $m=+1$")
    for n, color, marker in ((9, NAVY, "o"), (8, OCHRE, "s"), (12, MUTED, "^")):
        r = data["audit"] if n == 12 else next(a for a in data["table"] if a["n"] == n)
        pts = sorted(r["temperatures"] + r["extra_temperatures"], key=lambda p: p["T_K"])
        lab = f"n = {n}" if n != 12 else "n = 12, lower-field check"
        ax.plot([p["T_K"] for p in pts], [p["mu_Z"] for p in pts], color=color, lw=1.6,
                label=lab)
        ax.scatter([p["T_K"] for p in r["temperatures"]],
                   [p["mu_Z"] for p in r["temperatures"]], s=28, marker=marker, color=color,
                   zorder=3, edgecolors="white", linewidth=.55)
        if r["crossing"]:
            tc = r["crossing"]["log_interpolated_K"]
            ax.plot(tc, 1, "o", markerfacecolor="white", markeredgecolor=color,
                    markeredgewidth=1.6, ms=7, zorder=5)
            ax.annotate(f"{tc:.2f} K", (tc, 1.), xytext=(-4, 21 if n == 9 else -20),
                        textcoords="offset points", ha="right", fontsize=10, color=color)
    ax.set_xscale("log")
    ax.set_xticks([.05, .1, .2, .5, 1., 2.], ["0.05", "0.1", "0.2", "0.5", "1", "2"])
    ax.minorticks_off()
    ax.set(xlim=(.045, 2.25), ylim=(0., 2.06))
    ax.set_yticks([0., .5, 1., 1.5, 2.])
    legend(ax, "upper right", ncol=1, handlelength=1.4)


def density_plot(ax):
    setup(ax, "c   Beyond the old density endpoint",
          r"$D_0=1.0$ V/nm, 0.1 K, wide radial mesh, cap of 180",
          r"Density ($10^{12}$ cm$^{-2}$)", r"$\mu_Z$ at $g_0$, $m=+1$")
    top = 0
    for n, color, symbol in ((12, NAVY, "o"), (16, OCHRE, "s"), (20, TEAL, "^")):
        rows = load(f"density_{n}.json")["rows"]
        extra = load(f"local_{n}.json")["extra"]
        merged = sorted(rows + extra, key=lambda r: r["ne"])
        x = [r["ne"] for r in merged]
        y = [r["g0"]["1"]["mu_Z"] for r in merged]
        ax.plot(x, y, lw=1.35, color=color, marker=symbol, markersize=4.6, mew=.4,
                markeredgecolor="white", label=f"n = {n}")
        top = max(top, *y)
    ax.set_xlim(2.065, 3.13)
    ax.set_xticks([2.1, 2.3, 2.5, 2.7, 2.9, 3.1])
    ax.set_ylim(-.025, max(1.6, top * 1.19))
    legend(ax, "upper right", handlelength=1.6)


def surface_plot(ax):
    setup(ax, "d   Fixed gates and two couplings",
          r"$D_0=1.0$ V/nm, $n_e=0.85\times10^{12}$ cm$^{-2}$",
          "Layer number", r"Static $\lambda_0$", unit=False)
    groups = load("results_n20_surface_clean.json")["surface_limit_clean"]
    seq = next(g["seq"] for g in groups if g["ne"] == .85)
    ns = [r["n"] for r in seq]
    for field, label, marker, ls, color in (
            ("lam0_g0", r"Constant $g_0$", "o", "-", NAVY),
            ("lam0_4g_n", r"Imposed $4g_0/n$", "s", "--", OCHRE)):
        y = [r[field] for r in seq]
        ax.plot(ns, y, color=color, ls=ls, marker=marker, lw=1.8, markersize=6.5,
                markeredgecolor="white", markeredgewidth=.7, label=label)
        ax.annotate(f"{y[-1]:.3f}", (ns[-1], y[-1]), xytext=(0, 9),
                    textcoords="offset points", color=color, ha="center", fontsize=10)
    ax.set_xticks(ns)
    ax.set(xlim=(6, 42.3), ylim=(-.005, .625))
    legend(ax, "upper right")


def pocket_figure(data):
    """Direct occupied-region plots on the fine grid of pocket_check.py."""
    from pocket_check import energy_grid
    states = [next(r for r in data["table"] if r["n"] == n) for n in (6, 9)]
    states.append(data["audit"])
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.6), sharey=True)
    fig.subplots_adjust(left=.065, right=.99, bottom=.14, top=.84, wspace=.13)
    for i, (ax, row) in enumerate(zip(axes, states)):
        r, th, e, _, _ = energy_grid(row["hartree"])
        # Close the angular seam. The winding is plotted in Cartesian k.
        k = r[:, None]*np.exp(1j*np.r_[th, 2*np.pi][None, :])
        z = np.column_stack((e, e[:, 0]))
        ax.contourf(k.real, k.imag, z, levels=[z.min()-1., 0.], colors=["#99d6cc"])
        ax.contour(k.real, k.imag, z, levels=[0.], colors=[NAVY], linewidths=1.3)
        ax.set_aspect("equal")
        ax.set(xlim=(-.67, .67), ylim=(-.67, .67))
        ax.set_xlabel(r"$k_x$ (nm$^{-1}$)", color=INK)
        if not i:
            ax.set_ylabel(r"$k_y$ (nm$^{-1}$)", color=INK)
        ax.set_xticks([-.6, -.3, 0., .3, .6])
        ax.set_yticks([-.6, -.3, 0., .3, .6])
        ax.tick_params(length=3, colors=MUTED, labelsize=10)
        for spine in ax.spines.values():
            spine.set_color("#b1bdc6")
        ax.set_title(f"{row['n']} layers", loc="left", pad=26, color=INK,
                     fontsize=14, fontweight="bold")
        ax.text(0., 1.025, rf"$D_0={row['D0']:.1f},\ n_e={row['ne']:.2f}$",
                transform=ax.transAxes, va="bottom", color=MUTED, fontsize=11)
    fig.savefig(ROOT / "pockets_PC013944.png", dpi=145, bbox_inches="tight", pad_inches=.15)
    plt.close(fig)


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
                         "axes.labelsize": 11.5, "figure.facecolor": "white"})
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.6))
    fig.subplots_adjust(left=.078, right=.978, top=.88, bottom=.09,
                        wspace=.23, hspace=.55)
    data = load("results_review.json")
    layer_plot(axes[0, 0], data["table"])
    temperature_plot(axes[0, 1], data)
    density_plot(axes[1, 0])
    surface_plot(axes[1, 1])
    fig.savefig(ROOT / "summary_PC013944.png", dpi=180, bbox_inches="tight", pad_inches=.18)
    plt.close(fig)
    pocket_figure(data)


if __name__ == "__main__":
    main()

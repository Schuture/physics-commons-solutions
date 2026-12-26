"""Plot the equilibrium reference and sampled transport results for PC-003452."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "data" / "phase_diagrams.json").read_text())
REFERENCE = json.loads((HERE / "data" / "eq49_comparison.json").read_text())
CONTROLS = json.loads((HERE / "data" / "slab_checks.json").read_text())
OUTPUT = HERE / "figs"
OUTPUT.mkdir(exist_ok=True)
INK, BLUE, TEAL, GOLD, RED = "#172c43", "#21659b", "#057769", "#a56304", "#b34131"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": "#abbbc3",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "xtick.color": INK,
        "ytick.color": INK,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 13,
        "axes.titlesize": 12,
        "axes.labelpad": 7,
        "lines.linewidth": 2.1,
        "legend.fontsize": 9,
        "legend.frameon": True,
        "legend.facecolor": "white",
        "legend.framealpha": 1.0,
        "legend.edgecolor": "none",
        "savefig.dpi": 180,
        "savefig.facecolor": "white",
    }
)


def axes_labels(ax, y, xmax=100):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dbe4e9", lw=0.75)
    ax.set_xlabel("Binding energy (kJ/mol)")
    ax.set_ylabel(y)
    ax.set_xlim(0, xmax)


def equilibrium(ax):
    ax.set_title("A   Equilibrium delay at 300 K")
    axes_labels(ax, "Fraction of maximum excess delay")
    rt = REFERENCE["R_J_per_mol_K"] * REFERENCE["T_K"] / 1000
    energies = np.linspace(20.0, 55.0, 701)
    for key, label, color, style, offset in [
        ("Part_II_precharge", "Díaz et al., pre-charge occupancy", BLUE, "-", -16),
        ("slab_steady_state", "Slab, steady occupancy", RED, "--", 16),
    ]:
        row = REFERENCE[key]
        optimum = row["Eb_formula_kJ_mol"]
        z = np.exp((energies - optimum) / rt)
        ax.plot(energies, 4 * z / (1 + z) ** 2, ls=style, color=color, label=label)
        for trial in row["trials_then_stationary_point"][:3]:
            ax.scatter(
                trial["Eb_kJ_mol"],
                trial["fraction_of_max_excess_retardation"],
                s=36,
                facecolor="white",
                edgecolor=color,
                lw=1.5,
                zorder=4,
            )
        ax.annotate(
            f"{optimum:.2f}",
            (optimum, 1.0),
            xytext=(offset, 9),
            ha="center",
            textcoords="offset points",
            color=color,
            weight="bold",
        )
    ax.set(xlim=(20, 55), ylim=(-0.015, 1.16), yticks=np.arange(0, 1.1, 0.2))
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.38), ncol=1)


def charging(ax):
    ax.set_title("B   Mid-plane charging after wall arrival")
    axes_labels(ax, r"Lattice hydrogen $C_L / C_{\rm env}$")
    a = DATA["exp1_benign_buffering"]
    ax.axvline(a["Eb_buf_exact_kJ"], color="#637381", ls=":", lw=1.5)
    for t, color, style in [
        (19.5, RED, "-"),
        (20.5, BLUE, "-"),
        (22.0, TEAL, "--"),
        (25.0, GOLD, "-."),
    ]:
        row = a["curves_snapshot"][f"t_{t}"]
        x, y = row["Eb_kJ"], row["cL_mid"]
        j = int(np.argmin(y))
        ax.plot(x, y, ls=style, color=color, label=rf"$t/\tau_D={t:g}$")
        ax.scatter(x[j], y[j], color=color, s=30, zorder=5)
        ax.annotate(
            f"{x[j]:g}",
            (x[j], y[j]),
            ha="center",
            color=color,
            weight="bold",
            xytext=(0, -16),
            textcoords="offset points",
        )
    ax.set(xlim=(28, 65), ylim=(0.765, 1.012), yticks=np.arange(0.8, 1.01, 0.05))
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.38), ncol=2)


def figure1():
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.0, 4.95))
    fig.subplots_adjust(left=0.07, right=0.978, bottom=0.29, top=0.895, wspace=0.24)
    equilibrium(left)
    charging(right)
    fig.savefig(OUTPUT / "fig1_benign_buffering.png", bbox_inches="tight", pad_inches=0.17)
    plt.close(fig)


def weight_map(ax):
    b = DATA["exp2_trap_damage"]
    t, w = b["t_facs"], b["wTs"]
    colors = {"Eb100": "#afcce1", "interior": "#08735e", "Eb0": "#efc57e"}
    cells = np.full((len(w), len(t)), np.nan)
    for row in b["grid"]:
        cells[w.index(row["wT"]), t.index(row["t_over_tauD"])] = list(colors).index(row["phase"])
    assert np.isfinite(cells).all()
    ax.pcolormesh(
        np.arange(len(t) + 1) - 0.5,
        np.arange(len(w) + 1) - 0.5,
        cells,
        cmap=ListedColormap(list(colors.values())),
        edgecolors="white",
        linewidth=0.4,
        vmin=-0.5,
        vmax=2.5,
    )
    ax.set_xticks(range(len(t)), [f"{s:g}" for s in t], rotation=50, ha="right")
    ax.set_yticks(range(len(w)), [f"{v:g}" for v in w], fontsize=8)
    ax.set_xlabel(r"Sampled time $t/\tau_D$")
    ax.set_ylabel(r"Direct damage weight $w_T$")
    ax.set_title("A   Which energies reduce damage?")
    ax.legend(
        handles=[
            Patch(facecolor=c, label=label)
            for c, label in zip(
                colors.values(), ("100 kJ/mol", "Interior", "0 kJ/mol"), strict=True
            )
        ],
        ncol=3,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.33),
        columnspacing=1.3,
    )


def weighted_damage(ax):
    ax.set_title(r"B   Mid-plane damage at $t=10\tau_D$")
    axes_labels(ax, r"$(C_L+w_T C_T)/C_{\rm env}$")
    b = DATA["exp2_trap_damage"]
    i = b["t_facs"].index(10.0)
    e = b["Eb_kJ"]
    lattice, theta = np.asarray(b["cL_mid_by_time"][i]), np.asarray(b["th_mid_by_time"][i])
    for w, color, style in [
        (0.004, BLUE, ":"),
        (0.01, TEAL, "-"),
        (0.02, GOLD, "-"),
        (0.025, RED, "--"),
    ]:
        values = lattice + w * b["R"] * theta
        ax.plot(e, values, color=color, ls=style, label=rf"$w_T={w:g}$")
        j = int(values.argmin())
        if min(values[0], values[-1]) - values[j] > b["margin"]:
            ax.scatter(e[j], values[j], s=30, color=color, zorder=5)
            ax.annotate(
                f"{e[j]:g}",
                (e[j], values[j]),
                ha="center",
                xytext=(5, -15),
                bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.2},
                textcoords="offset points",
                color=color,
                weight="bold",
            )
    ax.set_ylim(0.37, 1.32)
    ax.legend(loc="upper center", ncol=2, bbox_to_anchor=(0.5, -0.23))


def release(ax):
    ax.set_title("C   Lattice hydrogen during degassing")
    axes_labels(ax, r"Back cell $C_L / C_{\rm env}$")
    rows = DATA["exp3_kinetics_degas"]["degas_retention"]
    for row, color, style in zip(
        [r for r in rows if r["kappa_per_s"] == 1.68e8],
        [BLUE, TEAL, RED],
        ["-", "--", "-."],
        strict=True,
    ):
        t = row["t_degas_over_tauD"]
        ax.plot(row["Eb_kJ"], row["cL_back"], label=rf"$t/\tau_D={t:g}$", color=color, ls=style)
        e, v = row["cL_worst_Eb_kJ"], row["cL_worst"]
        ax.scatter(e, v, s=28, color=color, zorder=4)
        ax.annotate(
            f"{e:g}",
            (e, v),
            xytext=(-6, 11) if t == 100 else (9, 3),
            ha="right" if t == 100 else "left",
            textcoords="offset points",
            color=color,
            weight="bold",
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.2},
        )
    ax.set_ylim(-0.022, 1.06)
    ax.legend(loc="upper right")


def matched_capture(ax):
    """Compare two sampled energies at fixed rate, point and elapsed time."""
    ax.set_title(r"D   Fixed capture rate at $t=20.5\tau_D$")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dbe4e9", lw=0.75)
    ax.set_ylabel(r"Mid-plane $C_L / C_{\rm env}$")
    row = CONTROLS["runs"][-1]
    time = CONTROLS["times_over_tauD"].index(20.5)
    width = 0.32
    for energy, offset, color in [(43, -width * 0.55, TEAL), (100, width * 0.55, BLUE)]:
        values = [
            next(r for r in row[key] if r["Eb_kJ_mol"] == energy)["cL_mid"][time]
            for key in ("ingress", "degas")
        ]
        x = np.array([0, 1]) + offset
        bars = ax.bar(x, values, width, color=color, label=f"{energy} kJ/mol")
        labels = []
        for value in values:
            if value > 1e-3:
                labels.append(f"{value:.4f}")
            else:
                mantissa, exponent = f"{value:.2e}".split("e")
                labels.append(rf"${mantissa}\times 10^{{{int(exponent)}}}$")
        ax.bar_label(bars, labels, padding=5, fontsize=9, color=color)
    ax.set_xticks([0, 1], ["Charging", "Degassing"])
    ax.set(xlim=(-0.5, 1.5), ylim=(0, 1.14))
    ax.legend(loc="upper right", bbox_to_anchor=(0.98, 0.93))


def figure2():
    fig, axs = plt.subplots(2, 2, figsize=(11.4, 8.3))
    fig.subplots_adjust(left=0.08, right=0.97, wspace=0.24, top=0.94, bottom=0.083, hspace=0.77)
    weight_map(axs[0, 0])
    weighted_damage(axs[0, 1])
    release(axs[1, 0])
    matched_capture(axs[1, 1])
    fig.savefig(OUTPUT / "fig2_phase_and_capture.png", bbox_inches="tight", pad_inches=0.17)
    plt.close(fig)


if __name__ == "__main__":
    figure1()
    figure2()
    print("Rebuilt both figures from the tabulated results.")

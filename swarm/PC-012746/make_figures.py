"""Render diagnostic figures from the supplied JSON, with no additional solves."""

from __future__ import annotations

import json
from pathlib import Path
import os
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
FIGS = HERE / "figs"
FIGS.mkdir(exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(Path(".tmp").resolve() / "mpl"))
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

NAVY = "#173955"
TEAL = "#007B77"
ORANGE = "#BC5227"
PURPLE = "#704F98"
BLUE = "#3572AD"
GOLD = "#B88713"
GREY = "#627483"
LIGHT = "#DCEBED"
COLORS = [NAVY, TEAL, ORANGE, PURPLE, BLUE, GOLD]
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.labelcolor": NAVY,
        "axes.edgecolor": "#ACBAC5",
        "axes.titlecolor": NAVY,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 9,
        "axes.prop_cycle": plt.cycler(color=COLORS),
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.axisbelow": True,
        "axes.grid": True,
        "grid.color": "#E1E7EB",
        "grid.linewidth": 0.65,
        "grid.alpha": 0.8,
        "xtick.color": "#476071",
        "ytick.color": "#476071",
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "text.color": NAVY,
        "lines.linewidth": 1.8,
        "lines.markersize": 4.6,
        "legend.fontsize": 8,
        "legend.frameon": True,
        "legend.framealpha": 0.93,
        "legend.edgecolor": "none",
        "legend.handlelength": 2.3,
        "legend.borderaxespad": 0.3,
        "legend.columnspacing": 1.2,
        "axes.unicode_minus": True,
        "mathtext.fontset": "dejavusans",
    }
)
J = "Current density (mA cm⁻²)"
FLUX = "mmol m⁻² s⁻¹"
VOL = "µL cm⁻²"


def load(name):
    return json.loads((DATA / (name + ".json")).read_text())


def finish(fig, name):
    fig.savefig(FIGS / (name + ".png"), dpi=180, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


def zero(ax):
    ax.axhline(0.0, color="#6B7F8C", lw=1.0, zorder=1)


def time_axis(ax, start=1e-6, end=300):
    ax.set(xscale="log", xlim=(start, end), xlabel="Time since current step (s)")
    ticks = [
        (1e-6, "10⁻⁶"),
        (1e-4, "10⁻⁴"),
        (0.001, "10⁻³"),
        (0.01, "0.01"),
        (0.1, "0.1"),
        (1.0, "1"),
        (10.0, "10"),
        (100.0, "100"),
    ]
    if start >= 0.1:
        ticks.append((300.0, "300"))
    x, labels = zip(*[(value, label) for value, label in ticks if start <= value <= end])
    ax.set_xticks(x, labels)


def fig1_steady():
    v = load("validation_steady")
    checks = load("crossing_check")
    fig, a = plt.subplots(2, 2, figsize=(10.8, 7.2), layout="constrained")
    old = [r for r in v["hydrated_50um"]["rows"] if r["ok"]]
    for j, (axis, key, low, left, right, factor) in enumerate(
        [
            (a[0, 0], "F_w_an_mmol", 50, 50, 60, 1.0),
            (a[0, 1], "net_cons_over_stoich", 100, 120, 130, 100.0),
        ]
    ):
        zero(axis)
        axis.axvspan(left, right, color=LIGHT, zorder=-1)
        axis.axvline(130, color=ORANGE, ls="--", lw=1.25)
        for k, color, marker, ls in [(0, BLUE, "s", "--"), (2, TEAL, "o", "-")]:
            r = checks["runs"][k]
            rows = [h for h in r["holds"] if h["i_mA_cm2"] >= low]
            axis.plot(
                [x["i_mA_cm2"] for x in rows],
                [x["at"]["2400s"][key] * factor for x in rows],
                color=color,
                marker=marker,
                ls=ls,
                ms=4.0,
                label="2400 s, " + str(tuple(r["grid"])),
            )
        samples = [r for r in old if low <= r["i_mA_cm2"] <= 140]
        axis.plot(
            [r["i_mA_cm2"] for r in samples],
            [r[key] * factor for r in samples],
            ls="none",
            marker="D",
            mfc="white",
            mew=1.4,
            color=NAVY,
            ms=5,
            label="Original 300 s sweep",
        )
        axis.set(xlim=(low - 2, 142), xlabel=J)
        axis.set_xticks(list(range(low, 141, 10)))
        axis.text(
            130,
            0.97,
            " Heydari ≈130",
            color=ORANGE,
            fontsize=8,
            ha="right",
            va="top",
            transform=axis.get_xaxis_transform(),
            bbox=dict(facecolor="white", alpha=0.86, edgecolor="none", pad=1.7),
        )
        if j == 0:
            axis.set(
                title="(a)  Anode reversal between 50 and 60",
                ylabel=f"Anode flux ({FLUX})",
                ylim=(-0.15, 0.69),
            )
            axis.legend(loc="upper left")
        else:
            axis.set(
                title="(b)  Net balance between 120 and 130",
                ylabel="Flux difference / demand (%)",
                ylim=(-1.82, 0.63),
            )
            axis.legend(loc="lower right")
    for k, col, label, line in [
        ("hydrated_20um", PURPLE, "20 µm", "-."),
        ("hydrated_50um", TEAL, "50 µm", "-"),
        ("hydrated_80um", NAVY, "80 µm", "--"),
    ]:
        r = [x for x in v[k]["rows"] if x["ok"]]
        for ax, field in zip(a[1], ["V_cell", "s_CL_avg"]):
            ax.plot(
                [x["i_mA_cm2"] for x in r],
                [x[field] for x in r],
                marker="o",
                color=col,
                ls=line,
                label=label,
            )
    a[1, 0].set(title="(c)  Hydrated membranes, 300 s holds", ylabel="Cell voltage (V)", xlabel=J)
    a[1, 1].set(title="(d)  CL liquid saturation, 300 s holds", ylabel="CL cell mean", xlabel=J)
    for ax in a[1]:
        ax.legend()
    finish(fig, "fig1_steady_validation")


def fig2_transients_steps():
    step = load("step_budget")["held_step"]
    tr = step["up_trace"]
    t = np.array(tr["t_s"])
    fig, a = plt.subplots(3, 2, figsize=(10.8, 10.0), layout="constrained")
    fig.suptitle(
        "Hydrated 50 µm AEM     |     900 s at 0.01 mA cm⁻² followed by 300 s at 200 mA cm⁻²",
        fontsize=11.5,
        fontweight="bold",
        color=NAVY,
    )
    for ax, panel, series in [
        (
            a[0, 0],
            "(a)  Boundary fluxes",
            [
                ("F_an", "Total at anode", NAVY, "-"),
                ("EOD_an", "Drag from input", ORANGE, "--"),
                ("diff_an", "Diffusion", TEAL, "-"),
                ("F_CH", "To channel", PURPLE, ":"),
            ],
        ),
        (
            a[0, 1],
            "(b)  Water sources and storage",
            [
                ("reaction", "Net reactions", TEAL, "-"),
                ("R5", "R5", BLUE, ":"),
                ("rate_MEA", "MEA storage rate", NAVY, "-"),
                ("CT", "Charge transfer", ORANGE, "--"),
            ],
        ),
    ]:
        zero(ax)
        for k, name, color, ls in series:
            ax.plot(t[1:], tr[k][1:], color=color, ls=ls, label=name, lw=2.0)
        ax.axvline(0.001, color=GREY, lw=1.0, ls="--")
        ax.text(0.001, 24.6, "1 ms", color=GREY, ha="center", fontsize=8)
        ax.set(title=panel, ylabel=FLUX, ylim=(-37.0, 28.0))
        time_axis(ax)
        ax.legend(ncol=2, loc="lower center")
    # Plot genuine cell-centered profiles in the three materials. In the
    # AEM subtract the pre-step local value so that the tiny change is visible.
    nm, nc, nd = step["grid"]
    xf = np.array(step["cell_faces_um"])
    x = (xf[1:] + xf[:-1]) / 2.0
    layers = [
        (a[1, 0], x[:nm], "lambda_M", "(c)  Membrane hydration change", "Δλ × 10⁴"),
        (a[1, 1], x[nm : nm + nc], "s_CL", "(d)  Catalyst layer", "Liquid saturation"),
        (a[2, 0], x[nm + nc :], "s_DM", "(e)  Diffusion medium", "Liquid saturation"),
    ]
    for ax, pos, key, name, ylabel in layers:
        p = {r["t_s"]: r[key] for r in step["up_profiles"]}
        for tt, label, col, line, marker in [
            (0.0, "Step start", GREY, "--", None),
            (0.001, "1 ms", BLUE, "-", None),
            (0.1, "0.1 s", GOLD, ":", None),
            (1.0, "1 s", PURPLE, "-.", None),
            (10.0, "10 s", TEAL, "-", "o"),
            (300.0, "300 s", ORANGE, "-", "s"),
        ]:
            values = np.array(p[tt])
            if key == "lambda_M":
                values = 1e4 * (values - p[0.0])
            ax.plot(pos, values, label=label, ls=line, color=col, marker=marker, ms=2.8)
        ax.set(title=name, ylabel=ylabel, xlabel="Distance from anode (µm)")
        if key == "lambda_M":
            ax.legend(ncol=2, loc="lower left")
        else:
            ax.ticklabel_format(style="plain", useOffset=False, axis="y")
            if key == "s_DM":
                ax.legend(ncol=2, loc="center", bbox_to_anchor=(0.51, 0.37))
            else:
                ax.legend(ncol=2, loc="center right")
    ax = a[2, 1]
    zero(ax)
    for k, label, color, ls in [
        ("inv_MEA", "MEA", NAVY, "-"),
        ("inv_CH", "Channel", TEAL, "-"),
        ("inv_DM", "DM", ORANGE, "--"),
        ("inv_CL", "CL", PURPLE, "-."),
    ]:
        values = np.array(tr[k])
        ax.plot(t[1:], values[1:] - values[0], label=label, color=color, ls=ls)
    ax.set(title="(f)  Change in water inventories", ylabel="Change (mmol m⁻²)")
    time_axis(ax, start=0.1)
    ax.legend(ncol=2, loc="upper left")
    finish(fig, "fig2_transients_steps_timescales")


def fig3_operando():
    data = load("transients_protocols")
    fig, axes = plt.subplots(1, 3, figsize=(12.0, 3.75), layout="constrained")
    ax = axes[0]
    for key, name, color, ls in [
        ("disch2022_sustainion_74um", "74 µm proxy", NAVY, "-"),
        ("hydrated_A201_50um", "50 µm hydrated", TEAL, "--"),
        ("exp_A201_50um", "50 µm A201 variant", ORANGE, "-."),
    ]:
        r = data["P1_current_steps"][key]["step_summary"]
        ax.plot(
            [x["i_mA_cm2"] for x in r],
            [x["dV_cath_uL_cm2"] for x in r],
            marker="o",
            label=name,
            ls=ls,
            color=color,
        )
    zero(ax)
    ax.set(
        title="(a)  Disch protocol, 15 min holds", xlabel=J, ylabel=f"Cathode inventory change ({VOL})"
    )
    ax.legend(loc="upper right")
    ax = axes[1]
    tr = data["P2_bohn2025"]["bohn2025_piperion_40um_KHCO3"]["trajectory"]
    time = np.array(tr["t_s"])
    m = (time >= 600.0) & (time <= 660.0)
    dm = np.array(tr["inv_L_DM_uL_cm2"])[m]
    cl = np.array(tr["inv_L_CL_uL_cm2"])[m] + np.array(tr["inv_I_CL_uL_cm2"])[m]
    for v, name, col, ls in [
        (cl + dm, "Sum", NAVY, "-"),
        (dm, "DM liquid", TEAL, "--"),
        (cl, "CL liquid + ionomer", ORANGE, "-."),
    ]:
        ax.plot(time[m] - 600.0, v - v[0], color=col, ls=ls, label=name)
    ax.set(
        title="(b)  Bohn proxy, model refill only",
        xlabel="Time into rest (s)",
        ylabel=f"Inventory change ({VOL})",
        xlim=(0.0, 60.0),
        ylim=(-0.002, 0.115),
    )
    ax.legend(loc="upper left")
    ax = axes[2]
    cases = [
        ("const_200", "200 constant", NAVY),
        ("pulse_200_100", "200 / 100", BLUE),
        ("pulse_200_50", "200 / 50", ORANGE),
        ("pulse_200_20", "200 / 20", TEAL),
    ]
    for key, name, color in cases:
        r = data["P3_marufu2026"][key]["trajectory"]
        ax.plot(np.array(r["t_s"]) / 3600.0, r["s_CL_avg"], label=name, color=color, lw=1.4)
    ax.axhline(0.30, color=GREY, ls="--", lw=1.0)
    ax.set(
        title="(c)  Marufu protocol, 45/15 min",
        xlabel="Time including conditioning (h)",
        ylabel="CL saturation, cell mean",
        ylim=(0.15, 0.325),
    )
    ax.legend(ncol=2, loc="lower center", fontsize=7.5)
    finish(fig, "fig3_operando_comparisons")


def fig4_rh_diurnal():
    d = load("transients_protocols")
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 3.75), layout="constrained")
    ax = axes[0]
    for name, lab, col, ls in [
        ("hydrated_200mA", "Hydrated", NAVY, "-"),
        ("balanced_200mA", "Reduced transport", TEAL, "-"),
    ]:
        t = d["P4_RH_steps"][name]["trajectory"]
        ax.plot(np.array(t["t_s"]) / 60.0, t["lam_min"], color=col, ls=ls, label=lab)
    for j, rh in enumerate([100, 50, 0, 50, 100]):
        ax.text(5 + 10 * j, 17.5, f"{rh}%", ha="center", fontsize=8, color=GREY)
        if j % 2 == 1:
            ax.axvspan(j * 10.0, (j + 1) * 10.0, color=LIGHT, alpha=0.5, lw=0.0)
    ax.set(
        title="(a)  Inlet humidity cycle at 200 mA cm⁻²",
        xlabel="Time (min)",
        ylabel="Minimum membrane hydration λ",
        xlim=(0.0, 50.0),
        ylim=(11.0, 18.0),
    )
    ax.legend(loc="center right")
    ax = axes[1]
    for name, lab, col, ls in [
        ("hydrated_peak300_intrinsic", "300 peak", BLUE, "-"),
        ("hydrated_peak600_intrinsic", "600 peak", NAVY, "-"),
        ("hydrated_peak600_TiMass", "600 with extra thermal mass", ORANGE, "--"),
        ("exp_A201_peak500_TiMass", "500 A201 variant, extra mass", TEAL, "-."),
    ]:
        r = d["P5_diurnal_solar"][name]["trajectory"]
        ax.plot(np.array(r["t_s"]) / 3600.0, r["F_w_CH_tot_mmol"], color=col, ls=ls, label=lab)
    zero(ax)
    ax.set(
        title="(b)  Half-sine current ramps",
        xlabel="Hour",
        xlim=(0.0, 24.0),
        ylabel=f"Water flux to channel ({FLUX})",
        ylim=(-0.3, 4.75),
    )
    ax.set_xticks(np.arange(0, 25, 3))
    ax.legend(ncol=2, loc="upper center", fontsize=7.4)
    finish(fig, "fig4_rh_hysteresis_and_diurnal")


def fig5_onset_conv():
    onset = load("onset_and_sensitivity")["onset_map"]
    conv = load("convergence")
    fig, axes = plt.subplots(1, 3, figsize=(12.4, 3.9), layout="constrained")
    ax = axes[0]
    alphas = sorted({r["alpha_scale"] for r in onset}, reverse=True)
    currents = sorted({r["i_target_mA_cm2"] for r in onset})
    m = np.full((len(alphas), len(currents)), np.nan)
    for r in onset:
        if r["ok"]:
            m[alphas.index(r["alpha_scale"]), currents.index(r["i_target_mA_cm2"])] = r[
                "lam_min_transient"
            ]
    cmap = plt.cm.viridis.copy()
    cmap.set_bad("#EAEFF1")
    ax.imshow(m, aspect="auto", cmap=cmap, vmin=14.0, vmax=17.0)
    ax.grid(False)
    ax.set_xticks(range(len(currents)), [f"{j:g}" for j in currents])
    ax.set_yticks(range(len(alphas)), [f"{x:g}" for x in alphas])
    ax.set(
        title="(a)  Sampled minimum AEM λ",
        xlabel="Target current (mA cm⁻²)",
        ylabel="Water transport multiplier",
    )
    for i, row in enumerate(m):
        for k, val in enumerate(row):
            if np.isfinite(val):
                ax.text(
                    k,
                    i,
                    f"{val:.2f}",
                    ha="center",
                    va="center",
                    color="white" if val < 15.7 else NAVY,
                    fontsize=8.0,
                )
            else:
                ax.text(k, i, "timeout", ha="center", va="center", color=GREY, fontsize=7.0)
    ax = axes[1]
    sp = conv["spatial"][:-1]
    n = [x["n_tot"] for x in sp]
    for k, lab, color, marker in [
        ("V_cell", "Voltage", PURPLE, "s"),
        ("F_w_an_mmol", "Anode flux", NAVY, "D"),
        ("F_w_CH_mmol", "Channel flux", ORANGE, "^"),
        ("s_CL_avg", "CL cell mean", TEAL, "o"),
    ]:
        ax.semilogy(
            n, [x["rel_err_vs_finest_300s"][k] for x in sp], color=color, marker=marker, label=lab
        )
    ax.set_xticks(n)
    ax.set(
        title="(b)  Mesh check at 200 mA cm⁻²",
        xlabel="Number of cells",
        ylabel="Relative difference vs 100 cells",
    )
    ax.legend(loc="center left", bbox_to_anchor=(0.05, 0.32), ncol=2, fontsize=7.3)
    ax = axes[2]
    runs = [r for r in conv["temporal_radau_crosscheck"]["radau_runs"] if r["ok"]]
    for key, label, color, marker in [
        ("err_FwAn_300s_mmol", "Anode", NAVY, "D"),
        ("err_FwCH_300s_mmol", "Channel", ORANGE, "^"),
    ]:
        ax.loglog(
            [r["rtol"] for r in runs], [r[key] for r in runs], marker=marker, color=color, label=label
        )
    ax.set(
        title="(c)  Time check at 200 mA cm⁻²",
        xlabel="Radau relative tolerance",
        ylabel=f"Flux difference vs BDF ({FLUX})",
    )
    ax.legend()
    finish(fig, "fig5_onset_sensitivity_convergence")


def fig6_high_current():
    names = [
        ("50um_8M", "50 µm, 8 M", NAVY, "o"),
        ("20um_8M", "20 µm, 8 M", TEAL, "s"),
        ("80um_8M", "80 µm, 8 M", ORANGE, "D"),
        ("50um_ideal", "50 µm, ideal", GREY, "^"),
        ("50um_15M", "50 µm, 15 M", PURPLE, "v"),
        ("50um_5M", "50 µm, 5 M", GOLD, "P"),
    ]
    fig, a = plt.subplots(2, 2, figsize=(10.8, 7.2), layout="constrained")
    datasets = [
        (load("high_current_" + name), label, color, marker) for name, label, color, marker in names
    ]
    for axis, field, title, unit in [
        (a[0, 0], "F_w_an_mmol", "(a)  Anode flux at 1000 mA cm⁻²", f"Anode flux ({FLUX})"),
        (
            a[0, 1],
            "net_cons_over_stoich",
            "(b)  Normalized consumption at 1000 mA cm⁻²",
            "Net / stoichiometric demand",
        ),
    ]:
        zero(axis)
        for data, label, color, marker in datasets:
            axis.plot(
                [sum(r["grid"]) for r in data["rows"]],
                [r["at"]["600s"][field] for r in data["rows"]],
                color=color,
                marker=marker,
                label=label,
            )
        axis.set(xscale="log", title=title, xlabel="Number of cells", ylabel=unit)
        ticks = [38, 100, 200, 400, 800, 1600]
        axis.set_xticks(ticks, list(map(str, ticks)))
        axis.margins(y=0.1)
    a[0, 0].legend(ncol=2, loc="best", fontsize=7.5)
    for axis, field, title, unit in [
        (a[1, 0], "F_w_an_mmol", "(c)  Anode flux under refinement", f"Absolute change ({FLUX})"),
        (
            a[1, 1],
            "net_cons_over_stoich",
            "(d)  Normalized consumption under refinement",
            "Absolute change in Net/St",
        ),
    ]:
        for data, label, color, marker in datasets:
            fine = [r for r in data["rows"] if r["grid"][0] >= 48]
            v = np.array([r["at"]["600s"][field] for r in fine])
            axis.semilogy(
                [sum(r["grid"]) for r in fine[1:]],
                np.abs(np.diff(v)),
                color=color,
                marker=marker,
                label=label,
            )
        axis.set(xscale="log", title=title, xlabel="Number of cells on finer grid", ylabel=unit)
        ticks = [200, 400, 800, 1600]
        axis.set_xticks(ticks, list(map(str, ticks)))
        axis.minorticks_off()
    a[1, 1].legend(ncol=2, loc="best", fontsize=7.5)
    finish(fig, "fig6_high_current_refinement")


if __name__ == "__main__":
    fig1_steady()
    fig2_transients_steps()
    fig3_operando()
    fig4_rh_diurnal()
    fig5_onset_conv()
    fig6_high_current()
    print("Saved six figures.")

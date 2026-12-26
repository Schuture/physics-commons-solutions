"""Generate publication-quality figures for PC-008303 from saved solver outputs."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

from mixed_bvp_solver import solve_laplace_galerkin


def setup_style() -> None:
    plt.rcParams.update({
        "font.size": 10,
        "axes.labelsize": 10.5,
        "axes.titlesize": 11,
        "legend.fontsize": 8.5,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "lines.linewidth": 1.8,
        "axes.grid": True,
        "grid.alpha": 0.28,
        "grid.linestyle": "--",
        "savefig.dpi": 220,
        "savefig.bbox": "tight",
    })


def fig1_bvp_conductance_and_profiles(data_dir: Path, fig_dir: Path) -> None:
    with open(data_dir / "bvp_conductance_grid.csv") as f:
        rows = list(csv.DictReader(f))

    rhos = sorted({float(r["rho"]) for r in rows})
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))

    # Panel A: Normalized conductance G_L(rho, phi) / G_L(rho, 0) vs phi/pi
    ax = axes[0]
    cmap = plt.cm.viridis(np.linspace(0.08, 0.9, 5))
    sel_rhos = [0.005, 0.02, 0.1, 0.35, 0.7]
    for col, rv in zip(cmap, sel_rhos):
        sub = sorted([r for r in rows if abs(float(r["rho"]) - rv) < 1e-6], key=lambda x: float(x["phi_over_pi"]))
        px = [float(r["phi_over_pi"]) for r in sub]
        gy = [float(r["G_L_intact_ratio"]) for r in sub]
        ga = [float(r["G_L_asym"]) * math.log(1.0 / rv) for r in sub]
        ax.plot(px, gy, color=col, label=f"$a/b = {rv}$")
        if rv in (0.02, 0.35):
            ax.plot(px, ga, color=col, linestyle=":", linewidth=1.2)
    ax.set_xlabel(r"Cracked half-angle $\phi / \pi$")
    ax.set_ylabel(r"Normalized conductance $G_L(a/b, \phi) / G_L(a/b, 0)$")
    ax.set_title("(a) Effect of cracking on Laplace conductance\nDotted lines show the large-domain limit")
    ax.set_xlim(0, 1.0)
    ax.set_ylim(0, 1.05)
    ax.legend(loc="lower left", frameon=True)

    # Panel B: Poisson / Laplace ratio G_P^(avg) / G_L
    ax = axes[1]
    for col, rv in zip(cmap, sel_rhos):
        sub = sorted([r for r in rows if abs(float(r["rho"]) - rv) < 1e-6], key=lambda x: float(x["phi_over_pi"]))
        px = [float(r["phi_over_pi"]) for r in sub]
        ratio = [float(r["G_P_over_G_L"]) for r in sub]
        ax.plot(px, ratio, color=col, label=f"$a/b = {rv}$")
    ax.axhline(1.0, color="k", linewidth=0.9, linestyle="-.")
    ax.set_xlabel(r"Cracked half-angle $\phi / \pi$")
    ax.set_ylabel(r"$G_P^{(\mathrm{avg})} / G_L$")
    ax.set_title("(b) Conductance ratio for uniform supply\nversus prescribed outer potential")
    ax.set_xlim(0, 1.0)
    ax.legend(loc="upper right", frameon=True)

    # Panel C: Inner-boundary flux density singularity & floating crack potential (rho=0.02, phi=0.5*pi)
    ax = axes[2]
    res = solve_laplace_galerkin(0.02, 0.5 * math.pi, N=28, return_profile=True, n_profile=600)
    ax.plot(res["theta_intact"] / math.pi, res["q_intact"], color="#1f77b4", label=r"Flux $q(\theta)$ (intact arc)")
    ax.axvline(0.5, color="0.4", linestyle="--", linewidth=1.0, label=r"Crack tip $\phi = \pi/2$")
    ax.set_xlabel(r"Azimuthal angle $\theta / \pi$")
    ax.set_ylabel(r"Flux density $q = r \partial_r u|_{r=a}$", color="#1f77b4")
    ax.tick_params(axis="y", labelcolor="#1f77b4")
    ax.set_xlim(0, 1.0)
    ax.set_ylim(0, 2.0)

    ax2 = ax.twinx()
    ax2.plot(res["theta_crack"] / math.pi, res["u_crack"], color="#d62728", label=r"Potential $u(a,\theta)$ (crack)")
    ax2.set_ylabel(r"Cracked-arc potential $u(a,\theta)$", color="#d62728")
    ax2.tick_params(axis="y", labelcolor="#d62728")
    ax2.set_ylim(0, 0.5)
    ax2.grid(False)
    ax.set_title(r"(c) Root profiles ($a/b = 0.02,\ \phi = \pi/2$)")
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="upper right", frameon=True, fontsize=7.8)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig1_mixed_bvp_conductance.png")
    plt.close(fig)


def fig2_convergence_and_gradients(data_dir: Path, fig_dir: Path) -> None:
    with open(data_dir / "bvp_verification.json") as f:
        ver = json.load(f)
    with open(data_dir / "sarobol_eq17_error.csv") as f:
        srows = list(csv.DictReader(f))

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))

    # Panel A: Spectral convergence in N and M (rho=0.5, phi=0.75*pi)
    ax = axes[0]
    cn = [r for r in ver["spectral_conv_N"] if abs(r["rho"] - 0.5) < 1e-6 and r["N"] < 64]
    cm = [r for r in ver["spectral_conv_M"] if r["M"] < 160]
    ax.semilogy([r["N"] for r in cn], [max(r["err_L_vs_N64"], 1e-16) for r in cn], "o-", label=r"Laplace vs $N$ ($M=160$)")
    ax.semilogy([r["N"] for r in cn], [max(r["err_P_vs_N64"], 1e-16) for r in cn], "s--", label=r"Poisson vs $N$ ($M=160$)")
    ax.semilogy([r["M"] for r in cm], [max(r["err_L_vs_M160"], 1e-16) for r in cm], "^:", label=r"Laplace vs $M$ ($N=32$)")
    ax.set_xlabel("Truncation order ($N$ or $M$)")
    ax.set_ylabel("Relative error")
    ax.set_title(r"(a) Spectral Convergence ($a/b=0.5,\ \phi=0.75\pi$)")
    ax.set_ylim(3e-17, 1e-1)
    ax.set_xscale("log", base=2)
    ax.legend(frameon=True)

    # Panel B: Independent P1 graded FEM convergence vs Galerkin
    ax = axes[1]
    styles = [
        ((0.02, 0.5), "o-", "#1f77b4", r"$a/b=0.02,\ \phi=0.50\pi$"),
        ((0.02, 0.9), "s--", "#d62728", r"$a/b=0.02,\ \phi=0.90\pi$"),
        ((0.20, 0.75), "^:", "#2ca02c", r"$a/b=0.20,\ \phi=0.75\pi$"),
    ]
    for (rv, pf), sty, col, lab in styles:
        sub = sorted(
            [r for r in ver["fem_convergence"] if abs(r["rho"] - rv) < 1e-6 and abs(r["phi_over_pi"] - pf) < 1e-3],
            key=lambda x: x["n_base"],
        )
        nbs = np.array([r["n_base"] for r in sub], dtype=float)
        errs = np.array([r["G_L_relerr"] for r in sub], dtype=float)
        ax.loglog(nbs, errs, sty, color=col, label=lab)
    # Reference O(n_base^-2) slope
    n_ref = np.array([50.0, 280.0])
    ax.loglog(n_ref, 1.5 * (n_ref ** -2.0), "k-", linewidth=1.1, alpha=0.65, label=r"$O(h^2)$ slope")
    ax.set_xlabel(r"FEM angular subdivisions $n_{\mathrm{base}}$")
    ax.set_ylabel(r"$|G_L^{\mathrm{FEM}} - G_L^{\mathrm{Galerkin}}| / G_L^{\mathrm{Galerkin}}$")
    ax.set_title("(b) Graded P1 FEM vs Galerkin")
    ax.legend(frameon=True, fontsize=7.8)

    # Panel C: mean radial gradient / late 1D estimate at equal stress drop.
    ax = axes[2]
    b_sel = 20.0
    pcols = ["#004a77", "#168775", "#ba5824", "#7c5295"]
    for col, pf, marker in zip(pcols, [0.5, 0.8, 0.95, 0.99], ["o","s","D","^"]):
        sub = sorted(
            [r for r in srows if abs(float(r["b_over_a0"]) - b_sel) < 0.05 and abs(float(r["phi_over_pi"]) - pf) < 1e-3],
            key=lambda x: float(x["a_over_a0"]),
        )
        ax.plot(
            [float(r["a_over_a0"]) for r in sub],
            [float(r["grad_ratio_L_over_1D"]) for r in sub],
            marker + "-", color=col, markersize=4, label=rf"$\phi = {pf:.2f}\pi$",
        )
    ax.axhline(1.0, color="k", linestyle="-.", linewidth=0.9)
    ax.set_xlabel(r"Normalized root radius $a / a_0$")
    ax.set_ylabel(r"Mean Laplace gradient / 1D gradient")
    ax.set_title("(c) Partial detachment, equal stress drop\n" +
                 r"1D gradient from Sarobol et al. (1.7), $b/a_0=20$")
    ax.set_ylim(0, 9.3)
    ax.legend(frameon=True)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig2_convergence_and_sarobol_error.png")
    plt.close(fig)


def fig3_rt_aging(data_dir: Path, fig_dir: Path) -> None:
    with open(data_dir / "rt_aging_results.json") as f:
        rt = json.load(f)
    ts = rt["time_series"]

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))

    # Panel A: Length L(t)
    ax = axes[0]
    curves = [
        ("Sn_decay_noIMC_L", "Sn: no IMC (Laplace)", "#1f77b4", "-"),
        ("Sn_decay_noIMC_P", "Sn: no IMC (Poisson)", "#1f77b4", "--"),
        ("Sn_IMC_dissol_max", r"Sn: IMC $\varepsilon^0=-5.1\times10^{-4}$", "#2ca02c", "-"),
        ("Sn_IMC_eps-2e-3_Stafford", r"Sn: IMC $\varepsilon^0=-2\times10^{-3}$", "#ff7f0e", "-"),
        ("Sn_IMC_eps-2e-2_upper", r"Sn: IMC $\varepsilon^0=-0.02$ (upper)", "#d62728", "-."),
        ("SnCu_IMC_eps-2e-3_Stafford", r"Sn–3%Cu: $\varepsilon^0=-2\times10^{-3}$", "#9467bd", "-"),
        ("SnPb_decay_noIMC_L", "Sn–2%Pb: no IMC", "#7f7f7f", ":"),
    ]
    for key, lab, col, ls in curves:
        ax.semilogx(ts[key]["t"], ts[key]["L_um"], linestyle=ls, color=col, label=lab)
    ax.set_xlabel("Aging time $t$ (s)")
    ax.set_ylabel(r"Whisker length $L(t)$ ($\mu$m, $a=2\ \mu$m)")
    ax.set_title("(a) Calculated elongation at 298 K")
    ax.legend(loc="upper left", frameon=True, fontsize=7.5)

    # Panel B: Growth velocity dL/dt
    ax = axes[1]
    for key, lab, col, ls in curves:
        ax.loglog(ts[key]["t"], np.maximum(ts[key]["v_nm_s"], 1e-6), linestyle=ls, color=col, label=lab)
    ax.set_xlabel("Aging time $t$ (s)")
    ax.set_ylabel(r"Growth rate $dL/dt$ (nm/s)")
    ax.set_ylim(1e-5, 5e-1)
    ax.set_title("(b) Calculated aging rate")

    # Panel C: Film stress sigma_f(t) and cantilever deflection delta(t)
    ax = axes[2]
    for key, lab, col, ls in [
        ("Sn_decay_noIMC_L", "Sn: no IMC", "#1f77b4", "-"),
        ("Sn_IMC_dissol_max", r"Sn: $\varepsilon^0=-5.1\times10^{-4}$", "#2ca02c", "-"),
        ("Sn_IMC_eps-2e-3_Stafford", r"Sn: $\varepsilon^0=-2\times10^{-3}$", "#ff7f0e", "-"),
        ("SnCu_IMC_eps-2e-3_Stafford", r"Sn–3%Cu: $\varepsilon^0=-2\times10^{-3}$", "#9467bd", "-"),
    ]:
        ax.semilogx(ts[key]["t"], ts[key]["delta_um"], linestyle=ls, color=col, label=lab)
    ax.axhline(0.0, color="k", linewidth=0.9, linestyle="-.")
    ax.set_xlabel("Aging time $t$ (s)")
    ax.set_ylabel(r"Cantilever tip deflection $\delta(t)$ ($\mu$m)")
    ax.set_title(r"(c) Two-Layer Stoney Beam Deflection ($16\ \mu$m)")
    ax.legend(loc="lower right", frameon=True, fontsize=7.8)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig3_rt_aging_boettinger.png")
    plt.close(fig)


def fig4_thermal_cycling(data_dir: Path, fig_dir: Path) -> None:
    with open(data_dir / "thermal_cycling_results.json") as f:
        tr = json.load(f)["trajectories"]

    fig, axes = plt.subplots(2, 2, figsize=(12.8, 10.0))
    navy, teal, rust, purple, gray, gold = (
        "#005487", "#008778", "#bf4c19", "#884184", "#596773", "#a57800"
    )
    # The intact comparisons use our stress integration in every case.
    intact = [
        ("sparse_sym_fixedDf_L", r"Laplace, $\ell=d_f$", navy, "-"),
        ("sparse_sym_fixedDf_P", r"Poisson, $\ell=d_f$", navy, "--"),
        ("sparse_sym_cone_L", r"Laplace, $\ell=a/(2\tan 70^\circ)$", teal, "-"),
        ("sparse_sym_sarobol16", "Eq. (1.6) factor, our cycling law", rust, "--"),
        ("sparse_const_L", r"Fixed radius $a_0$", gray, "-."),
    ]
    # The same color and style denote the same change at both cell sizes.
    def paths(prefix):
        return [
            (prefix+"_coupled_lin_L", "Linear, intact-arc friction", navy, "-"),
            (prefix+"_coupled_acc_L", r"Accelerating, $f=x^2$", rust, "-"),
            (prefix+"_coupled_dec_L", r"Decelerating, $f=\sqrt{x}$", teal, "-"),
            (prefix+"_coupled_lin_L_cf", "Linear, full friction", navy, "--"),
            (prefix+"_coupled_lin_P", "Linear, Poisson", purple, "-."),
        ]

    sparse = paths("sparse") + [
        ("sparse_crackonly_L_cf", "Crack only, full friction", gray, ":")
    ]
    dense = paths("dense") + [
        ("dense_const_L", "Fixed intact root", gray, ":")
    ]
    kinetics = [
        ("sparse_coupled_lin_L", "Headline case", navy, "-"),
        ("sparse_coupled_lin_Q35", r"$Q_{\rm gb}=35$ kJ/mol", teal, "--"),
        ("sparse_coupled_lin_Q55", r"$Q_{\rm gb}=55$ kJ/mol", rust, "--"),
        ("sparse_coupled_lin_D0p1", r"$D_{\rm eff}(298\,\mathrm{K})\,\times 0.1$", purple, ":"),
        ("sparse_coupled_lin_D10", r"$D_{\rm eff}(298\,\mathrm{K})\,\times 10$", gold, ":"),
        ("sparse_coupled_lin_ox0", r"$\Gamma=0$", "#335e24", "-."),
        ("sparse_coupled_lin_ox5", r"$\Gamma=5$ Pa$\,\cdot\,$m", "#794430", "-."),
    ]
    for ax, title, curves in zip(axes.flat, [
        r"(a) Intact roots, $b=100\ \mu$m",
        r"(b) Prescribed paths and friction, $b=100\ \mu$m",
        r"(c) Prescribed paths and friction, $b=12\ \mu$m",
        r"(d) Kinetics and oxide resistance, $b=100\ \mu$m",
    ], [intact, sparse, dense, kinetics]):
        log_y = curves is kinetics
        for key, label, color, style in curves:
            y = np.array(tr[key]["dL_nm"])
            if log_y:
                y = np.where(y > 0, y, np.nan)
            ax.plot(tr[key]["n"], y, linestyle=style, color=color, label=label)
        ax.set_title(title, pad=9)
        ax.set_xlabel("Cycle $n$")
        ax.set_xlim(1, 250)
        ax.set_xticks([1, 50, 100, 150, 200, 250])
        ax.set_ylabel(r"Length added $\Delta L_n$ (nm)")
        if log_y:
            ax.set_yscale("log")
            ax.set_ylim(0.5, 4e3)
        # Position legends outside the data, especially near peaks and arrest.
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.19),
                  frameon=False, ncol=2, handlelength=3, columnspacing=1.7, fontsize=8.8)
    fig.subplots_adjust(hspace=0.61, wspace=0.20, top=0.95, bottom=0.18, left=0.075, right=0.98)
    fig.savefig(fig_dir / "fig4_thermal_cycling_striations.png")
    plt.close(fig)


def fig5_endpoints(data_dir: Path, fig_dir: Path) -> None:
    """Discrete endpoint grid with the same color scale down each column."""
    with (data_dir / "endpoint_sensitivity.csv").open() as f:
        values = {(int(d["b_um"]), float(d["a_end_over_a0"]),
                   float(d["phi_end_over_pi"])): d for d in csv.DictReader(f)}
    radii = sorted({r for _, r, _ in values})
    angles = sorted({p for _, _, p in values})
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 6.9))
    fields = [
        ("dL_peak_nm", "Peak increment (nm) and cycle", "Blues", 55, 235),
        ("L_250_um", "Total added length (µm)", "BuGn", 7, 38),
    ]
    for i, b in enumerate([100, 12]):
        for j, (field, name, cmap, low, high) in enumerate(fields):
            ax = axes[i, j]
            matrix = np.array([[float(values[b, r, p][field]) for p in angles] for r in radii])
            ax.grid(False)
            im = ax.imshow(matrix, cmap=cmap, vmin=low, vmax=high, aspect="auto")
            ax.set_xticks(range(len(angles)), [f"{p:g}" for p in angles])
            ax.set_yticks(range(len(radii)), [f"{r:.2f}" for r in radii])
            ax.set_xticks(np.arange(0.5, len(angles)-1), minor=True)
            ax.set_yticks(np.arange(0.5, len(radii)-1), minor=True)
            ax.grid(which="minor", color="white", lw=1.8, alpha=1, linestyle="-")
            ax.tick_params(which="both", length=0, pad=6)
            ax.set_xlabel(r"Final crack half-angle $\phi_{250}/\pi$")
            ax.set_ylabel(r"Final radius $a_{250}/a_0$")
            ax.set_title(rf"$b={b}\ \mu$m     {name}", fontsize=11, pad=10)
            for spine in ax.spines.values():
                spine.set_visible(False)
            for y, r in enumerate(radii):
                for x, p in enumerate(angles):
                    value = matrix[y, x]
                    peak = values[b, r, p]["n_peak"]
                    label = f"{value:.1f}\n$n={peak}$" if j == 0 else f"{value:.2f}"
                    rgb = im.cmap(im.norm(value))[:3]
                    luminance = np.dot(rgb, [0.2126, 0.7152, 0.0722])
                    ink = "white" if luminance < 0.49 else "#112738"
                    ax.text(x, y, label, ha="center", va="center", color=ink,
                            fontsize=9.0 if j == 0 else 10.5, linespacing=1.23)
                    if (r, p) == (0.15, 0.98):
                        ax.add_patch(Rectangle((x-0.47, y-0.46), 0.94, 0.92,
                                               fill=False, edgecolor="#e57312", lw=2.3, zorder=4))
    fig.subplots_adjust(top=0.93, bottom=0.11, left=0.08, right=0.99,
                        wspace=0.21, hspace=0.53)
    fig.savefig(fig_dir / "fig5_endpoint_sensitivity.png")
    plt.close(fig)


def main() -> None:
    base = Path(__file__).resolve().parent
    data_dir = base / "data"
    fig_dir = base / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    setup_style()
    fig1_bvp_conductance_and_profiles(data_dir, fig_dir)
    fig2_convergence_and_gradients(data_dir, fig_dir)
    fig3_rt_aging(data_dir, fig_dir)
    fig4_thermal_cycling(data_dir, fig_dir)
    fig5_endpoints(data_dir, fig_dir)
    print("Generated 5 figures in", fig_dir)


if __name__ == "__main__":
    main()

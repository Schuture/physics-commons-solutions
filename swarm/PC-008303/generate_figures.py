"""Generate publication-quality figures for PC-008303 from saved solver outputs."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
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
    ax.set_title("(a) Laplace Root-Cracking Penalty\n(dotted: conformal asymptote)")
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
    ax.set_title("(b) Uniform-Supply Poisson vs\nOuter-Dirichlet Laplace")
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
    ax.set_title(r"(c) Mixed-BC Profile ($a/b = 0.02,\ \phi = \pi/2$)")
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="upper right", frameon=True, fontsize=7.8)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig1_mixed_bvp_conductance.png")
    plt.close(fig)


def fig2_convergence_and_sarobol_error(data_dir: Path, fig_dir: Path) -> None:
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

    # Panel C: Sarobol Eq. (1.7) 3a0 - a gradient ratio (exact / Sarobol) vs a/a0
    ax = axes[2]
    b_sel = 20.0
    pcols = plt.cm.plasma(np.linspace(0.1, 0.85, 4))
    for col, pf in zip(pcols, [0.0, 0.5, 0.8, 0.95]):
        sub = sorted(
            [r for r in srows if abs(float(r["b_over_a0"]) - b_sel) < 0.05 and abs(float(r["phi_over_pi"]) - pf) < 1e-3],
            key=lambda x: float(x["a_over_a0"]),
        )
        ax.plot(
            [float(r["a_over_a0"]) for r in sub],
            [float(r["grad_ratio_L_over_Sar"]) for r in sub],
            "o-", color=col, markersize=4, label=rf"$\phi = {pf:.2f}\pi$ (Laplace)",
        )
    sub_p = sorted(
        [r for r in srows if abs(float(r["b_over_a0"]) - b_sel) < 0.05 and abs(float(r["phi_over_pi"]) - 0.0) < 1e-3],
        key=lambda x: float(x["a_over_a0"]),
    )
    ax.plot(
        [float(r["a_over_a0"]) for r in sub_p],
        [float(r["grad_ratio_P_over_Sar"]) for r in sub_p],
        "--", color=pcols[0], linewidth=1.4, label=r"$\phi = 0$ (Poisson)",
    )
    ax.axhline(1.0, color="k", linestyle="-.", linewidth=0.9)
    ax.set_xlabel(r"Normalized root radius $a / a_0$")
    ax.set_ylabel(r"Exact $\overline{\nabla\sigma}$ / Sarobol Eq. (1.7) ($L_{\mathrm{Sar}}/L_{\mathrm{eff}}$)")
    ax.set_title(r"(c) Error of Sarobol Eq. (1.7) $3a_0 - a$ ($b/a_0 = 20$)")
    ax.set_ylim(0, 11)
    ax.legend(frameon=True, fontsize=7.6)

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
    ax.set_title("(a) RT Aging Elongation (Boettinger 2005)")
    ax.legend(loc="upper left", frameon=True, fontsize=7.5)

    # Panel B: Growth velocity dL/dt
    ax = axes[1]
    for key, lab, col, ls in curves:
        ax.loglog(ts[key]["t"], np.maximum(ts[key]["v_nm_s"], 1e-6), linestyle=ls, color=col, label=lab)
    ax.set_xlabel("Aging time $t$ (s)")
    ax.set_ylabel(r"Growth rate $dL/dt$ (nm/s)")
    ax.set_ylim(1e-5, 5e-1)
    ax.set_title("(b) RT Growth Rate & $t^{-1/2}$ IMC Tail")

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
        cyc = json.load(f)
    tr = cyc["trajectories"]

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6))

    # Panel A: Scaling law comparison (symmetric narrowing, sparse b=100 um)
    ax = axes[0, 0]
    for key, lab, col, ls in [
        ("sparse_sym_fixedDf_L", r"Exact Laplace ($\ell=d_f,\ a^{-2}$)", "#1f77b4", "-"),
        ("sparse_sym_fixedDf_P", r"Exact Poisson ($\ell=d_f,\ a^{-2}$)", "#1f77b4", "--"),
        ("sparse_sym_cone_L", r"Exact cone ($\ell=a/2\tan 70^\circ,\ a^{-1}$)", "#2ca02c", "-"),
        ("sparse_sym_sarobol16", "Sarobol Eq. (1.6) verbatim", "#ff7f0e", "--"),
        ("sparse_sym_sarobol17", r"Sarobol Eq. (1.7) $3a_0 - a$", "#d62728", ":"),
        ("sparse_const_L", r"Constant root ($a=a_0,\ \phi=0$)", "0.4", "-."),
    ]:
        ax.plot(tr[key]["n"], tr[key]["dL_nm"], linestyle=ls, color=col, label=lab)
    ax.set_xlabel("Cycle number $n$")
    ax.set_ylabel(r"Elongation per cycle $\Delta L_n$ (nm)")
    ax.set_title(r"(a) Scaling Laws: Symmetric Narrowing ($b=100\ \mu$m)")
    ax.set_xlim(1, 250)
    ax.legend(frameon=True, fontsize=7.8)

    # Panel B: Cracking trajectory sensitivity (sparse b=100 um, coupled)
    ax = axes[0, 1]
    for key, lab, col, ls in [
        ("sparse_coupled_lin_L", "Linear (intact-arc friction)", "#1f77b4", "-"),
        ("sparse_coupled_lin_L_cf", "Linear (full-perimeter friction)", "#1f77b4", "--"),
        ("sparse_coupled_lin_P", "Linear (Poisson, intact-arc fric.)", "#17becf", "-."),
        ("sparse_coupled_acc_L", r"Accelerating ($f \propto n^2$)", "#d62728", "-"),
        ("sparse_coupled_dec_L", r"Decelerating ($f \propto n^{1/2}$)", "#2ca02c", "-"),
        ("sparse_crackonly_L_cf", r"Crack only ($a=a_0$, full fric.)", "0.45", ":"),
    ]:
        ax.plot(tr[key]["n"], tr[key]["dL_nm"], linestyle=ls, color=col, label=lab)
    ax.set_xlabel("Cycle number $n$")
    ax.set_ylabel(r"Elongation per cycle $\Delta L_n$ (nm)")
    ax.set_title(r"(b) Cracking Law & Friction Sensitivity ($b=100\ \mu$m)")
    ax.set_xlim(1, 250)
    ax.legend(frameon=True, fontsize=7.8)

    # Panel C: Dense whisker regime (b=12 um ~ 2210/mm^2, Sarobol Fig. 1.9!)
    ax = axes[1, 0]
    for key, lab, col, ls in [
        ("dense_coupled_lin_L", "Linear (Laplace, intact-arc fric.)", "#1f77b4", "-"),
        ("dense_coupled_lin_L_cf", "Linear (Laplace, full fric.)", "#1f77b4", "--"),
        ("dense_coupled_lin_P", "Linear (Poisson, intact-arc fric.)", "#17becf", "-."),
        ("dense_coupled_acc_L", "Accelerating", "#d62728", "-"),
        ("dense_coupled_dec_L", "Decelerating", "#2ca02c", "-"),
        ("dense_const_L", "Constant root", "0.4", ":"),
    ]:
        ax.plot(tr[key]["n"], tr[key]["dL_nm"], linestyle=ls, color=col, label=lab)
    ax.set_xlabel("Cycle number $n$")
    ax.set_ylabel(r"Elongation per cycle $\Delta L_n$ (nm)")
    ax.set_title(r"(c) Dense Regime ($b=12\ \mu$m, $\approx 2210\ \mathrm{mm}^{-2}$)")
    ax.set_xlim(1, 250)
    ax.legend(frameon=True, fontsize=7.8)

    # Panel D: Dominant kinetic/constitutive uncertainty (log scale)
    ax = axes[1, 1]
    for key, lab, col, ls in [
        ("sparse_coupled_lin_L", r"Nominal ($Q=40$, $D\times1$, $t\tau=2$)", "k", "-"),
        ("sparse_coupled_lin_Q35", r"$Q_{\mathrm{gb}}=35$ kJ/mol", "#1f77b4", "--"),
        ("sparse_coupled_lin_Q55", r"$Q_{\mathrm{gb}}=55$ kJ/mol", "#d62728", "--"),
        ("sparse_coupled_lin_D0p1", r"$\lambda D_{\mathrm{gb}}\times 0.1$", "#9467bd", ":"),
        ("sparse_coupled_lin_D10", r"$\lambda D_{\mathrm{gb}}\times 10$", "#ff7f0e", ":"),
        ("sparse_coupled_lin_ox0", r"No oxide ($t\tau=0$)", "#2ca02c", "-."),
        ("sparse_coupled_lin_ox5", r"Strong oxide ($t\tau=5$ Pa$\cdot$m)", "#8c564b", "-."),
    ]:
        y = np.array(tr[key]["dL_nm"])
        ax.semilogy(tr[key]["n"], np.where(y > 0.1, y, np.nan), linestyle=ls, color=col, label=lab)
    ax.set_xlabel("Cycle number $n$")
    ax.set_ylabel(r"$\Delta L_n$ (nm, log scale)")
    ax.set_title(r"(d) Kinetic & Oxide Uncertainty ($b=100\ \mu$m)")
    ax.set_xlim(1, 250)
    ax.set_ylim(0.5, 5e3)
    ax.legend(frameon=True, fontsize=7.4, loc="lower left")

    fig.tight_layout()
    fig.savefig(fig_dir / "fig4_thermal_cycling_striations.png")
    plt.close(fig)


def main() -> None:
    base = Path(__file__).resolve().parent
    data_dir = base / "data"
    fig_dir = base / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    setup_style()
    fig1_bvp_conductance_and_profiles(data_dir, fig_dir)
    fig2_convergence_and_sarobol_error(data_dir, fig_dir)
    fig3_rt_aging(data_dir, fig_dir)
    fig4_thermal_cycling(data_dir, fig_dir)
    print("Generated 4 figures in", fig_dir)


if __name__ == "__main__":
    main()

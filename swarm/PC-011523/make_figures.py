"""Generate clean publication-quality figures for PC-011523 in submission/PC-011523/figures/.

Run:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-011523/make_figures.py
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11.5,
    "legend.fontsize": 8.5,
    "figure.dpi": 160,
    "savefig.bbox": "tight",
})


def fig1_paschen_phase_diagram() -> None:
    d = json.loads((DATA / "exp4_paschen_phase_diagram_theorem4.json").read_text())
    rows = d["phase_diagram"]
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4), sharey=True)
    for ax, zeta, title in zip(
        axes,
        [1.5, 0.5],
        [r"(a) Sub-critical mean ($\zeta = \sigma_P/|\mu| = 1.5$)", r"(b) Super-critical mean ($\zeta = \sigma_P/|\mu| = 0.5$)"],
    ):
        sub = [r for r in rows if r["zeta"] == zeta]
        xis = sorted({r["xi_over_sstar"] for r in sub})
        etas = sorted({r["eta"] for r in sub})
        Z = np.zeros((len(xis), len(etas)))
        for r in sub:
            Z[xis.index(r["xi_over_sstar"]), etas.index(r["eta"])] = r["R_C_mean"]
        # Use non-uniform grid edges for pcolormesh
        im = ax.imshow(
            Z, origin="lower", aspect="auto", cmap="viridis", vmin=0.0, vmax=1.05,
            extent=[-0.5, len(etas) - 0.5, -0.5, len(xis) - 0.5],
        )
        for i in range(len(xis)):
            for j in range(len(etas)):
                val = Z[i, j]
                ax.text(j, i, f"{val:.2f}", ha="center", va="center",
                        color="white" if val < 0.55 else "black", fontsize=8)
        ax.set_xticks(range(len(etas)))
        ax.set_xticklabels([f"{e:g}" for e in etas])
        ax.set_yticks(range(len(xis)))
        ax.set_yticklabels([f"{x:.2f}" for x in xis])
        ax.set_xlabel(r"Heterogeneity contrast $\eta = \sigma_\sigma / |\mu|$")
        if zeta == 1.5:
            ax.set_ylabel(r"Patch correlation length $\xi / s_*$")
        ax.set_title(title)
    cbar = fig.colorbar(im, ax=axes, fraction=0.03, pad=0.03)
    cbar.set_label(r"Retained / Charge-RoM ratio $\mathcal{R}_C = \bar{\sigma}_{\mathrm{ret}} / \bar{\sigma}_{\mathrm{C\text{-}RoM}}$")
    fig.suptitle("3D Fourier-Coupled Paschen Discharge: Rule-of-Mixtures Validity Map", y=1.03)
    fig.savefig(FIG / "fig1_paschen_phase_diagram.png")
    plt.close(fig)


def fig2_band_bending_and_clamping() -> None:
    d3 = json.loads((DATA / "exp3_band_bending_theorem3.json").read_text())
    d4 = json.loads((DATA / "exp4_paschen_phase_diagram_theorem4.json").read_text())
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.9))

    # (a) Universal sensitivity S(xi0)
    sc = d3["sensitivity_curve"]
    xi0 = np.array([r["xi0"] for r in sc])
    axes[0].semilogx(xi0, [r["S_exact"] for r in sc], "k-", lw=2, label=r"Exact $\mathcal{S}(\xi_0)$")
    axes[0].semilogx(xi0, [r["S_num_eta02"] for r in sc], "o", ms=4, color="#d95f02", label=r"MC ($\eta_V=0.2$)")
    axes[0].axhline(1.0, ls="--", color="gray", lw=1, label=r"Schottky limit ($1$)")
    axes[0].set_xlabel(r"Band-bending parameter $\xi_0 = 2\epsilon \bar{V}_c/(e\bar{N}_p d^2)$")
    axes[0].set_ylabel(r"Sensitivity $\mathcal{S}(\xi_0)$")
    axes[0].set_title("(a) Band-Bending Curvature Law")
    axes[0].legend(frameon=False)
    axes[0].grid(True, alpha=0.3)

    # (b) Bipolar rectification
    bip = d3["bipolar_rectification"]
    for beta, col in zip([0.0, 0.25, 0.5, 1.0], ["#1b9e77", "#d95f02", "#7570b3", "#e7298a"]):
        sub = sorted([r for r in bip if r["beta_rev"] == beta], key=lambda x: x["eta_V"])
        axes[1].semilogx([r["eta_V"] for r in sub], [r["C_over_P"] for r in sub], "o-", ms=4, color=col,
                         label=rf"$\beta_{{\mathrm{{rev}}}}={beta:g}$")
    axes[1].axhline(1.0, ls=":", color="gray", lw=1)
    axes[1].set_xlabel(r"Potential contrast $\eta_V = \sigma_V / \bar{V}_c$")
    axes[1].set_ylabel(r"Charge-RoM / Parameter-RoM ($\bar{\sigma}_C / \bar{\sigma}_P$)")
    axes[1].set_title("(b) Asymmetric Diode Rectification")
    axes[1].legend(frameon=False)
    axes[1].grid(True, alpha=0.3)

    # (c) Local vs 3D Paschen retention vs eta (zeta = 1.5)
    ph = [r for r in d4["phase_diagram"] if r["zeta"] == 1.5]
    etas = sorted({r["eta"] for r in ph})
    for xi_u, col in zip([6.0, 45.0, 200.0], ["#2b83ba", "#abdda4", "#d7191c"]):
        sub = sorted([r for r in ph if r["xi_um"] == xi_u], key=lambda x: x["eta"])
        axes[2].errorbar([r["eta"] for r in sub], [r["R_C_mean"] for r in sub],
                         yerr=[r["R_C_se"] for r in sub], fmt="o-", ms=4, color=col,
                         label=rf"3D $\xi={xi_u:g}\,\mu\mathrm{{m}}$")
    an = sorted([r for r in ph if r["xi_um"] == 200.0], key=lambda x: x["eta"])
    axes[2].plot([r["eta"] for r in an], [r["R_C_analytic_local_inf"] for r in an], "k--", lw=1.8, label=r"Local ($\xi\to\infty$) Thm. 4")
    axes[2].set_xlabel(r"Contrast $\eta$")
    axes[2].set_ylabel(r"$\mathcal{R}_C = \bar{\sigma}_{\mathrm{ret}} / \bar{\sigma}_{\mathrm{C\text{-}RoM}}$")
    axes[2].set_title(r"(c) Breakdown Crossover ($\zeta = 1.5$)")
    axes[2].legend(frameon=False)
    axes[2].grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(FIG / "fig2_band_bending_and_clamping.png")
    plt.close(fig)


def fig3_contact_convergence_and_roughness() -> None:
    d1 = json.loads((DATA / "exp1_contact_and_convergence.json").read_text())
    d4 = json.loads((DATA / "exp4_paschen_phase_diagram_theorem4.json").read_text())
    d5 = json.loads((DATA / "exp5_flexoelectric_theorem5.json").read_text())

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.9))

    # (a) Mesh convergence N=128..1024 for A/A0
    for srow in d1["mesh_convergence"]:
        lv = srow["levels"]
        axes[0].plot([r["N"] for r in lv], [r["area_frac"] for r in lv], "o-", ms=5, label=f"seed {srow['seed']}")
    axes[0].set_xscale("log", base=2)
    axes[0].set_xticks([128, 256, 512, 1024])
    axes[0].set_xticklabels(["128", "256", "512", "1024"])
    axes[0].set_xlabel("Grid size $N$ (same continuous surface)")
    axes[0].set_ylabel(r"Real contact fraction $A_r / A_0$")
    axes[0].set_title("(a) FFT-BEM Mesh Convergence")
    axes[0].legend(frameon=False)
    axes[0].grid(True, alpha=0.3)

    # (b) Rough glass retention vs h'_rms (cf. Peng et al. 2026)
    rg = d4["rough_glass_separation"]
    hps = [r["h_prime_rms"] for r in rg]
    axes[1].plot(hps, [r["Q_init_over_A0_uCm2"] for r in rg], "s--", color="gray", label=r"Pre-discharge $\bar{\sigma}_{\mathrm{C\text{-}RoM}} A_r/A_0$")
    axes[1].plot(hps, [r["Q_ret_over_A0_uCm2"] for r in rg], "o-", color="#1b9e77", lw=2, label=r"Post-Paschen $Q_{\mathrm{ret}}/A_0$")
    ax2 = axes[1].twinx()
    ax2.plot(hps, [r["retention_frac"] for r in rg], "^:", color="#d95f02", label="Retention fraction")
    ax2.set_ylabel("Retention fraction", color="#d95f02")
    ax2.tick_params(axis="y", labelcolor="#d95f02")
    axes[1].set_xlabel(r"RMS surface slope $h'_{\mathrm{rms}}$")
    axes[1].set_ylabel(r"Charge / nominal area ($\mu\mathrm{C/m}^2$)")
    axes[1].set_title("(b) Rough Glass Separation")
    axes[1].set_ylim(0, 165)
    ax2.set_ylim(0.70, 1.07)
    lines1, labels1 = axes[1].get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    axes[1].legend(lines1 + lines2, labels1 + labels2, frameon=True, framealpha=0.9,
                   facecolor="white", edgecolor="none", fontsize=7.5, loc="center right",
                   bbox_to_anchor=(0.99, 0.56))
    axes[1].grid(True, alpha=0.3)

    # (c) Flexoelectric uniform load conservation vs post-discharge
    fl = d5["uniform_alpha_load_conservation"]["rows"]
    hps_f = [r["h_prime_rms"] for r in fl]
    axes[2].plot(hps_f, [r["Q_pre_over_A0_uCm2"] for r in fl], "k--", lw=1.8, label=r"Pre-discharge ($Q_{\mathrm{exact}}/A_0$)")
    axes[2].plot(hps_f, [r["Q_post_over_A0_uCm2"] for r in fl], "o-", color="#7570b3", lw=2, label="Post-Paschen")
    axes[2].set_xlabel(r"RMS surface slope $h'_{\mathrm{rms}}$")
    axes[2].set_ylabel(r"Flexoelectric charge / $A_0$ ($\mu\mathrm{C/m}^2$)")
    axes[2].set_title("(c) Flexoelectric Load Law vs. Discharge")
    axes[2].legend(frameon=False)
    axes[2].grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(FIG / "fig3_contact_convergence_and_roughness.png")
    plt.close(fig)


def fig4_equipotential_and_emt() -> None:
    d2 = json.loads((DATA / "exp2_equipotential_theorem2.json").read_text())
    d6 = json.loads((DATA / "exp6_dielectric_emt_theorem6.json").read_text())
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.1))

    # (a) Equipotential capacitance contrast
    bc = d2["binary_capacitance_contrast"]
    for f, col in zip([0.05, 0.2, 0.5, 0.8], ["#e41a1c", "#377eb8", "#4daf4a", "#984ea3"]):
        sub = sorted([r for r in bc if r["f"] == f], key=lambda x: x["C1_over_C2"])
        axes[0].semilogx([r["C1_over_C2"] for r in sub], [r["shift_exact"] for r in sub], "o-", ms=4, color=col,
                         label=rf"$f={f:g}$ (limit $1-f={1-f:.2f}$)")
    axes[0].set_xlabel(r"Capacitance contrast $C_1 / C_2$")
    axes[0].set_ylabel(r"$(V_{\mathrm{eff}} - \bar{V}_c) / (V_1 - V_2)$")
    axes[0].set_title("(a) Equipotential Work-Function Shift (Thm. 2)")
    axes[0].legend(frameon=False)
    axes[0].grid(True, alpha=0.3)

    # (b) 2D Dielectric composite EMT vs FV (f = 0.5)
    sub = sorted([r for r in d6["rows"] if r["f"] == 0.5], key=lambda x: x["eps1_over_eps2"])
    rs = [r["eps1_over_eps2"] for r in sub]
    axes[1].loglog(rs, [r["voigt_rom"] for r in sub], "--", color="#e41a1c", label="Charge-RoM (Voigt)")
    axes[1].loglog(rs, [r["reuss"] for r in sub], ":", color="#377eb8", label="Series (Reuss)")
    axes[1].loglog(rs, [r["hs_hi"] for r in sub], "-.", color="gray", lw=1, label="HS upper/lower")
    axes[1].loglog(rs, [r["hs_lo"] for r in sub], "-.", color="gray", lw=1)
    axes[1].loglog(rs, [r["bruggeman_2d"] for r in sub], "k-", lw=2, label=r"2D Bruggeman ($\sqrt{r}$)")
    axes[1].errorbar(rs, [r["eps_fv_mean"] for r in sub], yerr=[r["eps_fv_se"] for r in sub],
                     fmt="o", color="#4daf4a", ms=6, label="FV Laplace ($N=64$)")
    axes[1].set_xlabel(r"Permittivity contrast $r_\epsilon = \epsilon_1 / \epsilon_2$")
    axes[1].set_ylabel(r"Effective permittivity $\epsilon_{\mathrm{eff}} / \epsilon_2$")
    axes[1].set_title("(b) 2D Random Dielectric Composite ($f=0.5$)")
    axes[1].legend(frameon=False, fontsize=7.5)
    axes[1].grid(True, alpha=0.3, which="both")

    fig.tight_layout()
    fig.savefig(FIG / "fig4_equipotential_and_emt.png")
    plt.close(fig)


def main() -> None:
    fig1_paschen_phase_diagram()
    fig2_band_bending_and_clamping()
    fig3_contact_convergence_and_roughness()
    fig4_equipotential_and_emt()
    print("Generated 4 figures in", FIG)


if __name__ == "__main__":
    main()

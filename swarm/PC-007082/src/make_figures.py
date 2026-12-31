"""Generate 3 publication-quality figures for PC-007082."""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 11, "axes.titlesize": 11,
    "legend.fontsize": 8, "figure.dpi": 160, "savefig.bbox": "tight",
})

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE_DIR, "data")
FIGS = os.path.join(BASE_DIR, "figs")
os.makedirs(FIGS, exist_ok=True)


def fig1_dust_phase():
    d = json.load(open(f"{DATA}/part1_dust_results.json"))
    st = np.load(f"{DATA}/ol25_static_nom.npz")
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.2))

    # Panel A: Owen & Lin (2025) static 1D vertical atmosphere
    ax = axes[0, 0]
    ax.semilogx(st["rho"], st["z_H"], "b-", lw=2, label=r"Density $\rho$ (z/H)")
    ax.set_xlabel(r"Gas density $\rho$ [$\mathrm{g\,cm^{-3}}$]", color="b")
    ax.set_ylabel(r"Altitude $z / H_{\rm gas}$")
    ax2 = ax.twiny()
    ax2.plot(st["T"], st["z_H"], "r--", lw=1.6, label="Temperature $T$ [K]")
    ax2.set_xlabel("Temperature $T$ [K]", color="r")
    ax.set_title(r"(a) Extended dusty atm. ($\mu=0.00315, Z=3Z_\odot$)")
    ax.grid(alpha=0.25)

    # Panels B, C, D: FRADO fixed-1500 K vs irreversible & reversible Owen & Lin (Z=3 Z_sun)
    cmap = ListedColormap(["#cbd5e1", "#2563eb", "#dc2626"])  # no_launch, failed, escape
    for ax, key, title in [
        (axes[0, 1], "frado_Z3_sh005", r"(b) Fixed $T_{\rm sub}=1500$ K FRADO ($Z=3Z_\odot$)"),
        (axes[1, 0], "ol25_irrev_Z3_sh005", r"(c) Irreversible Owen & Lin ($Z=3Z_\odot$)"),
        (axes[1, 1], "ol25_Z3_sh005", r"(d) Reversible Owen & Lin ($Z=3Z_\odot$)"),
    ]:
        pm = d["phase_maps"][key]
        Rs = np.array(pm["R_rg"])
        Gs = np.array(pm["Gamma"])
        Zmat = np.array([[c["code"] for c in row] for row in pm["grid"]])
        cnt = pm["counts"]
        ax.pcolormesh(Rs, Gs, Zmat.T, cmap=cmap, vmin=-0.5, vmax=2.5, shading="nearest", alpha=0.85)
        ax.set_xscale("log")
        ax.set_xlabel(r"Launch radius $R_0 / r_g$ ($M_\bullet=10^8\,M_\odot$)")
        ax.set_ylabel(r"Eddington ratio $\Gamma = L/L_{\rm Edd}$")
        ax.set_title(f"{title}\n[no={cnt['no_launch']}, fail={cnt['failed']}, esc={cnt['escape']}]")

    handles = [
        Patch(color="#cbd5e1", label="No launch"),
        Patch(color="#2563eb", label="Failed wind (bound)"),
        Patch(color="#dc2626", label="Escaping wind"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=True, bbox_to_anchor=(0.5, -0.02), fontsize=8.8)
    fig.tight_layout(rect=[0, 0.03, 1, 1])
    fig.savefig(f"{FIGS}/fig1_dust_phase.png")
    plt.close(fig)


def fig2_tops_opacities():
    npz = np.load(f"{DATA}/tops_tables.npz")
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.3))

    ax = axes[0]
    for zm, col, ls, lbl in [
        (0.0, "black", ":", r"$Z=0$ (H/He only)"),
        (0.1, "tab:cyan", "--", r"$Z=0.1\,Z_\odot$"),
        (1.0, "tab:blue", "-", r"$Z=1\,Z_\odot$"),
        (3.0, "darkorange", "-", r"$Z=3\,Z_\odot$"),
        (5.0, "tab:red", "-", r"$Z=5\,Z_\odot$"),
    ]:
        tag = f"z{str(float(zm)).replace('.', 'p')}"
        Tu = npz[f"T_{tag}"]; Ru = npz[f"rho_{tag}"]; kR = npz[f"kR_{tag}"]
        ir = int(np.argmin(np.abs(Ru - 1e-8)))
        x_h = (1.0 - zm * float(npz["z_sun_sum"][0])) * 0.75
        kes = 0.2 * (1.0 + x_h)
        ax.loglog(Tu, kR[:, ir] / kes, color=col, ls=ls, lw=1.9, label=lbl)
    ax.axvspan(1e5, 4e5, color="gold", alpha=0.14, label="Fe-bump window")
    ax.axhline(1.0, color="k", ls=":", lw=0.8)
    ax.set_xlabel("Temperature $T$ [K]")
    ax.set_ylabel(r"Rosseland opacity $\kappa_R / \kappa_{\rm es}$")
    ax.set_title(r"(a) LANL TOPS/OPLIB $\kappa_R$ ($\rho=10^{-8}\,\mathrm{g\,cm^{-3}}$)")
    ax.legend(frameon=False, fontsize=7.8)
    ax.grid(alpha=0.25, which="both")

    ax = axes[1]
    Tu = npz["T_z1p0"]; Ru = npz["rho_z1p0"]; kR = npz["kR_z1p0"]; kP = npz["kP_z1p0"]
    kes = 0.2 * (1.0 + (1.0 - float(npz["z_sun_sum"][0])) * 0.75)
    for rho_t, col in [(1e-12, "b"), (1e-10, "g"), (1e-8, "r"), (1e-6, "k")]:
        ir = int(np.argmin(np.abs(Ru - rho_t)))
        ax.loglog(Tu, kR[:, ir] / kes, color=col, ls="-", lw=1.7, label=rf"$\kappa_R$ ($10^{{{int(np.log10(rho_t))}}}$)")
        ax.loglog(Tu, kP[:, ir] / kes, color=col, ls="--", lw=1.0, alpha=0.7)
    ax.set_xlabel("Temperature $T$ [K]")
    ax.set_ylabel(r"$\kappa / \kappa_{\rm es}$ (solid: $\kappa_R$, dashed: $\kappa_P$)")
    ax.set_title(r"(b) Solar ($Z=Z_\odot$) Rosseland vs Planck mean")
    ax.legend(frameon=False, fontsize=7.5)
    ax.grid(alpha=0.25, which="both")

    fig.tight_layout()
    fig.savefig(f"{FIGS}/fig2_tops_opacities.png")
    plt.close(fig)


def fig3_febump_phase():
    d = json.load(open(f"{DATA}/part2_febump_results.json"))
    cmap = ListedColormap(["#cbd5e1", "#2563eb", "#dc2626"])
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.2))
    panels = [
        (axes[0, 0], "es_b0_cool_R", r"(a) $\kappa_{\rm es}$ control, $\beta_{\rm mag}=0$"),
        (axes[0, 1], "Z1_b0_cool_R", r"(b) $Z=Z_\odot$, $\beta_{\rm mag}=0$, Rosseland"),
        (axes[1, 0], "Z3_b0_cool_R", r"(c) $Z=3Z_\odot$, $\beta_{\rm mag}=0$, Rosseland"),
        (axes[1, 1], "Z3_b1_cool_R", r"(d) $Z=3Z_\odot$, $\beta_{\rm mag}=1$ ($\kappa_{\rm es}$: 48/0/0)"),
    ]
    for ax, key, title in panels:
        pm = d["sweeps"][key]
        Rs = np.array(pm["R_rg"])
        Gs = np.array(pm["Gamma"])
        Zmat = np.array([[c["code"] for c in row] for row in pm["grid"]])
        Gmat = np.array([[c["Gamma_eff0"] for c in row] for row in pm["grid"]])
        cnt = pm["counts"]
        ax.pcolormesh(Rs, Gs, Zmat.T, cmap=cmap, vmin=-0.5, vmax=2.5, shading="nearest", alpha=0.85)
        # Overlay markers on cells with genuinely super-Eddington launch (Gamma_eff0 > 1.05)
        rr_mark, gg_mark = [], []
        for i, rv in enumerate(Rs):
            for j, gv in enumerate(Gs):
                if Gmat[i, j] > 1.05:
                    rr_mark.append(rv)
                    gg_mark.append(gv)
        if rr_mark:
            ax.scatter(rr_mark, gg_mark, s=42, marker="o", facecolors="white", edgecolors="#0f172a", linewidths=1.1, zorder=4, clip_on=False)
        ax.set_xscale("log")
        ax.set_xlabel(r"Launch radius $R_0 / r_g$ ($M_\bullet=10^8\,M_\odot$)")
        ax.set_ylabel(r"Eddington ratio $\Gamma = L/L_{\rm Edd}$")
        ax.set_title(f"{title}\n[no={cnt['no_launch']}, fail={cnt['failed']}, esc={cnt['escape']}; " + r"$\Gamma_{\rm eff,0}>1.05$: " + f"{cnt['geff0_gt_105']}]")
    handles = [
        Patch(color="#cbd5e1", label="No launch"),
        Patch(color="#2563eb", label="Failed wind (bound)"),
        Patch(color="#dc2626", label="Escaping wind"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="white", markeredgecolor="#0f172a",
               markeredgewidth=1.1, markersize=6.5, label=r"Strong launch ($\Gamma_{\rm eff,0}>1.05$)"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=True, bbox_to_anchor=(0.5, -0.02), fontsize=8.8)
    fig.tight_layout(rect=[0, 0.03, 1, 1])
    fig.savefig(f"{FIGS}/fig3_febump_phase.png")
    plt.close(fig)


def main():
    fig1_dust_phase()
    fig2_tops_opacities()
    fig3_febump_phase()
    print(f"Generated 3 figures in {FIGS}/")


if __name__ == "__main__":
    main()

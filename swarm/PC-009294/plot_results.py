#!/usr/bin/env python3
"""Generate publication-quality figures for PC-009294 from summary CSVs."""
import argparse, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})

RULE_STYLE = {
    (0.0, 0.0): ("#1f77b4", "o", "-", "(0, 0) unrestricted swap"),
    (0.0, 0.5): ("#ff7f0e", "s", "-", "(0, 0.5) 50% planar + swap"),
    (0.0, 0.8): ("#2ca02c", "^", "-", "(0, 0.8) 80% planar + swap"),
    (0.63, 0.0): ("#9467bd", "D", "--", "(0.63, 0) matched-$\\phi_g$ swap-rest."),
    (1.0, 0.0): ("#8c564b", "v", "-", "(1, 0) normal (no swaps)"),
    (1.0, 0.5): ("#d62728", "P", "--", "(1, 0.5) normal + 50% planar"),
}


def style_for(fR, fP):
    for (r, p), st in RULE_STYLE.items():
        if abs(fR - r) < 0.01 and abs(fP - p) < 0.01:
            return st
    return ("#333333", "x", ":", f"({fR}, {fP})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prefix", default="submission/PC-009294/data/summary")
    ap.add_argument("--fig-dir", default="submission/PC-009294/figures")
    args = ap.parse_args()
    os.makedirs(args.fig_dir, exist_ok=True)

    pts = pd.read_csv(args.prefix + "_points.csv")
    fdf = pd.read_csv(args.prefix + "_fragility.csv")
    rdf = pd.read_csv(args.prefix + "_fragility_rel.csv")

    main_pts = pts[(pts["N"] == 512) & (pts["dist"] == "power3") & (pts["mmsd"] == 0)]
    main_f = fdf[(fdf["N"] == 512) & (fdf["dist"] == "power3") & (fdf["mmsd"] == 0)]
    main_r = rdf[(rdf["N"] == 512) & (rdf["dist"] == "power3") & (rdf["mmsd"] == 0)]

    # Fig 1: Relaxation curves & Angell plots vs phi/phi_g and Z/Z_g
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2))
    tstar_ref = 5.5 if (main_f["log10_tau_star"] == 5.5).sum() >= 4 else 5.0
    ref_f = main_f[main_f["log10_tau_star"] == tstar_ref]

    for (fR, fP), sub in main_pts.groupby(["f_R", "f_P"]):
        sub = sub.sort_values("phi")
        sub = sub[np.isfinite(sub["log10_tau1"])]
        if len(sub) == 0:
            continue
        col, mk, ls, lbl = style_for(fR, fP)
        se = np.where(np.isfinite(sub["log10_tau1_se"]), sub["log10_tau1_se"], 0.0)
        axes[0].errorbar(sub["phi"], sub["log10_tau1"], yerr=se, color=col, marker=mk, ls=ls, label=lbl, ms=5, capsize=2)
        rr = ref_f[(np.abs(ref_f["f_R"] - fR) < 0.01) & (np.abs(ref_f["f_P"] - fP) < 0.01)]
        if len(rr):
            pg = float(rr["phi_g"].iloc[0])
            zg = float(rr["Z_g"].iloc[0])
            Z = np.where(np.isfinite(sub["Z_exp"]), sub["Z_exp"], sub["Z_lin"])
            axes[1].plot(sub["phi"] / pg, sub["log10_tau1"], color=col, marker=mk, ls=ls, label=f"{lbl} ($\\phi_g$={pg:.3f})", ms=5)
            axes[2].plot(Z / zg, sub["log10_tau1"], color=col, marker=mk, ls=ls, label=f"{lbl} ($Z_g$={zg:.1f})", ms=5)

    axes[0].set_xlabel(r"Packing fraction $\phi$")
    axes[0].set_ylabel(r"$\log_{10} \tau_\alpha$ (MC sweeps)")
    axes[0].set_title(r"(a) $\tau_\alpha(\phi)$ ($N=512$, $p(\sigma)\propto\sigma^{-3}$)")
    axes[0].axhline(tstar_ref, color="k", ls=":", lw=0.8)
    axes[0].legend(frameon=False, fontsize=7.5)
    axes[0].grid(alpha=0.25)

    axes[1].set_xlabel(r"$\phi / \phi_g$")
    axes[1].set_ylabel(r"$\log_{10} \tau_\alpha$")
    axes[1].set_title(rf"(b) Angell plot vs $\phi/\phi_g$ ($\log_{{10}}\tau_\alpha^*={tstar_ref}$)")
    axes[1].set_xlim(0.80, 1.05)
    axes[1].axhline(tstar_ref, color="k", ls=":", lw=0.8)
    axes[1].grid(alpha=0.25)

    axes[2].set_xlabel(r"$Z / Z_g$ ($Z = P/\rho k_B T$)")
    axes[2].set_ylabel(r"$\log_{10} \tau_\alpha$")
    axes[2].set_title(rf"(c) EOS-normalized Angell vs $Z/Z_g$ ($\log_{{10}}\tau_\alpha^*={tstar_ref}$)")
    axes[2].set_xlim(0.45, 1.15)
    axes[2].axhline(tstar_ref, color="k", ls=":", lw=0.8)
    axes[2].grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(args.fig_dir, "fig1_tau_and_angell.png"))
    plt.close(fig)

    # Fig 2: m_phi, m_Z, and clock-normalized m_phi_rel vs tau*
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2))
    for (fR, fP), sub in main_f.groupby(["f_R", "f_P"]):
        sub = sub.sort_values("log10_tau_star")
        col, mk, ls, lbl = style_for(fR, fP)
        axes[0].errorbar(sub["log10_tau_star"], sub["m_phi_quad"], yerr=sub["m_phi_se"], color=col, marker=mk, ls=ls, label=lbl, ms=5, capsize=2)
        axes[1].errorbar(sub["log10_tau_star"], sub["m_Z_quad"], yerr=sub["m_Z_se"], color=col, marker=mk, ls=ls, label=lbl, ms=5, capsize=2)
    for (fR, fP), sub in main_r.groupby(["f_R", "f_P"]):
        sub = sub.sort_values("log10_rel_star")
        col, mk, ls, lbl = style_for(fR, fP)
        axes[2].errorbar(sub["log10_rel_star"], sub["m_phi_rel_quad"], yerr=sub["m_phi_rel_se"], color=col, marker=mk, ls=ls, label=lbl, ms=5, capsize=2)

    axes[0].set_xlabel(r"$\log_{10} \tau_\alpha^*$")
    axes[0].set_ylabel(r"$m_\phi = d\log_{10}\tau_\alpha / d(\phi/\phi_g)|_{\phi_g}$")
    axes[0].set_title(r"(a) Raw fragility $m_\phi(\tau_\alpha^*)$")
    axes[0].legend(frameon=False, fontsize=7.5)
    axes[0].grid(alpha=0.25)

    axes[1].set_xlabel(r"$\log_{10} \tau_\alpha^*$")
    axes[1].set_ylabel(r"$m_Z = d\log_{10}\tau_\alpha / d(Z/Z_g)|_{Z_g}$")
    axes[1].set_title(r"(b) EOS-normalized fragility $m_Z(\tau_\alpha^*)$")
    axes[1].grid(alpha=0.25)

    axes[2].set_xlabel(r"$\log_{10}(\tau_\alpha / \tau_0)^*$")
    axes[2].set_ylabel(r"$m_\phi^{\rm rel} = d\log_{10}(\tau_\alpha/\tau_0)/d(\phi/\phi_g)$")
    axes[2].set_title(r"(c) Clock-normalized fragility ($\tau_0=6/k^2\mathrm{MSD}(1)$)")
    axes[2].grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(args.fig_dir, "fig2_fragility_vs_taustar.png"))
    plt.close(fig)

    # Fig 3: Subpopulation decoupling, KWW beta, chi4*, and FSS/uniform checks
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2))
    for (fR, fP, mmsd), sub in pts[(pts["N"] == 512) & (pts["dist"] == "power3") & (pts["f_P"] > 0)].groupby(["f_R", "f_P", "mmsd"]):
        sub = sub.sort_values("phi")
        sub = sub[np.isfinite(sub["planar_free_ratio"])]
        if len(sub) == 0:
            continue
        col, mk, ls, lbl = style_for(fR, fP)
        tag = f"{lbl} (match MSD)" if mmsd else lbl
        axes[0].plot(sub["phi"], sub["planar_free_ratio"], color=col, marker=mk, ls=":" if mmsd else ls, label=tag, ms=5)
    axes[0].axhline(1.5, color="k", ls=":", lw=0.8, label="bare 2D/3D step ratio 1.5")
    axes[0].axhline(1.0, color="gray", ls="-", lw=0.6)
    axes[0].set_xlabel(r"$\phi$")
    axes[0].set_ylabel(r"$\tau_{\rm planar} / \tau_{\rm free}$")
    axes[0].set_title("(a) Planar vs free decoupling")
    axes[0].legend(frameon=False, fontsize=7.5)
    axes[0].grid(alpha=0.25)

    for (fR, fP), sub in main_pts.groupby(["f_R", "f_P"]):
        sub = sub.sort_values("phi")
        sub = sub[np.isfinite(sub["beta1"])]
        if len(sub) == 0:
            continue
        col, mk, ls, lbl = style_for(fR, fP)
        axes[1].plot(sub["log10_tau1"], sub["beta1"], color=col, marker=mk, ls=ls, label=lbl, ms=5)
    axes[1].set_xlabel(r"$\log_{10} \tau_\alpha$")
    axes[1].set_ylabel(r"Stretching exponent $\beta$")
    axes[1].set_title(r"(b) KWW $\beta$ vs $\log_{10}\tau_\alpha$")
    axes[1].grid(alpha=0.25)

    # Panel (c): FSS & uniform dist comparison of m_phi at log10_tau_star = 4.5 or 5.0
    sub_fss = fdf[(fdf["log10_tau_star"] == 5.0) & (fdf["mmsd"] == 0) & (fdf["f_R"] == 0.0) & (fdf["f_P"].isin([0.0, 0.5]))]
    if len(sub_fss):
        for (dist, N), g in sub_fss.groupby(["dist", "N"]):
            g = g.sort_values("f_P")
            lbl = f"N={N}, {dist}"
            axes[2].errorbar(g["f_P"], g["m_phi_quad"], yerr=g["m_phi_se"], marker="o", label=lbl, capsize=3)
    axes[2].set_xticks([0.0, 0.5])
    axes[2].set_xticklabels(["(0, 0)", "(0, 0.5)"])
    axes[2].set_ylabel(r"$m_\phi$ at $\log_{10}\tau_\alpha^*=5.0$")
    axes[2].set_title("(c) Finite-size & distribution check")
    axes[2].legend(frameon=False, fontsize=8)
    axes[2].grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(args.fig_dir, "fig3_decoupling_and_fss.png"))
    plt.close(fig)

    # Fig 4: EOS validation & chi4*
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.0))
    for (fR, fP), sub in main_pts.groupby(["f_R", "f_P"]):
        sub = sub.sort_values("phi")
        col, mk, ls, lbl = style_for(fR, fP)
        Z = np.where(np.isfinite(sub["Z_exp"]), sub["Z_exp"], sub["Z_lin"])
        axes[0].plot(sub["phi"], Z, color=col, marker=mk, ls="none", label=lbl, ms=5)
        sub_c = sub[sub["fs1_min"] <= 0.42]
        axes[1].plot(sub_c["phi"], sub_c["chi4_star"], color=col, marker=mk, ls=ls, label=lbl, ms=5)
    bref = main_pts.sort_values("phi").drop_duplicates("phi")
    axes[0].plot(bref["phi"], bref["Z_BMCSL"], "k-", lw=1.2, label="BMCSL EOS")
    axes[0].set_xlabel(r"$\phi$")
    axes[0].set_ylabel(r"$Z = P/(\rho k_B T)$")
    axes[0].set_title("(a) Equilibrium EOS invariance across rules")
    axes[0].legend(frameon=False, fontsize=7.5)
    axes[0].grid(alpha=0.25)

    axes[1].set_xlabel(r"$\phi$")
    axes[1].set_ylabel(r"$\chi_4^*$")
    axes[1].set_title(r"(b) Dynamic susceptibility peak $\chi_4^*$")
    axes[1].grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(args.fig_dir, "fig4_eos_and_chi4.png"))
    plt.close(fig)
    print(f"Saved figures to {args.fig_dir}")


if __name__ == "__main__":
    main()

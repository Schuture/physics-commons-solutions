"""Generate summary figures for PC-003605 from submission/PC-003605/data/*.json."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")


def load(name):
    with open(os.path.join(DATA, name)) as f:
        return json.load(f)


def make_fig1():
    s1 = load("suite1_1d.json")
    s2 = load("suite2_2d_disk.json")

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))

    # (a) 1D dark-mode jump & catch-up for chi = 4 + 1e-4i and 4 + 1e-2i
    ax = axes[0, 0]
    for mname, col, lbl in [("vlowloss_diel", "#c0392b", r"$\chi=4+10^{-4}i$"),
                            ("lowloss_diel", "#2980b9", r"$\chi=4+10^{-2}i$"),
                            ("lossy_metal", "#2c3e50", r"$\chi=-4+2i$")]:
        rows = [r for r in s1["abs_sweep"] if r["mat"] == mname]
        Ls = [r["L"] for r in rows]
        Bg = [r["B_glob"] for r in rows]
        Bl = [r["B_loc"] for r in rows]
        Pb = [r["P_best"] for r in rows]
        ax.semilogy(Ls, Bg, "-", color=col, lw=2.0, label=f"{lbl} $B_{{\\rm glob}}$")
        ax.semilogy(Ls, Bl, "--", color=col, lw=1.6, label=f"{lbl} $B_{{\\rm loc}}$")
        ax.semilogy(Ls, Pb, "o", color=col, ms=4.5, alpha=0.85)
    # Add exact asymmetric Bragg cavity catchup points for vlowloss_diel
    sp = load("suite_polish.json")
    cu = sp["1d_catchup_bragg_exact"]
    ax.semilogy([r["L"] for r in cu], [r["P_best"] for r in cu], "o-", color="#c0392b", ms=4.5, lw=1.2, alpha=0.85, label=r"$\chi=4+10^{-4}i$ $P_{\rm Bragg}$")
    # Mark L_dark for chi'=4
    ld4 = [d["L_dark"] for d in s1["dark_thresholds"] if abs(d["chi_re"] - 4.0) < 1e-6][0]
    ax.axvline(ld4, color="#7f8c8d", ls=":", lw=1.5)
    ax.text(ld4 + 0.08, 3e-5, rf"$L_{{\rm dark}}={ld4:.3f}\lambda$", fontsize=8.5, color="#555")
    ax.set_xlabel(r"Slab thickness $L/\lambda$")
    ax.set_ylabel("Plane-wave absorptance $A$")
    ax.set_title(r"(a) 1D Slab Absorption: Jump at $L_{\rm dark}$ & Catch-up at $L_{\rm crit}$")
    ax.set_ylim(1e-5, 2.0)
    ax.set_xlim(0.0, 10.3)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7.0, ncol=2, loc="lower right")

    # (b) Exact L_dark(chi') threshold verification for chi' = 2, 4, 9
    ax = axes[0, 1]
    for d, col in zip(s1["dark_thresholds"], ["#27ae60", "#c0392b", "#8e44ad"]):
        Ld = d["L_dark"]
        xs = [p["L"] / Ld for p in d["points"]]
        bgs = [p["B_glob"] for p in d["points"]]
        bls = [p["B_loc"] for p in d["points"]]
        ax.semilogy(xs, bgs, "s-", color=col, lw=2.0, label=rf"$\chi'={d['chi_re']:.0f}$ ($L_{{\rm dark}}={Ld:.3f}\lambda$) $B_{{\rm glob}}$")
        ax.semilogy(xs, bls, "^--", color=col, lw=1.3, alpha=0.75)
    ax.axvline(1.0, color="k", ls=":", lw=1.5)
    ax.set_xlabel(r"Normalized size $L / L_{\rm dark}(\chi')$")
    ax.set_ylabel("Absorptance bounds (solid $B_{\\rm glob}$, dashed $B_{\\rm loc}$)")
    ax.set_title(r"(b) Collapse of $L_{\rm dark}$ Across Dielectric Contrasts ($\chi''=10^{-4}$)")
    ax.set_ylim(1e-5, 2.0)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7.8, loc="upper left")

    # (c) 2D TM Disk: ratio B_glob / B_loc_sh for LDOS and pw_abs
    ax = axes[1, 0]
    for obj, ls, mk in [("ldos", "-", "o"), ("pw_abs", "--", "s")]:
        for mname, col, lbl in [("vlowloss_diel", "#c0392b", r"$\chi=4+10^{-4}i$"),
                                ("lowloss_diel", "#2980b9", r"$\chi=4+10^{-2}i$"),
                                ("lossy_metal", "#2c3e50", r"$\chi=-4+2i$")]:
            rows = [r for r in s2[obj] if r["mat"] == mname]
            ax.plot([r["R"] for r in rows], [r["Bg_over_Bl"] for r in rows],
                    ls=ls, marker=mk, color=col, lw=1.6, ms=4.5,
                    label=f"{obj} {lbl}")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_yscale("log")
    ax.set_ylim(0.85, 550.0)
    ax.set_xlabel(r"Disk radius $R/\lambda$")
    ax.set_ylabel(r"Ratio $B_{\rm glob} / B_{\rm loc,shell}$ (log)")
    ax.set_title(r"(c) 2D TM Disk: Peak Near $L_{\rm dark}$, Return to $O(1)$")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7.2, loc="upper right", ncol=2)

    # (d) 2D TM Disk: Airy asymptotic convergence of B_glob^real / (2R) -> 1 (abs) and 4 (ext)
    ax = axes[1, 1]
    for mname, col, lbl in [("lossy_metal", "#2c3e50", r"$-4+2i$"),
                            ("mod_diel", "#27ae60", r"$4+0.1i$"),
                            ("lowloss_diel", "#2980b9", r"$4+10^{-2}i$"),
                            ("vlowloss_diel", "#c0392b", r"$4+10^{-4}i$")]:
        rows = [r for r in s2["angle_int"] if r["mat"] == mname]
        ax.semilogx([r["R"] for r in rows], [r["B_abs_norm"] for r in rows], "o-", color=col, lw=1.6, ms=4.5, label=rf"$\Phi_{{\rm M19}}/2R$ ({lbl})")
        ax.semilogx([r["R"] for r in rows], [r["Mie_abs_norm"] for r in rows], "^--", color=col, lw=1.1, ms=3.5, alpha=0.7)
    ax.axhline(1.0, color="k", ls=":", lw=1.4, label="Ray-optics limit (1.0)")
    ax.set_xlabel(r"Disk radius $R/\lambda$")
    ax.set_ylabel(r"Normalized absorption $\sigma_{\rm abs} / (2R)$")
    ax.set_title(r"(d) 2D TM Absorption: Ray-Optics Asymptote")
    ax.set_ylim(0.0, 4.5)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7.2, loc="upper right")

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig1_dark_mode_and_asymptotics.png"), dpi=180)
    plt.close(fig)


def make_fig2():
    s2 = load("suite2_2d_disk.json")
    s3 = load("suite3_2d_te.json")
    s4 = load("suite4_3d_sphere.json")

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))

    # (a) 2D TE spectral half-space (L=inf) dielectric vs plasmonic
    ax = axes[0, 0]
    diel = sorted([r for r in s3["spectral_hs"] if r["chi_re"] > 0], key=lambda r: r["chi_im"])
    plas = [r for r in s3["spectral_hs"] if r["chi_re"] < 0]
    ax.loglog([r["chi_im"] for r in diel], [r["Bg_over_Bl"] for r in diel], "o-", color="#c0392b", lw=2.0, ms=6, label=r"Dielectric $\chi=5+i\chi''$ (Thm. 3)")
    ax.loglog([r["chi_im"] for r in diel], [0.55 / (r["chi_im"] ** 2) for r in diel], ":", color="#7f8c8d", lw=1.5, label=r"$\propto (\chi'')^{-2}$ scaling")
    for r in plas:
        ax.plot(r["chi_im"], r["Bg_over_Bl"], "s", color="#2980b9", ms=8, label=rf"Plasmonic $\chi={r['chi_re']:.0f}+{r['chi_im']}i$")
    ax.set_xlabel(r"Material loss $\chi'' = \mathrm{Im}\,\chi$")
    ax.set_ylabel(r"Ratio $B_{\rm glob} / B_{\rm loc}$")
    ax.set_title(r"(a) 2D TE Half-Space ($k_\parallel\!=\!10k_0$, $d\!=\!0.05\lambda$)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7.8, loc="upper right")

    # (b) Real-space 2D TE L x L square (d=0.03*lam)
    ax = axes[0, 1]
    for chi_im, col in [(1e-4, "#c0392b"), (1e-2, "#e67e22"), (1e-1, "#27ae60"), (1.0, "#2c3e50")]:
        rows = [r for r in s3["realspace_square"] if r["chi_re"] > 0 and abs(r["chi_im"] - chi_im) < 1e-12]
        ax.semilogy([r["L"] for r in rows], [r["B_glob"] for r in rows], "o-", color=col, lw=1.8, label=rf"$\chi=5+{chi_im:g}i$ $B_{{\rm glob}}$")
        ax.semilogy([r["L"] for r in rows], [r["B_loc_pix"] for r in rows], "^--", color=col, lw=1.3, alpha=0.8)
    pr = [r for r in s3["realspace_square"] if r["chi_re"] < 0]
    ax.semilogy([r["L"] for r in pr], [r["B_glob"] for r in pr], "s-", color="#2980b9", lw=1.6, label=r"Plasmonic $-2+0.1i$")
    ax.set_xlabel(r"Square side $L/\lambda$")
    ax.set_ylabel(r"Total Purcell bound ($B_{\rm glob}$ solid, $B_{\rm loc,pix}$ dashed)")
    ax.set_title(r"(b) Real-Space 2D TE Square ($d=0.03\lambda$): Jump Above $L_{\rm dark}$")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7.2, loc="upper left", ncol=2)

    # (c) 2D TM 1 -> (2M_t + 1) power splitter
    ax = axes[1, 0]
    for R, col in [(0.25, "#c0392b"), (0.50, "#2980b9"), (1.00, "#27ae60")]:
        rows = [r for r in s2["splitter"] if abs(r["R"] - R) < 1e-6]
        ax.plot([r["M_t"] for r in rows], [r["err_loc_sh"] for r in rows], "o-", color=col, lw=1.8, label=rf"$R={R:.2f}\lambda$ ($k_0R={2*np.pi*R:.1f}$) $B_{{\rm loc,sh}}$")
        ax.plot([r["M_t"] for r in rows], [r["err_glob"] for r in rows], "s--", color=col, lw=1.4, alpha=0.75, label=rf"$R={R:.2f}\lambda$ $B_{{\rm glob}}$")
    ax.set_xlabel(r"Target angular channel cutoff $M_t$ ($1 \to 2M_t+1$ splitter)")
    ax.set_ylabel(r"Certified lower bound on relative error $\|S-S_{\rm target}\|^2$")
    ax.set_title(r"(c) Super-Diffractive Power Splitter ($\chi=11+10^{-3}i$, Thm. 4)")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7.0, loc="upper left", ncol=2)

    # (d) 3D Sphere exact VSH Q_abs vs 3D Mie
    ax = axes[1, 1]
    for mname, col, lbl in [("gold_like", "#d4ac0d", r"$-10+1i$"),
                            ("lossy_diel", "#2c3e50", r"$4+1i$"),
                            ("mod_diel", "#27ae60", r"$4+0.1i$"),
                            ("vlowloss_diel", "#c0392b", r"$4+10^{-4}i$")]:
        rows = [r for r in s4["rows"] if r["mat"] == mname]
        ax.semilogx([r["R"] for r in rows], [r["B_rp_Qabs"] for r in rows], "o-", color=col, lw=1.8, label=rf"3D $B_{{\rm glob}}^{{\rm real}}$ ({lbl})")
        ax.semilogx([r["R"] for r in rows], [r["Mie_Qabs"] for r in rows], "^--", color=col, lw=1.2, alpha=0.75)
    ax.axhline(1.0, color="k", ls=":", lw=1.4, label="Blackbody limit (1.0)")
    ax.set_xlabel(r"Sphere radius $R/\lambda$")
    ax.set_ylabel(r"Absorption efficiency $Q_{\rm abs} = \sigma_{\rm abs}/(\pi R^2)$")
    ax.set_title(r"(d) 3D Sphere: Exact VSH Bound vs 3D Mie (dashed)")
    ax.set_ylim(0.0, 4.2)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7.2, loc="upper right")

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_te_splitter_and_3d.png"), dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    print("Saved fig1_dark_mode_and_asymptotics.png and fig2_te_splitter_and_3d.png")

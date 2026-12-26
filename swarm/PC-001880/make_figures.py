#!/usr/bin/env python3
"""Generate summary plots for PC-001880 submission."""
import csv, json, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 10, "axes.labelsize": 11, "legend.fontsize": 8.5, "figure.dpi": 150})

def load_csv(path):
    rows = []
    with open(path) as f:
        r = csv.DictReader(f)
        for row in r:
            rows.append({k: float(v) for k, v in row.items()})
    return rows

def main(out_dir="figs"):
    os.makedirs(out_dir, exist_ok=True)

    # Fig 1: Jamming plane (phi_j, gamma_j)
    fig, ax = plt.subplots(figsize=(6.8, 4.6))
    # Jin & Yoshino (2021) approximate digitized anchor points from arXiv:2003.10814 Table 1/2 & Jplane_comparison_v4
    ax.scatter([0.655], [0.0], s=80, marker="s", color="k", zorder=6, label="Jin & Yoshino MRJ (0.655)")
    ax.scatter([0.690], [0.0], s=80, marker="^", color="#1f77b4", zorder=6, label=r"Jin & Yoshino $\varphi_{\rm IJ}^\infty(0.643)=0.690$")
    ax.scatter([0.695], [0.0], s=80, marker="D", color="#9467bd", zorder=6, label=r"Jin & Yoshino $\varphi_{\rm IJ}^{\max}(0.655)=0.695$")
    ax.scatter([0.7202], [0.0], s=95, marker="*", color="#d62728", zorder=7, label=r"Berthier et al. (2024) cSwap $N{=}1000$ (0.7202)")

    if os.path.exists("sj_n500_eq643.csv"):
        r = [x for x in load_csv("sj_n500_eq643.csv") if x["jammed"] == 1]
        if r:
            ax.plot([x["phi"] for x in r], [x["gamma_j"] for x in r], "o-", color="#1f77b4", ms=5, lw=1.6, label=r"This work: $\varphi_{\rm eq}=0.643$ ($N=500$, AQS)")
    if os.path.exists("sj_n500_slow.csv"):
        r = [x for x in load_csv("sj_n500_slow.csv") if x["jammed"] == 1]
        if r:
            phis = [x["phi"] for x in r]; gams = [x["gamma_j"] for x in r]
            ax.plot(phis, gams, "s-", color="#2ca02c", ms=5.5, lw=1.8, label=r"This work: cSwap+MMC+ECMC $N=500$ ($\varphi_J^0=0.7107$)")
    if os.path.exists("sj_n1000_slow.csv"):
        r = [x for x in load_csv("sj_n1000_slow.csv") if x["jammed"] == 1]
        if r:
            phis = [x["phi"] for x in r]; gams = [x["gamma_j"] for x in r]
            ax.plot(phis, gams, "^-", color="#ff7f0e", ms=6, lw=1.9, label=r"This work: cSwap+MMC+ECMC $N=1000$ SJ-boundary")
    if os.path.exists("sj_n500_neg.csv"):
        r = [x for x in load_csv("sj_n500_neg.csv") if x["jammed"] == 1]
        if r:
            ax.plot([x["phi"] for x in r], [abs(x["gamma_j"]) for x in r], "x--", color="#17becf", ms=6, lw=1.2, label=r"This work: $-\gamma$ check ($N=500$)")

    ax.axvline(0.6471, color="gray", ls=":", lw=1.1, label=r"Random-assigned FCC $N=864$ (0.6471)")
    ax.axvline(0.7405, color="#8c564b", ls="--", lw=1.2, label=r"Monodisperse/frac. FCC (0.7405)")
    ax.axvline(0.7428, color="#e377c2", ls="-.", lw=1.2, label=r"Frac. $\mathrm{AlB}_2$+FCC mix (0.7428)")

    ax.set_xlabel(r"Packing fraction $\varphi_j$")
    ax.set_ylabel(r"Jamming shear strain $\gamma_j$")
    ax.set_title(r"High-density boundary of the Jin–Yoshino ($c=0.45$) jamming plane")
    ax.set_xlim(0.643, 0.748)
    ax.set_ylim(-0.008, 0.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.5)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig1_jamming_plane.png"))
    plt.close(fig)

    # Fig 2: Compression trajectories, cSwap rank jump cdr, and physical J-line
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    specs = [
        ("tls5_n500_r1e5.csv", r"$N=500,\;r=10^{-5}$", "#1f77b4", "-"),
        ("tls5_n500_r2e6.csv", r"$N=500,\;r=2\times 10^{-6}$", "#2ca02c", "-"),
        ("tls5_n500_slow.csv", r"$N=500,\;r=4\times 10^{-7}$", "#2ca02c", "--"),
        ("tls5_n1000_r2e6_s501.csv", r"$N=1000,\;r=2\times 10^{-6}$", "#ff7f0e", "-"),
        ("tls5_n1000_slow.csv", r"$N=1000,\;r=5\times 10^{-7}$", "#d62728", "--"),
        ("tls5_n2000_r2e6_s601.csv", r"$N=2000,\;r=2\times 10^{-6}$", "#9467bd", "-"),
        ("tls5_n4000_r5e6_s701.csv", r"$N=4000,\;r=5\times 10^{-6}$", "#8c564b", ":"),
    ]
    for fn, lab, col, ls in specs:
        if os.path.exists(fn):
            rows = load_csv(fn)
            sw = np.array([x["sweep"] for x in rows])
            ph = np.array([x["phi"] for x in rows])
            cd = np.array([x["cdr"] for x in rows])
            m = ph >= 0.65
            axes[0].plot(sw[m] / 1e5, ph[m], ls=ls, color=col, lw=1.6, label=lab)
            axes[1].plot(ph[m], cd[m], ls=ls, color=col, lw=1.6, label=lab)
    axes[0].axhline(0.7202, color="#d62728", ls=":", lw=1.0, alpha=0.7)
    axes[0].set_xlabel(r"Sweeps ($\times 10^5$)")
    axes[0].set_ylabel(r"Packing fraction $\varphi$")
    axes[0].set_title("(a) Compression trajectories")
    axes[0].legend(fontsize=7.2, loc="lower right")
    axes[0].grid(alpha=0.25)

    axes[1].set_xlabel(r"Packing fraction $\varphi$")
    axes[1].set_ylabel(r"Mean cSwap rank jump $\langle \Delta r \rangle$")
    axes[1].set_title("(b) cSwap discrete-rank freeze-out")
    axes[1].set_xlim(0.65, 0.720)
    axes[1].grid(alpha=0.25)

    if os.path.exists("jline_n1000.csv"):
        rows = load_csv("jline_n1000.csv")
        if rows:
            pe = [x["phi_eq"] for x in rows]
            pi = [x["phi_IJ"] for x in rows]
            axes[2].plot(pe, pi, "o-", color="#d62728", ms=5.5, lw=1.7, label=r"This work ($N=1000$, ARC)")
    axes[2].scatter([0.643, 0.655], [0.690, 0.695], marker="^", s=65, color="#1f77b4", label="Jin & Yoshino (2021)")
    axes[2].plot([0.60, 0.71], [0.60, 0.71], "k:", lw=1.0, alpha=0.5, label=r"$\varphi_{\rm IJ}=\varphi_{\rm eq}$")
    axes[2].set_xlabel(r"Parent density $\varphi_{\rm eq}$")
    axes[2].set_ylabel(r"Physical ARC $\varphi_{\rm IJ}$")
    axes[2].set_title("(c) State-following J-line")
    axes[2].legend(fontsize=7.8)
    axes[2].grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig2_scaling_and_convergence.png"))
    plt.close(fig)

    # Fig 3: Contact cutoff plateau, moduli scaling, and Q6w order map
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    cert_files = [
        ("certs/cert_n500_iso.json", r"$N=500$ iso", "#2ca02c", "o"),
        ("certs/cert_n1000_iso.json", r"$N=1000$ iso", "#d62728", "s"),
        ("certs/cert_n2000_iso.json", r"$N=2000$ iso", "#9467bd", "^"),
        ("certs/cert_n500_sj700.json", r"$N=500$ SJ ($\varphi{=}0.700$)", "#1f77b4", "D"),
    ]
    for fn, lab, col, mk in cert_files:
        if not os.path.exists(fn):
            continue
        d = json.load(open(fn))
        cp = d["contact_plateau"]
        cs = sorted([(float(k), v["Z_nr"], v["f_ratt"]) for k, v in cp.items() if v["n_nr"] > 0])
        if cs:
            axes[0].semilogx([x[0] for x in cs], [x[1] for x in cs], mk + "-", color=col, ms=4.5, lw=1.4, label=lab)
        ms = d.get("moduli_scaling", {})
        pts = sorted([(float(k), v["B"], v["G"]) for k, v in ms.items() if v["B"] > 0 and v["G"] > 0])
        if pts:
            dp = np.array([x[0] for x in pts])
            Bv = np.array([x[1] for x in pts])
            Gv = np.array([x[2] for x in pts])
            axes[1].loglog(dp, Bv, mk + "-", color=col, ms=5, lw=1.4, label=f"B: {lab}")
            axes[1].loglog(dp, Gv, mk + "--", color=col, ms=5, lw=1.2, alpha=0.85, label=f"G: {lab}")
        if "order_and_fractionation" in d:
            axes[2].scatter([d["phi"]], [d["order_and_fractionation"]["Q6w_mean"]], s=65, marker=mk, color=col, label=lab)

    axes[0].axhline(6.0, color="k", ls=":", lw=1.1, label=r"$Z_{\rm iso}=6$")
    axes[0].set_xlabel(r"Gap cutoff $C$")
    axes[0].set_ylabel(r"Non-rattler coordination $Z_{\rm nr}(C)$")
    axes[0].set_title(r"(a) Cutoff-dependent $Z_{\rm nr}(C)$")
    axes[0].legend(fontsize=7.3)
    axes[0].grid(alpha=0.25, which="both")

    dref = np.array([1e-5, 1e-4, 1e-3])
    axes[1].loglog(dref, 0.55 * dref**0.5, "k:", lw=1.1, label=r"$\propto \Delta\varphi^{1/2}$")
    axes[1].set_xlabel(r"Overcompression $\Delta\varphi$")
    axes[1].set_ylabel(r"Moduli $B, G$")
    axes[1].set_title("(b) Harmonic moduli scaling")
    axes[1].legend(fontsize=6.6, ncol=2)
    axes[1].grid(alpha=0.25, which="both")

    axes[2].axhline(0.574524, color="#8c564b", ls="--", lw=1.2, label="FCC mono (0.5745)")
    axes[2].axhspan(0.368, 0.390, color="#1f77b4", alpha=0.12, label="Jin–Yoshino amorphous")
    axes[2].set_xlabel(r"Packing fraction $\varphi$")
    axes[2].set_ylabel(r"Voronoi-weighted $Q_6^{\rm w}$")
    axes[2].set_title(r"(c) Amorphous order map $Q_6^{\rm w}(\varphi)$")
    axes[2].set_ylim(0.34, 0.60)
    axes[2].legend(fontsize=7.4, loc="center right")
    axes[2].grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig3_rigidity_and_order.png"))
    plt.close(fig)
    print("Generated figures in", out_dir)

if __name__ == "__main__":
    main()

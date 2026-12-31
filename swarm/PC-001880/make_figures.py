#!/usr/bin/env python3
"""Generate summary plots for PC-001880 submission."""
import csv, json, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 10, "axes.labelsize": 11, "legend.fontsize": 8.0, "figure.dpi": 150})

def load_csv(path):
    rows = []
    with open(path) as f:
        r = csv.DictReader(f)
        for row in r:
            rows.append({k: float(v) for k, v in row.items()})
    return rows

def load_sj_xy(path):
    if not os.path.exists(path):
        return None, None
    r = [x for x in load_csv(path) if x["jammed"] == 1]
    if not r:
        return None, None
    return np.array([x["phi"] for x in r]), np.array([abs(x["gamma_j"]) for x in r])

def main(out_dir="figs"):
    os.makedirs(out_dir, exist_ok=True)

    # Fig 1: Two-panel high-density jamming plane & finite-size / +/-gamma symmetry check
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6))

    # Panel (a): Full jamming plane context
    ax = axes[0]
    ax.scatter([0.655], [0.0], s=70, marker="s", color="k", zorder=6, label="Jin & Yoshino MRJ (0.655)")
    ax.scatter([0.690], [0.0], s=70, marker="^", color="#1f77b4", zorder=6, label=r"Jin & Yoshino $\varphi_{\rm IJ}^\infty(0.643)=0.690$")
    ax.scatter([0.695], [0.0], s=70, marker="D", color="#9467bd", zorder=6, label=r"Jin & Yoshino $\varphi_{\rm IJ}^{\max}(0.655)=0.695$")
    ax.scatter([0.7202], [0.0], s=95, marker="*", color="#d62728", zorder=7, label=r"Berthier et al. (2024) cSwap $N{=}1000$ (0.7202)")

    x, y = load_sj_xy("sj_n500_eq643.csv")
    if x is not None:
        ax.plot(x, y, "o-", color="#1f77b4", ms=5, lw=1.6, label=r"This work: $\varphi_{\rm eq}=0.643$ ($N=500$, AQS)")

    for fn, lab, col, mk in [
        ("sj_n250_slow.csv", r"This work: $N=250$ ($+\gamma$, $\varphi_J^0=0.7081$)", "#7f7f7f", "v"),
        ("sj_n500_slow.csv", r"This work: $N=500$ ($+\gamma$, $\varphi_J^0=0.7107$)", "#2ca02c", "s"),
        ("sj_n1000_slow.csv", r"This work: $N=1000$ ($+\gamma$, $\varphi_J^0=0.7107$)", "#ff7f0e", "^"),
        ("sj_n2000_slow.csv", r"This work: $N=2000$ ($+\gamma$, $\varphi_J^0=0.7108$)", "#9467bd", "o"),
    ]:
        x, y = load_sj_xy(fn)
        if x is not None:
            ax.plot(x, y, mk + "-", color=col, ms=4.8, lw=1.6, label=lab)

    ax.axvline(0.6471, color="gray", ls=":", lw=1.0, label=r"Random-assigned FCC $N=864$ (0.6471)")
    ax.axvline(0.7405, color="#8c564b", ls="--", lw=1.1, label=r"Monodisperse/frac. FCC (0.7405)")
    ax.axvline(0.7428, color="#e377c2", ls="-.", lw=1.1, label=r"Frac. $\mathrm{AlB}_2$+FCC mix (0.7428)")

    ax.set_xlabel(r"Packing fraction $\varphi_j$")
    ax.set_ylabel(r"Jamming shear strain $|\gamma_j|$")
    ax.set_title(r"(a) Jin–Yoshino ($c=0.45$) jamming plane")
    ax.set_xlim(0.643, 0.748)
    ax.set_ylim(-0.008, 0.22)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=6.9)
    ax.grid(alpha=0.25)

    # Panel (b): Zoom on high-density shear-jamming lines: +/- gamma symmetry & N-scaling
    ax2 = axes[1]
    specs_b = [
        ("sj_n250_slow.csv", "sj_n250_neg.csv", r"$N=250$", "#7f7f7f", "v"),
        ("sj_n500_slow.csv", "sj_n500_neg.csv", r"$N=500$", "#2ca02c", "s"),
        ("sj_n1000_slow.csv", "sj_n1000_neg.csv", r"$N=1000$", "#ff7f0e", "^"),
        ("sj_n2000_slow.csv", "sj_n2000_neg.csv", r"$N=2000$", "#9467bd", "o"),
    ]
    for fp, fn, lab, col, mk in specs_b:
        xp, yp = load_sj_xy(fp)
        if xp is not None:
            ax2.plot(xp, yp, mk + "-", color=col, ms=5.0, lw=1.6, label=lab + r" ($+\gamma$)")
        xn, yn = load_sj_xy(fn)
        if xn is not None:
            ax2.plot(xn, yn, mk + "--", color=col, ms=4.2, lw=1.2, alpha=0.80, mfc="none", label=lab + r" ($-\gamma$)")

    # Overlay symmetrized mean of extra N=500 independent seeds (s2, s3)
    for idx, (fp, fn) in enumerate([
        ("sj_n500_s2_pos.csv", "sj_n500_s2_neg.csv"),
        ("sj_n500_s3_pos.csv", "sj_n500_s3_neg.csv"),
    ]):
        xp, yp = load_sj_xy(fp)
        xn, yn = load_sj_xy(fn)
        if xp is not None and xn is not None and len(xp) == len(xn):
            lab_s = r"$N=500$ s2, s3 (sym.)" if idx == 0 else None
            ax2.plot(xp, 0.5 * (yp + yn), "d:", color="#1b7837", ms=3.8, lw=1.25, alpha=0.85, label=lab_s)

    ax2.set_xlabel(r"Packing fraction $\varphi_j$")
    ax2.set_ylabel(r"Jamming shear strain $|\gamma_j|$")
    ax2.set_title(r"(b) Finite-size scaling & $\pm\gamma$ symmetry ($N=250$–$2000$)")
    ax2.set_xlim(0.672, 0.713)
    ax2.set_ylim(-0.004, 0.145)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.4, ncol=2)
    ax2.grid(alpha=0.25)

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
    axes[0].axhline(0.7202, color="#d62728", ls=":", lw=1.1, alpha=0.8, label=r"Berthier et al. (0.7202)")
    axes[0].set_xlabel(r"Sweeps ($\times 10^5$)")
    axes[0].set_ylabel(r"Packing fraction $\varphi$")
    axes[0].set_title("(a) Parent compression trajectories")
    axes[0].legend(fontsize=6.8, loc="lower right")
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

    # Fig 3: Contact cutoff plateau, moduli scaling, and Q6w order map (isotropic + sheared)
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    cert_files = [
        ("certs/cert_n500_iso.json", r"$N=500$ iso", "#2ca02c", "o"),
        ("certs/cert_n1000_iso.json", r"$N=1000$ iso", "#d62728", "s"),
        ("certs/cert_n2000_iso.json", r"$N=2000$ iso", "#9467bd", "^"),
        ("certs/cert_n500_sj700.json", r"$N=500$ SJ ($\varphi{=}0.700$)", "#1f77b4", "D"),
        ("certs/cert_n500_sj685.json", r"$N=500$ SJ ($\varphi{=}0.685$)", "#17becf", "P"),
        ("certs/cert_n1000_sj700.json", r"$N=1000$ SJ ($\varphi{=}0.700$)", "#ff7f0e", "X"),
        ("certs/cert_n2000_sj700.json", r"$N=2000$ SJ ($\varphi{=}0.700$)", "#e377c2", "*"),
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
        pts = sorted([(float(k), v["B"], v["G"]) for k, v in ms.items() if v.get("B", 0) > 0 and v.get("G", 0) > 0 and v.get("n_neg_nonrot", 1) == 0])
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
    axes[0].set_title(r"(a) Cutoff $Z_{\rm nr}(C)$: cSwap vs AQS shear")
    axes[0].legend(fontsize=6.6, loc="upper left")
    axes[0].grid(alpha=0.25, which="both")

    dref = np.array([1e-5, 1e-4, 1e-3])
    axes[1].loglog(dref, 0.55 * dref**0.5, "k:", lw=1.1, label=r"$\propto \Delta\varphi^{1/2}$")
    axes[1].set_xlabel(r"Overcompression $\Delta\varphi$")
    axes[1].set_ylabel(r"Moduli $B, G$")
    axes[1].set_title("(b) Harmonic moduli scaling")
    axes[1].legend(fontsize=5.8, ncol=2, loc="lower right")
    axes[1].grid(alpha=0.25, which="both")

    axes[2].axhline(0.574524, color="#8c564b", ls="--", lw=1.2, label="FCC mono (0.5745)")
    axes[2].axhspan(0.368, 0.390, color="#1f77b4", alpha=0.12, label="Jin–Yoshino amorphous")
    axes[2].set_xlabel(r"Packing fraction $\varphi$")
    axes[2].set_ylabel(r"Voronoi-weighted $Q_6^{\rm w}$")
    axes[2].set_title(r"(c) Amorphous order map $Q_6^{\rm w}(\varphi)$")
    axes[2].set_xlim(0.680, 0.715)
    axes[2].set_ylim(0.34, 0.60)
    axes[2].legend(fontsize=6.7, loc="center left")
    axes[2].grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig3_rigidity_and_order.png"))
    plt.close(fig)
    print("Generated figures in", out_dir)

if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-003915."""
import glob
import os
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def load_summaries(paths):
    rows = []
    for path in paths:
        if not os.path.exists(path):
            continue
        with open(path) as fp:
            for line in fp:
                if not line.startswith("# SUMMARY "):
                    continue
                kv = dict(re.findall(r"(\w+)=([^\s]+)", line))
                if "mode" not in kv or "phi" not in kv:
                    continue
                def pv(k):
                    s = kv.get(k, "nan")
                    return float(s.split("(")[0])
                def pse(k):
                    s = kv.get(k, "")
                    return float(s.split("(")[1].rstrip(")")) if "(" in s else np.nan
                rows.append({
                    "mode": kv["mode"], "phi": float(kv["phi"]), "v0": float(kv["v0"]),
                    "M": int(kv.get("M", "0")), "conv": int(kv.get("conv", "0")),
                    "c": pv("c"), "c_se": pse("c"), "p": pv("p"), "p_se": pse("p"),
                    "e": pv("e"), "sig_dir": pv("sig_dir"), "sig_dir_se": pse("sig_dir"),
                    "sig_MR": pv("sig_MR"), "sig_RF": pv("sig_RF"),
                    "D_na_v": pv("D_na_v"), "zeta_eff": pv("zeta_eff"),
                })
    best = {}
    for r in rows:
        k = (r["mode"], r["phi"], r["v0"])
        if k not in best or (r["conv"], r["M"]) >= (best[k]["conv"], best[k]["M"]):
            best[k] = r
    return best

def main():
    outdir = os.environ.get("FIG_DIR", "figs")
    datadir = os.environ.get("DATA_DIR", "data_v2")
    os.makedirs(outdir, exist_ok=True)
    logs = sorted(glob.glob(os.path.join(datadir, "block*.log")))
    best = load_summaries(logs)
    if not best:
        print("No summary logs found in", datadir)
        return

    phis_plot = [p for p in [2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 14.0, 20.0]
                 if any(k[1] == p for k in best)]
    cmap = plt.cm.viridis(np.linspace(0.08, 0.92, max(len(phis_plot), 1)))

    # Fig 1: Flow curves sigma_MR(v0) RF (solid) vs SH (dashed/open)
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.5))
    ax = axes[0]
    for col, phi in zip(cmap, phis_plot):
        for mode, ls, mk, fc in [("RF", "-", "o", col), ("SH", "--", "s", "none")]:
            pts = sorted([(k[2], v["sig_MR"]) for k, v in best.items() if k[0] == mode and k[1] == phi])
            if not pts:
                continue
            vs, ss = zip(*pts)
            lbl = f"$\\hat\\varphi={phi:g}$" if mode == "RF" else None
            ax.loglog(vs, ss, ls=ls, marker=mk, color=col, mfc=fc, ms=5.5, lw=1.5, label=lbl)
    ax.set_xlabel("Matched drive speed $v_0$ ($\\dot\\gamma$ for SH, $\\hat f_0/\\hat\\zeta_{\\rm eff}$ for RF)")
    ax.set_ylabel("Conjugate interaction stress $\\hat\\sigma_{\\rm MR}$")
    ax.set_title("Flow curves: RF (solid/filled) vs SH (dashed/open)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8, ncol=2, loc="lower right")

    ax = axes[1]
    for col, phi in zip(cmap, phis_plot):
        pts = []
        for v0 in sorted({k[2] for k in best if k[1] == phi}):
            r, s = best.get(("RF", phi, v0)), best.get(("SH", phi, v0))
            if r and s:
                pts.append((v0, r["sig_MR"] / s["sig_MR"], s["p"] / r["p"]))
        if pts:
            vs, rs, ps = zip(*pts)
            ax.semilogx(vs, rs, "-o", color=col, ms=5, lw=1.4, label=f"$\\hat\\varphi={phi:g}$")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_xlabel("Matched drive speed $v_0$")
    ax.set_ylabel("Stress ratio $\\hat\\sigma_{\\rm RF} / \\hat\\sigma_{\\rm SH}$")
    ax.set_title("Drive-scale-matched stress ratio vs $v_0$")
    ax.set_ylim(0.75, 1.35)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8, ncol=2)
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "fig1_flow_curves.png"), dpi=160)
    plt.close()

    # Fig 2: Pressure ratio p_SH / p_RF, coordination c(v0), and D_na/v0
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    for col, phi in zip(cmap, phis_plot):
        vs = sorted({k[2] for k in best if k[1] == phi})
        pts_pr, pts_c, pts_d = [], [], []
        for v0 in vs:
            r, s = best.get(("RF", phi, v0)), best.get(("SH", phi, v0))
            if r and s:
                pts_pr.append((v0, s["p"] / r["p"]))
            if r:
                pts_c.append((v0, r["c"]))
                pts_d.append((v0, r["D_na_v"]))
        if pts_pr:
            x, y = zip(*pts_pr)
            axes[0].semilogx(x, y, "-o", color=col, ms=4.5, label=f"${phi:g}$")
        if pts_c:
            x, y = zip(*pts_c)
            axes[1].semilogx(x, y, "-o", color=col, ms=4.5, label=f"${phi:g}$")
        if pts_d:
            x, y = zip(*pts_d)
            axes[2].loglog(x, y, "-o", color=col, ms=4.5, label=f"${phi:g}$")
    axes[0].axhline(np.sqrt(2.0 / np.pi), color="r", ls="--", lw=1.0, label="$\\sqrt{2/\\pi}$")
    axes[0].axhline(1.0, color="k", ls=":", lw=1.0)
    axes[0].set_xlabel("$v_0$"); axes[0].set_ylabel("$\\hat p_{\\rm SH} / \\hat p_{\\rm RF}$")
    axes[0].set_title("Pressure ratio: dilute $\\sqrt{2/\\pi}$ vs dense $\\to 1$")
    axes[0].legend(fontsize=7.5, ncol=2); axes[0].grid(True, alpha=0.25)

    axes[1].axhline(1.0, color="r", ls="--", lw=1.0, label="isostatic $c=1$")
    axes[1].set_xlabel("$v_0$"); axes[1].set_ylabel("$c = z/(2d)$ (RF)")
    axes[1].set_title("Coordination vs $v_0$")
    axes[1].legend(fontsize=7.5, ncol=2); axes[1].grid(True, alpha=0.25)

    axes[2].set_xlabel("$v_0$"); axes[2].set_ylabel("$\\tilde D = D_{\\rm na}/v_0$ (RF)")
    axes[2].set_title("Non-affine diffusivity per unit strain")
    axes[2].grid(True, which="both", alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "fig2_pressure_coord_diff.png"), dpi=160)
    plt.close()

    # Fig 3: Kernel scaling collapse & ballistic-to-diffusive crossover at phi=10, 20
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    for v0, col in [(0.1, "C0"), (0.03, "C1"), (0.01, "C2"), (0.003, "C3"), (0.001, "C4")]:
        fn = os.path.join(datadir, f"rf_p10.0_v{v0}.dat")
        if os.path.exists(fn):
            d = np.loadtxt(fn)
            t, mc, ch, dna = d[:, 0], d[:, 1], d[:, 3], d[:, 6]
            m = t > 0
            axes[0].loglog(t[m], ch[m], "-", color=col, lw=1.5, label=f"$v_0={v0}$")
            axes[1].semilogx(t[m] * (v0 ** (2.0 / 3.0)), mc[m] / mc[0], "-", color=col, lw=1.5, label=f"$v_0={v0}$")
            axes[2].loglog(t[m], dna[m], "-", color=col, lw=1.5, label=f"$v_0={v0}$")
    # reference slopes
    tx = np.geomspace(0.5, 40.0, 20)
    axes[0].loglog(tx, 1.8 * tx ** (-0.30), "k--", lw=1.0, label="$\\tau^{-0.30}$")
    axes[2].loglog(tx, 2e-4 * tx ** 2.0, "k--", lw=1.0, label="$\\tau^2$")
    tx2 = np.geomspace(80.0, 1500.0, 20)
    axes[2].loglog(tx2, 4e-3 * tx2, "k:", lw=1.0, label="$\\tau^1$")
    axes[0].set_xlabel("$\\tau$"); axes[0].set_ylabel("$\\hat\\chi(\\tau)$")
    axes[0].set_title("RF $\\hat\\varphi=10$: $\\hat\\chi(\\tau)$ power-law window")
    axes[0].set_xlim(0.04, 3000); axes[0].set_ylim(1e-2, 4); axes[0].legend(fontsize=7.5); axes[0].grid(True, which="both", alpha=0.25)

    axes[1].set_xlabel("$\\tau\\, v_0^{2/3}$"); axes[1].set_ylabel("$\\mathcal{M}_C(\\tau)/\\mathcal{M}_C(0)$")
    axes[1].set_title("RF $\\hat\\varphi=10$: $\\tau_* \\sim v_0^{-2/3}$ collapse")
    axes[1].set_xlim(1e-2, 20); axes[1].legend(fontsize=7.5); axes[1].grid(True, alpha=0.25)

    axes[2].set_xlabel("$\\tau$"); axes[2].set_ylabel("$\\Delta_{\\rm na}(\\tau)$")
    axes[2].set_title("RF $\\hat\\varphi=10$: ballistic $\\tau^2 \\to$ diffusive $\\tau^1$")
    axes[2].set_xlim(0.1, 3000); axes[2].set_ylim(1e-5, 20); axes[2].legend(fontsize=7.5); axes[2].grid(True, which="both", alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "fig3_kernel_scaling_phi10.png"), dpi=160)
    plt.close()
    print(f"Wrote 3 figures to {outdir}/")

if __name__ == "__main__":
    main()
